// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/SetPiAndPhiFromConstraints.hpp"

#include <algorithm>
#include <cstddef>
#include <optional>
#include <tuple>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/EagerMath/Trace.hpp"
#include "DataStructures/Tensor/IndexType.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonicRollon.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Dispatch.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/FrozenGauge.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Gauges.hpp"
#include "NumericalAlgorithms/LinearOperators/PartialDerivatives.hpp"
#include "PointwiseFunctions/GeneralRelativity/Christoffel.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/DerivSpatialMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/ExtrinsicCurvature.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/GaugeSource.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/Pi.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpacetimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfSpatialMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Lapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/Shift.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalVector.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpatialMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"

namespace gh::gauges {
template <class AllSolutionsForChristoffelAnalytic, size_t Dim>
void SetPiAndPhiFromConstraints<AllSolutionsForChristoffelAnalytic, Dim>::impl(
    const gsl::not_null<tnsr::aa<DataVector, Dim, Frame::Inertial>*> pi,
    const gsl::not_null<tnsr::iaa<DataVector, Dim, Frame::Inertial>*> phi,
    const gsl::not_null<Variables<Tags::frozen_gauge_tags<Dim>>*> frozen_gauge,
    const double time, const Mesh<Dim>& mesh,
    const ElementMap<Dim, Frame::Grid>& logical_to_grid_map,
    const domain::CoordinateMapBase<Frame::Grid, Frame::Inertial, Dim>&
        grid_to_inertial_map,
    const std::unordered_map<
        std::string, std::unique_ptr<domain::FunctionsOfTime::FunctionOfTime>>&
        functions_of_time,
    const tnsr::I<DataVector, Dim, Frame::ElementLogical>& logical_coordinates,
    const tnsr::aa<DataVector, Dim, Frame::Inertial>& spacetime_metric,
    const gauges::GaugeCondition& gauge_condition,
    const bool set_pi_and_phi_from_constraints) {
  const auto* const rollon_gauge =
      dynamic_cast<const DampedHarmonicRollon*>(&gauge_condition);
  // The frozen gauge is only used by the roll-on gauge condition. It is set
  // to zero for all other gauge conditions so it can be projected to a
  // different mesh.
  frozen_gauge->initialize(mesh.number_of_grid_points(), 0.0);
  if (not set_pi_and_phi_from_constraints) {
    if (rollon_gauge != nullptr) {
      ERROR(
          "The 'DampedHarmonicRollon' gauge condition freezes the gauge of the "
          "initial data when Pi and Phi are set from the constraints, but "
          "setting Pi and Phi from the constraints is disabled. This is the "
          "case when the initial data provides Pi and Phi directly. Use the "
          "'DampedHarmonic' gauge condition instead.");
    }
    return;
  }
  const auto grid_coords = logical_to_grid_map(logical_coordinates);
  const auto inv_jac_logical_to_grid =
      logical_to_grid_map.inv_jacobian(logical_coordinates);
  const std::optional grid_to_inertial_quantities{
      grid_to_inertial_map.coords_frame_velocity_jacobians(grid_coords, time,
                                                           functions_of_time)};
  const auto& [inertial_coords, inv_jac_grid_to_inertial, jac_grid_to_inertial,
               mesh_velocity] = *grid_to_inertial_quantities;

  InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Inertial>
      inverse_jacobian{};

  for (size_t logical_i = 0; logical_i < Dim; ++logical_i) {
    for (size_t inertial_i = 0; inertial_i < Dim; ++inertial_i) {
      inverse_jacobian.get(logical_i, inertial_i) =
          inv_jac_logical_to_grid.get(logical_i, 0) *
          inv_jac_grid_to_inertial.get(0, inertial_i);
      for (size_t grid_i = 1; grid_i < Dim; ++grid_i) {
        inverse_jacobian.get(logical_i, inertial_i) +=
            inv_jac_logical_to_grid.get(logical_i, grid_i) *
            inv_jac_grid_to_inertial.get(grid_i, inertial_i);
      }
    }
  }

  partial_derivative(phi, spacetime_metric, mesh, inverse_jacobian,
                     inertial_coords);

  Variables<
      tmpl::list<gr::Tags::SpatialMetric<DataVector, Dim>,
                 gr::Tags::SqrtDetSpatialMetric<DataVector>,
                 gr::Tags::InverseSpatialMetric<DataVector, Dim>,
                 gr::Tags::Lapse<DataVector>, gr::Tags::Shift<DataVector, Dim>,
                 gr::Tags::InverseSpacetimeMetric<DataVector, Dim>,
                 gr::Tags::SpacetimeNormalVector<DataVector, Dim>,
                 ::Tags::deriv<gr::Tags::Lapse<DataVector>, tmpl::size_t<Dim>,
                               Frame::Inertial>,
                 ::Tags::deriv<gr::Tags::Shift<DataVector, Dim>,
                               tmpl::size_t<Dim>, Frame::Inertial>,
                 ::Tags::deriv<gr::Tags::SpatialMetric<DataVector, Dim>,
                               tmpl::size_t<Dim>, Frame::Inertial>,
                 gr::Tags::ExtrinsicCurvature<DataVector, Dim>,
                 gr::Tags::TraceExtrinsicCurvature<DataVector>,
                 gr::Tags::SpatialChristoffelFirstKind<DataVector, Dim>,
                 gr::Tags::TraceSpatialChristoffelFirstKind<DataVector, Dim>,
                 gh::Tags::GaugeH<DataVector, Dim>,
                 gh::Tags::SpacetimeDerivGaugeH<DataVector, Dim>,
                 ::Tags::dt<gr::Tags::Lapse<DataVector>>,
                 ::Tags::dt<gr::Tags::Shift<DataVector, Dim>>,
                 ::Tags::dt<gr::Tags::SpatialMetric<DataVector, Dim>>>>
      buffer(get<0, 0>(spacetime_metric).size());

  auto& [spatial_metric, sqrt_det_spatial_metric, inverse_spatial_metric, lapse,
         shift, inverse_spacetime_metric, spacetime_unit_normal_vector, d_lapse,
         d_shift, d_spatial_metric, ex_curvature, trace_ex_curvature,
         spatial_christoffel_first, trace_spatial_christoffel_first, gauge_h,
         d4_gauge_h, dt_lapse, dt_shift, dt_spatial_metric] = buffer;

  gr::spatial_metric(make_not_null(&spatial_metric), spacetime_metric);
  determinant_and_inverse(make_not_null(&sqrt_det_spatial_metric),
                          make_not_null(&inverse_spatial_metric),
                          spatial_metric);
  get(sqrt_det_spatial_metric) = sqrt(get(sqrt_det_spatial_metric));
  gr::shift(make_not_null(&shift), spacetime_metric, inverse_spatial_metric);
  gr::lapse(make_not_null(&lapse), shift, spacetime_metric);
  gr::inverse_spacetime_metric(make_not_null(&inverse_spacetime_metric), lapse,
                               shift, inverse_spatial_metric);
  gr::spacetime_normal_vector(make_not_null(&spacetime_unit_normal_vector),
                              lapse, shift);

  spatial_deriv_of_lapse(make_not_null(&d_lapse), lapse,
                         spacetime_unit_normal_vector, *phi);
  spatial_deriv_of_shift(make_not_null(&d_shift), lapse,
                         inverse_spacetime_metric, spacetime_unit_normal_vector,
                         *phi);
  deriv_spatial_metric(make_not_null(&d_spatial_metric), *phi);

  extrinsic_curvature(make_not_null(&ex_curvature),
                      spacetime_unit_normal_vector, *pi, *phi);
  trace(make_not_null(&trace_ex_curvature), ex_curvature,
        inverse_spatial_metric);
  gr::christoffel_first_kind(make_not_null(&spatial_christoffel_first),
                             d_spatial_metric);
  trace_last_indices(make_not_null(&trace_spatial_christoffel_first),
                     spatial_christoffel_first, inverse_spatial_metric);

  // Here we use `derivatives_of_spacetime_metric` to get \f$ \partial_a
  // g_{bc}\f$ instead, and use only the derivatives of \f$ g_{bi}\f$.
  tnsr::abb<DataVector, Dim, Frame::Inertial> d4_spacetime_metric{};
  gh::spacetime_derivative_of_spacetime_metric(
      make_not_null(&d4_spacetime_metric), lapse, shift, *pi, *phi);

  Scalar<DataVector> half_pi_two_normals{get(lapse).size(), 0.0};
  tnsr::i<DataVector, Dim, Frame::Inertial> half_phi_two_normals{
      get(lapse).size(), 0.0};
  for (size_t a = 0; a < Dim + 1; ++a) {
    get(half_pi_two_normals) += spacetime_unit_normal_vector.get(a) *
                                spacetime_unit_normal_vector.get(a) *
                                pi->get(a, a);
    for (size_t i = 0; i < Dim; ++i) {
      half_phi_two_normals.get(i) += 0.5 * spacetime_unit_normal_vector.get(a) *
                                     spacetime_unit_normal_vector.get(a) *
                                     phi->get(i, a, a);
    }
    for (size_t b = a + 1; b < Dim + 1; ++b) {
      get(half_pi_two_normals) += 2.0 * spacetime_unit_normal_vector.get(a) *
                                  spacetime_unit_normal_vector.get(b) *
                                  pi->get(a, b);
      for (size_t i = 0; i < Dim; ++i) {
        half_phi_two_normals.get(i) += spacetime_unit_normal_vector.get(a) *
                                       spacetime_unit_normal_vector.get(b) *
                                       phi->get(i, a, b);
      }
    }
  }
  get(half_pi_two_normals) *= 0.5;

  if (rollon_gauge != nullptr) {
    // Freeze the gauge of the initial data on the grid, following SpEC:
    //
    // 1. Hold the lapse and the shift fixed in the grid frame. The lapse is a
    //    scalar, so its time derivative at fixed inertial coordinates is just
    //    the advection term. The shift that is held fixed is the shift of the
    //    grid coordinates, \beta'^j = (\partial x'^j / \partial x^i)
    //    (\beta^i + v^i), where v^i is the mesh velocity. Solving
    //    \partial_t' \beta'^j = 0 for the time derivative of the inertial
    //    shift at fixed inertial coordinates gives
    //      \partial_t \beta^i = (\beta^k + v^k) \partial_k v^i - a^i
    //                           - v^k \partial_k \beta^i,
    //    where a^i is the acceleration of the grid points.
    get(dt_lapse) = 0.0;
    for (size_t i = 0; i < Dim; ++i) {
      dt_shift.get(i) = 0.0;
    }
    if (not grid_to_inertial_map.is_identity()) {
      // One-sided second-order finite difference in time for the
      // acceleration of the grid points. We can't evaluate the functions of
      // time before the initial time and must not evaluate them after they
      // expire.
      double time_step = 1.0e-3;
      for (const auto& [name, function_of_time] : functions_of_time) {
        time_step = std::min(
            time_step, 0.25 * (function_of_time->time_bounds()[1] - time));
      }
      if (time_step <= 0.0) {
        ERROR("Cannot compute the acceleration of the grid at time "
              << time << " because a function of time expires at this time.");
      }
      const auto mesh_velocity_one_step =
          std::get<3>(grid_to_inertial_map.coords_frame_velocity_jacobians(
              grid_coords, time + time_step, functions_of_time));
      const auto mesh_velocity_two_steps =
          std::get<3>(grid_to_inertial_map.coords_frame_velocity_jacobians(
              grid_coords, time + 2.0 * time_step, functions_of_time));
      const auto d_mesh_velocity =
          partial_derivative(mesh_velocity, mesh, inverse_jacobian);
      for (size_t k = 0; k < Dim; ++k) {
        get(dt_lapse) -= mesh_velocity.get(k) * d_lapse.get(k);
      }
      for (size_t i = 0; i < Dim; ++i) {
        dt_shift.get(i) =
            -(4.0 * mesh_velocity_one_step.get(i) - 3.0 * mesh_velocity.get(i) -
              mesh_velocity_two_steps.get(i)) /
            (2.0 * time_step);
        for (size_t k = 0; k < Dim; ++k) {
          dt_shift.get(i) += (shift.get(k) + mesh_velocity.get(k)) *
                                 d_mesh_velocity.get(k, i) -
                             mesh_velocity.get(k) * d_shift.get(k, i);
        }
      }
    }
    time_deriv_of_spatial_metric(make_not_null(&dt_spatial_metric), lapse,
                                 shift, *phi, *pi);
    gh::pi(pi, lapse, dt_lapse, shift, dt_shift, spatial_metric,
           dt_spatial_metric, *phi);

    // 2. The gauge constraint determines the gauge source function.
    gh::spacetime_derivative_of_spacetime_metric(
        make_not_null(&d4_spacetime_metric), lapse, shift, *pi, *phi);
    tnsr::abb<DataVector, Dim, Frame::Inertial> spacetime_christoffel_first{};
    gr::christoffel_first_kind(make_not_null(&spacetime_christoffel_first),
                               d4_spacetime_metric);
    tnsr::a<DataVector, Dim, Frame::Inertial> trace_spacetime_christoffel{};
    trace_last_indices(make_not_null(&trace_spacetime_christoffel),
                       spacetime_christoffel_first, inverse_spacetime_metric);

    // 3. Restrict the frozen gauge to the vicinity of the objects. Pi is
    //    recomputed from the weighted gauge source function below.
    const auto weight = rollon_gauge->initial_gauge_weight(grid_coords);
    for (size_t a = 0; a < Dim + 1; ++a) {
      gauge_h.get(a) = -get(weight) * trace_spacetime_christoffel.get(a);
    }

    // 4. Store the quantities that are held fixed on the grid.
    freeze_gauge(
        make_not_null(&get<Tags::FrozenSpatialGaugeH<Dim>>(*frozen_gauge)),
        make_not_null(&get<Tags::FrozenNormalGaugeH>(*frozen_gauge)), gauge_h,
        lapse, shift, grid_to_inertial_quantities);
  } else {
    // Note: we pass in pi to compute d4_gauge_h, but we don't use d4_gauge_h.
    // We actually reset pi from gauge_h below.
    dispatch<AllSolutionsForChristoffelAnalytic>(
        make_not_null(&gauge_h), make_not_null(&d4_gauge_h), lapse, shift,
        sqrt_det_spatial_metric, inverse_spatial_metric, d4_spacetime_metric,
        half_pi_two_normals, half_phi_two_normals, spacetime_metric, *phi, mesh,
        time, inertial_coords, inverse_jacobian, gauge_condition, *frozen_gauge,
        grid_to_inertial_quantities);
  }

  // Compute lapse and shift time derivatives
  get(dt_lapse) =
      -get(lapse) * (get<0>(gauge_h) + get(lapse) * get(trace_ex_curvature));
  for (size_t i = 0; i < Dim; ++i) {
    get(dt_lapse) +=
        shift.get(i) * (d_lapse.get(i) + get(lapse) * gauge_h.get(i + 1));
  }

  for (size_t i = 0; i < Dim; ++i) {
    dt_shift.get(i) = get<0>(shift) * d_shift.get(0, i);
    for (size_t k = 1; k < Dim; ++k) {
      dt_shift.get(i) += shift.get(k) * d_shift.get(k, i);
    }
    for (size_t j = 0; j < Dim; ++j) {
      dt_shift.get(i) +=
          get(lapse) * inverse_spatial_metric.get(i, j) *
          (get(lapse) *
               (gauge_h.get(j + 1) + trace_spatial_christoffel_first.get(j)) -
           d_lapse.get(j));
    }
  }

  time_deriv_of_spatial_metric(make_not_null(&dt_spatial_metric), lapse, shift,
                               *phi, *pi);
  gh::pi(pi, lapse, dt_lapse, shift, dt_shift, spatial_metric,
         dt_spatial_metric, *phi);
}
}  // namespace gh::gauges
