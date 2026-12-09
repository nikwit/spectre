// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Dispatch.hpp"

#include <optional>
#include <tuple>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/AnalyticChristoffel.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonic.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonicRollon.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Gauges.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Harmonic.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"

namespace gh::gauges {
template <class AllSolutionsForChristoffelAnalytic, size_t Dim>
void dispatch(
    const gsl::not_null<tnsr::a<DataVector, Dim, Frame::Inertial>*> gauge_h,
    const gsl::not_null<tnsr::ab<DataVector, Dim, Frame::Inertial>*> d4_gauge_h,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& shift,
    const Scalar<DataVector>& sqrt_det_spatial_metric,
    const tnsr::II<DataVector, Dim, Frame::Inertial>& inverse_spatial_metric,
    const tnsr::abb<DataVector, Dim, Frame::Inertial>& d4_spacetime_metric,
    const Scalar<DataVector>& half_pi_two_normals,
    const tnsr::i<DataVector, Dim, Frame::Inertial>& half_phi_two_normals,
    const tnsr::aa<DataVector, Dim, Frame::Inertial>& spacetime_metric,
    const tnsr::iaa<DataVector, Dim, Frame::Inertial>& phi,
    const Mesh<Dim>& mesh, double time,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& inertial_coords,
    const InverseJacobian<DataVector, Dim, Frame::ElementLogical,
                          Frame::Inertial>& inverse_jacobian,
    const GaugeCondition& gauge_condition,
    const Variables<Tags::frozen_gauge_tags<Dim>>& frozen_gauge,
    const std::optional<std::tuple<
        tnsr::I<DataVector, Dim, Frame::Inertial>,
        ::InverseJacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        ::Jacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        tnsr::I<DataVector, Dim, Frame::Inertial>>>&
        grid_to_inertial_quantities) {
  if (const auto* harmonic_gauge =
          dynamic_cast<const Harmonic*>(&gauge_condition);
      harmonic_gauge != nullptr) {
    harmonic_gauge->gauge_and_spacetime_derivative(gauge_h, d4_gauge_h, time,
                                                   inertial_coords);
  } else if (const auto* damped_harmonic_gauge =
                 dynamic_cast<const DampedHarmonic*>(&gauge_condition);
             damped_harmonic_gauge != nullptr) {
    damped_harmonic_gauge->gauge_and_spacetime_derivative(
        gauge_h, d4_gauge_h, lapse, shift, sqrt_det_spatial_metric,
        inverse_spatial_metric, d4_spacetime_metric, half_pi_two_normals,
        half_phi_two_normals, spacetime_metric, phi, time, inertial_coords);
  } else if (const auto* damped_harmonic_rollon_gauge =
                 dynamic_cast<const DampedHarmonicRollon*>(&gauge_condition);
             damped_harmonic_rollon_gauge != nullptr) {
    damped_harmonic_rollon_gauge->gauge_and_spacetime_derivative(
        gauge_h, d4_gauge_h, lapse, shift, sqrt_det_spatial_metric,
        inverse_spatial_metric, d4_spacetime_metric, half_pi_two_normals,
        half_phi_two_normals, spacetime_metric, phi, mesh, time,
        inertial_coords, inverse_jacobian, frozen_gauge,
        grid_to_inertial_quantities);
  } else if (const auto* analytic_gauge =
                 dynamic_cast<const AnalyticChristoffel*>(&gauge_condition);
             analytic_gauge != nullptr) {
    analytic_gauge->gauge_and_spacetime_derivative(
        gauge_h, d4_gauge_h, mesh, time, inertial_coords, inverse_jacobian,
        AllSolutionsForChristoffelAnalytic{});
  } else {
    // LCOV_EXCL_START
    ERROR(
        "Failed to dispatch to Harmonic, DampedHarmonic, DampedHarmonicRollon, "
        "or Analytic gauge condition.");
    // LCOV_EXCL_STOP
  }
}

#define INSTANTIATE_GH_GAUGE_DISPATCH(_, data)                                 \
  template void dispatch<GH_GAUGE_DISPATCH_SOLUTION(data)>(                    \
      gsl::not_null<                                                           \
          tnsr::a<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>*>  \
          gauge_h,                                                             \
      gsl::not_null<                                                           \
          tnsr::ab<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>*> \
          d4_gauge_h,                                                          \
      const Scalar<DataVector>& lapse,                                         \
      const tnsr::I<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>& \
          shift,                                                               \
      const Scalar<DataVector>& sqrt_det_spatial_metric,                       \
      const tnsr::II<DataVector, GH_GAUGE_DISPATCH_DIM(data),                  \
                     Frame::Inertial>& inverse_spatial_metric,                 \
      const tnsr::abb<DataVector, GH_GAUGE_DISPATCH_DIM(data),                 \
                      Frame::Inertial>& d4_spacetime_metric,                   \
      const Scalar<DataVector>& half_pi_two_normals,                           \
      const tnsr::i<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>& \
          half_phi_two_normals,                                                \
      const tnsr::aa<DataVector, GH_GAUGE_DISPATCH_DIM(data),                  \
                     Frame::Inertial>& spacetime_metric,                       \
      const tnsr::iaa<DataVector, GH_GAUGE_DISPATCH_DIM(data),                 \
                      Frame::Inertial>& phi,                                   \
      const Mesh<GH_GAUGE_DISPATCH_DIM(data)>& mesh, double time,              \
      const tnsr::I<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>& \
          inertial_coords,                                                     \
      const InverseJacobian<DataVector, GH_GAUGE_DISPATCH_DIM(data),           \
                            Frame::ElementLogical, Frame::Inertial>&           \
          inverse_jacobian,                                                    \
      const GaugeCondition& gauge_condition,                                   \
      const Variables<Tags::frozen_gauge_tags<GH_GAUGE_DISPATCH_DIM(data)>>&   \
          frozen_gauge,                                                        \
      const std::optional<std::tuple<                                          \
          tnsr::I<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>,   \
          ::InverseJacobian<DataVector, GH_GAUGE_DISPATCH_DIM(data),           \
                            Frame::Grid, Frame::Inertial>,                     \
          ::Jacobian<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Grid,     \
                     Frame::Inertial>,                                         \
          tnsr::I<DataVector, GH_GAUGE_DISPATCH_DIM(data), Frame::Inertial>>>& \
          grid_to_inertial_quantities);
}  // namespace gh::gauges
