// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <cstddef>
#include <optional>
#include <random>
#include <tuple>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/FrozenGauge.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/HalfPiPhiTwoNormals.hpp"
#include "Framework/TestHelpers.hpp"
#include "Helpers/DataStructures/MakeWithRandomValues.hpp"
#include "NumericalAlgorithms/LinearOperators/PartialDerivatives.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpacetimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Lapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/Shift.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalVector.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpatialMetric.hpp"
#include "Utilities/Gsl.hpp"

namespace {
template <size_t Dim>
using GridToInertialQuantities = std::optional<
    std::tuple<tnsr::I<DataVector, Dim, Frame::Inertial>,
               ::InverseJacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
               ::Jacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
               tnsr::I<DataVector, Dim, Frame::Inertial>>>;

// The lapse and shift derivatives must agree with the existing functions that
// compute them from Pi and Phi.
template <size_t Dim>
void test_derivatives_of_lapse_and_shift(
    const gsl::not_null<std::mt19937*> generator) {
  CAPTURE(Dim);
  const size_t num_points = 5;
  std::uniform_real_distribution<> deriv_dist(-0.1, 0.1);
  std::uniform_real_distribution<> metric_dist(0.1, 1.0);
  const auto pi =
      make_with_random_values<tnsr::aa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&deriv_dist), num_points);
  const auto phi =
      make_with_random_values<tnsr::iaa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&deriv_dist), num_points);
  auto spacetime_metric =
      make_with_random_values<tnsr::aa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&metric_dist), num_points);
  get<0, 0>(spacetime_metric) += -2.0;
  for (size_t i = 0; i < Dim; ++i) {
    spacetime_metric.get(i + 1, i + 1) += 4.0;
    spacetime_metric.get(i + 1, 0) *= 0.1;
  }
  const auto spatial_metric = gr::spatial_metric(spacetime_metric);
  const auto inverse_spatial_metric =
      determinant_and_inverse(spatial_metric).second;
  const auto shift = gr::shift(spacetime_metric, inverse_spatial_metric);
  const auto lapse = gr::lapse(shift, spacetime_metric);
  const auto inverse_spacetime_metric =
      gr::inverse_spacetime_metric(lapse, shift, inverse_spatial_metric);
  const auto spacetime_normal_vector =
      gr::spacetime_normal_vector(lapse, shift);
  tnsr::abb<DataVector, Dim, Frame::Inertial> d4_spacetime_metric{};
  gh::spacetime_derivative_of_spacetime_metric(
      make_not_null(&d4_spacetime_metric), lapse, shift, pi, phi);
  Scalar<DataVector> half_pi_two_normals{num_points, 0.0};
  tnsr::i<DataVector, Dim, Frame::Inertial> half_phi_two_normals{num_points,
                                                                 0.0};
  gh::gauges::half_pi_and_phi_two_normals(make_not_null(&half_pi_two_normals),
                                          make_not_null(&half_phi_two_normals),
                                          spacetime_normal_vector, pi, phi);

  tnsr::a<DataVector, Dim, Frame::Inertial> d4_lapse{};
  tnsr::aI<DataVector, Dim, Frame::Inertial> d4_shift{};
  gh::gauges::spacetime_derivatives_of_lapse_and_shift(
      make_not_null(&d4_lapse), make_not_null(&d4_shift), lapse, shift,
      inverse_spatial_metric, d4_spacetime_metric, half_pi_two_normals,
      half_phi_two_normals);

  const auto expected_dt_lapse =
      gh::time_deriv_of_lapse(lapse, shift, spacetime_normal_vector, phi, pi);
  const auto expected_d_lapse =
      gh::spatial_deriv_of_lapse(lapse, spacetime_normal_vector, phi);
  const auto expected_dt_shift = gh::time_deriv_of_shift(
      lapse, shift, inverse_spatial_metric, spacetime_normal_vector, phi, pi);
  const auto expected_d_shift = gh::spatial_deriv_of_shift(
      lapse, inverse_spacetime_metric, spacetime_normal_vector, phi);
  CHECK_ITERABLE_APPROX(get<0>(d4_lapse), get(expected_dt_lapse));
  for (size_t i = 0; i < Dim; ++i) {
    CAPTURE(i);
    CHECK_ITERABLE_APPROX(d4_lapse.get(i + 1), expected_d_lapse.get(i));
    CHECK_ITERABLE_APPROX(d4_shift.get(0, i), expected_dt_shift.get(i));
    for (size_t j = 0; j < Dim; ++j) {
      CAPTURE(j);
      CHECK_ITERABLE_APPROX(d4_shift.get(i + 1, j), expected_d_shift.get(i, j));
    }
  }
}

template <size_t Dim>
struct FrozenGaugeAtTime {
  tnsr::a<DataVector, Dim, Frame::Inertial> gauge_h;
  tnsr::ab<DataVector, Dim, Frame::Inertial> d4_gauge_h;
  tnsr::I<DataVector, Dim, Frame::Inertial> mesh_velocity;
  InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Inertial>
      inverse_jacobian;
  Scalar<DataVector> lapse;
  tnsr::I<DataVector, Dim, Frame::Inertial> shift;
  GridToInertialQuantities<Dim> grid_to_inertial_quantities;
};

// Evaluates the frozen gauge at a time on a mesh that moves with the analytic
// grid-to-inertial map
//
//   x^i = A^i_j(t) X^j + s(t) w^i (u_k X^k)^2
//
// The map is nonlinear in space so its second derivatives don't vanish. The
// lapse and shift are analytic functions of time and the inertial
// coordinates.
template <size_t Dim>
FrozenGaugeAtTime<Dim> frozen_gauge_at_time(
    const tnsr::i<DataVector, Dim, Frame::Grid>& frozen_spatial_gauge_h,
    const Scalar<DataVector>& frozen_normal_gauge_h,
    const tnsr::I<DataVector, Dim, Frame::Grid>& grid_coords,
    const InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Grid>&
        inverse_jacobian_logical_to_grid,
    const Mesh<Dim>& mesh, const double time, const bool moving_mesh) {
  const size_t num_points = mesh.number_of_grid_points();
  FrozenGaugeAtTime<Dim> result{};
  tnsr::I<DataVector, Dim, Frame::Inertial> inertial_coords{num_points};
  result.mesh_velocity =
      tnsr::I<DataVector, Dim, Frame::Inertial>{num_points, 0.0};
  result.inverse_jacobian =
      InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Inertial>{
          num_points};
  if (moving_mesh) {
    const auto matrix = [](const size_t i, const size_t j) {
      return 0.03 * (1.0 + static_cast<double>(i)) -
             0.05 * static_cast<double>(j) + 0.02 * static_cast<double>(i * j);
    };
    const auto vector_w = [](const size_t i) {
      return 0.5 - 0.3 * static_cast<double>(i);
    };
    const auto one_form_u = [](const size_t i) {
      return 0.3 + 0.2 * static_cast<double>(i);
    };
    const double scale = 0.02 * (1.0 + time + square(time));
    const double dt_scale = 0.02 * (1.0 + 2.0 * time);
    DataVector u_dot_grid_coords{num_points, 0.0};
    for (size_t k = 0; k < Dim; ++k) {
      u_dot_grid_coords += one_form_u(k) * grid_coords.get(k);
    }
    ::Jacobian<DataVector, Dim, Frame::Grid, Frame::Inertial> jacobian{
        num_points};
    for (size_t i = 0; i < Dim; ++i) {
      inertial_coords.get(i) = scale * vector_w(i) * square(u_dot_grid_coords);
      result.mesh_velocity.get(i) =
          dt_scale * vector_w(i) * square(u_dot_grid_coords);
      for (size_t j = 0; j < Dim; ++j) {
        const double linear =
            (i == j ? 1.0 + 0.1 * time : 0.0) + time * matrix(i, j);
        const double dt_linear = (i == j ? 0.1 : 0.0) + matrix(i, j);
        inertial_coords.get(i) += linear * grid_coords.get(j);
        result.mesh_velocity.get(i) += dt_linear * grid_coords.get(j);
        jacobian.get(i, j) = linear + 2.0 * scale * vector_w(i) *
                                          one_form_u(j) * u_dot_grid_coords;
      }
    }
    auto inverse_jacobian_grid_to_inertial =
        determinant_and_inverse(jacobian).second;
    for (size_t m = 0; m < Dim; ++m) {
      for (size_t i = 0; i < Dim; ++i) {
        result.inverse_jacobian.get(m, i) = 0.0;
        for (size_t j = 0; j < Dim; ++j) {
          result.inverse_jacobian.get(m, i) +=
              inverse_jacobian_logical_to_grid.get(m, j) *
              inverse_jacobian_grid_to_inertial.get(j, i);
        }
      }
    }
    result.grid_to_inertial_quantities = std::tuple{
        inertial_coords, std::move(inverse_jacobian_grid_to_inertial),
        std::move(jacobian), result.mesh_velocity};
  } else {
    for (size_t i = 0; i < Dim; ++i) {
      inertial_coords.get(i) = grid_coords.get(i);
      for (size_t m = 0; m < Dim; ++m) {
        result.inverse_jacobian.get(m, i) =
            inverse_jacobian_logical_to_grid.get(m, i);
      }
    }
  }

  // Analytic lapse and shift
  DataVector lapse_phase{num_points, 0.7 * time};
  DataVector shift_phase{num_points, -0.5 * time};
  const auto lapse_wave_vector = [](const size_t i) {
    return 0.4 + 0.1 * static_cast<double>(i);
  };
  const auto shift_wave_vector = [](const size_t i) {
    return 0.3 - 0.2 * static_cast<double>(i);
  };
  for (size_t i = 0; i < Dim; ++i) {
    lapse_phase += lapse_wave_vector(i) * inertial_coords.get(i);
    shift_phase += shift_wave_vector(i) * inertial_coords.get(i);
  }
  result.lapse = Scalar<DataVector>{DataVector{1.3 + 0.1 * sin(lapse_phase)}};
  result.shift = tnsr::I<DataVector, Dim, Frame::Inertial>{num_points};
  tnsr::a<DataVector, Dim, Frame::Inertial> d4_lapse{num_points};
  tnsr::aI<DataVector, Dim, Frame::Inertial> d4_shift{num_points};
  get<0>(d4_lapse) = 0.07 * cos(lapse_phase);
  for (size_t i = 0; i < Dim; ++i) {
    d4_lapse.get(i + 1) = 0.1 * lapse_wave_vector(i) * cos(lapse_phase);
  }
  for (size_t j = 0; j < Dim; ++j) {
    const double amplitude = 0.05 * (1.0 + static_cast<double>(j));
    result.shift.get(j) = amplitude * cos(shift_phase);
    d4_shift.get(0, j) = 0.5 * amplitude * sin(shift_phase);
    for (size_t i = 0; i < Dim; ++i) {
      d4_shift.get(i + 1, j) =
          -amplitude * shift_wave_vector(i) * sin(shift_phase);
    }
  }

  gh::gauges::frozen_gauge_and_spacetime_derivative(
      make_not_null(&result.gauge_h), make_not_null(&result.d4_gauge_h),
      frozen_spatial_gauge_h, frozen_normal_gauge_h, result.lapse, result.shift,
      d4_lapse, d4_shift, mesh, result.inverse_jacobian,
      result.grid_to_inertial_quantities);
  return result;
}

template <size_t Dim>
void test_frozen_gauge(const bool moving_mesh) {
  CAPTURE(Dim);
  CAPTURE(moving_mesh);
  const Mesh<Dim> mesh{9, Spectral::Basis::Legendre,
                       Spectral::Quadrature::GaussLobatto};
  const size_t num_points = mesh.number_of_grid_points();
  const auto logical_coords = logical_coordinates(mesh);
  tnsr::I<DataVector, Dim, Frame::Grid> grid_coords{num_points};
  InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Grid>
      inverse_jacobian_logical_to_grid{num_points, 0.0};
  for (size_t i = 0; i < Dim; ++i) {
    const double stretch = 0.5 * (1.0 + 0.1 * static_cast<double>(i));
    grid_coords.get(i) = 0.2 + stretch * logical_coords.get(i);
    inverse_jacobian_logical_to_grid.get(i, i) = 1.0 / stretch;
  }

  // Frozen gauge: smooth functions of the grid coordinates
  tnsr::i<DataVector, Dim, Frame::Grid> frozen_spatial_gauge_h{num_points};
  DataVector spatial_phase{num_points, 0.0};
  DataVector normal_phase{num_points, 0.0};
  for (size_t i = 0; i < Dim; ++i) {
    spatial_phase += (0.6 + 0.3 * static_cast<double>(i)) * grid_coords.get(i);
    normal_phase += (0.5 - 0.25 * static_cast<double>(i)) * grid_coords.get(i);
  }
  for (size_t j = 0; j < Dim; ++j) {
    frozen_spatial_gauge_h.get(j) =
        0.2 * (1.0 + static_cast<double>(j)) *
        sin(spatial_phase + 0.3 * static_cast<double>(j));
  }
  const Scalar<DataVector> frozen_normal_gauge_h{
      DataVector{0.4 * cos(normal_phase)}};

  const double time = 0.3;
  const auto at_time = [&](const double local_time) {
    return frozen_gauge_at_time(frozen_spatial_gauge_h, frozen_normal_gauge_h,
                                grid_coords, inverse_jacobian_logical_to_grid,
                                mesh, local_time, moving_mesh);
  };
  const auto result = at_time(time);
  Approx custom_approx = Approx::custom().epsilon(1.e-8).scale(1.0);

  // Freezing the gauge must be the inverse
  tnsr::i<DataVector, Dim, Frame::Grid> roundtrip_spatial_gauge_h{};
  Scalar<DataVector> roundtrip_normal_gauge_h{};
  gh::gauges::freeze_gauge(make_not_null(&roundtrip_spatial_gauge_h),
                           make_not_null(&roundtrip_normal_gauge_h),
                           result.gauge_h, result.lapse, result.shift,
                           result.grid_to_inertial_quantities);
  CHECK_ITERABLE_APPROX(roundtrip_spatial_gauge_h, frozen_spatial_gauge_h);
  CHECK_ITERABLE_APPROX(roundtrip_normal_gauge_h, frozen_normal_gauge_h);

  // The normal component is frozen
  DataVector normal_component = get<0>(result.gauge_h);
  for (size_t i = 0; i < Dim; ++i) {
    normal_component -= result.shift.get(i) * result.gauge_h.get(i + 1);
  }
  normal_component /= get(result.lapse);
  CHECK_ITERABLE_APPROX(normal_component, get(frozen_normal_gauge_h));
  if (not moving_mesh) {
    for (size_t i = 0; i < Dim; ++i) {
      CHECK(result.gauge_h.get(i + 1) == frozen_spatial_gauge_h.get(i));
      CHECK(result.d4_gauge_h.get(0, i + 1) == DataVector(num_points, 0.0));
    }
  }

  // Spatial derivatives: compare to a numerical derivative of the result
  const auto numerical_d_gauge_h =
      partial_derivative(result.gauge_h, mesh, result.inverse_jacobian);
  for (size_t k = 0; k < Dim; ++k) {
    for (size_t a = 0; a < Dim + 1; ++a) {
      CAPTURE(k);
      CAPTURE(a);
      CHECK_ITERABLE_CUSTOM_APPROX(result.d4_gauge_h.get(k + 1, a),
                                   numerical_d_gauge_h.get(k, a),
                                   custom_approx);
    }
  }

  // Time derivative: compare the derivative along the worldlines of the grid
  // points to a finite difference in time at fixed grid coordinates.
  const double time_step = 1.0e-3;
  const auto plus_one = at_time(time + time_step);
  const auto plus_two = at_time(time + 2.0 * time_step);
  const auto minus_one = at_time(time - time_step);
  const auto minus_two = at_time(time - 2.0 * time_step);
  for (size_t a = 0; a < Dim + 1; ++a) {
    CAPTURE(a);
    const DataVector finite_difference =
        (8.0 * (plus_one.gauge_h.get(a) - minus_one.gauge_h.get(a)) -
         (plus_two.gauge_h.get(a) - minus_two.gauge_h.get(a))) /
        (12.0 * time_step);
    DataVector comoving_time_derivative = result.d4_gauge_h.get(0, a);
    for (size_t k = 0; k < Dim; ++k) {
      comoving_time_derivative +=
          result.mesh_velocity.get(k) * result.d4_gauge_h.get(k + 1, a);
    }
    CHECK_ITERABLE_CUSTOM_APPROX(comoving_time_derivative, finite_difference,
                                 custom_approx);
  }
}
}  // namespace

SPECTRE_TEST_CASE("Unit.Evolution.Systems.GH.Gauge.FrozenGauge",
                  "[Unit][Evolution]") {
  MAKE_GENERATOR(generator);
  test_derivatives_of_lapse_and_shift<1>(make_not_null(&generator));
  test_derivatives_of_lapse_and_shift<2>(make_not_null(&generator));
  test_derivatives_of_lapse_and_shift<3>(make_not_null(&generator));
  for (const bool moving_mesh : {false, true}) {
    test_frozen_gauge<1>(moving_mesh);
    test_frozen_gauge<2>(moving_mesh);
    test_frozen_gauge<3>(moving_mesh);
  }
}
