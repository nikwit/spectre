// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <random>
#include <string>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonic.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonicRollon.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Dispatch.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/FrozenGauge.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Gauges.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/HalfPiPhiTwoNormals.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/RegisterDerived.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Tags/FrozenGauge.hpp"
#include "Framework/TestCreation.hpp"
#include "Framework/TestHelpers.hpp"
#include "Helpers/DataStructures/MakeWithRandomValues.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "Options/Protocols/FactoryCreation.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Factory.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpacetimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Lapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/Shift.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalVector.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpatialMetric.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/ProtocolHelpers.hpp"
#include "Utilities/Serialization/Serialize.hpp"
#include "Utilities/TMPL.hpp"

namespace {
struct Metavariables {
  struct factory_creation
      : tt::ConformsTo<Options::protocols::FactoryCreation> {
    using factory_classes =
        tmpl::map<tmpl::pair<gh::gauges::GaugeCondition,
                             tmpl::list<gh::gauges::DampedHarmonicRollon>>>;
  };
};

const std::string common_options =
    "DampedHarmonicRollon:\n"
    "  SpatialDecayWidth: 100.0\n"
    "  Amplitudes: [0.5, 1.5, 2.5]\n"
    "  Exponents: [2, 4, 6]\n"
    "  RollOnStartTime: 1.0\n"
    "  RollOnTimeWindow: 10.0\n";

std::unique_ptr<gh::gauges::GaugeCondition> create(
    const std::string& initial_gauge_weights) {
  return serialize_and_deserialize(
      TestHelpers::test_creation<std::unique_ptr<gh::gauges::GaugeCondition>,
                                 Metavariables>(common_options +
                                                initial_gauge_weights)
          ->get_clone());
}

template <size_t Dim>
void test_initial_gauge_weight() {
  CAPTURE(Dim);
  const size_t num_points = 7;
  tnsr::I<DataVector, Dim, Frame::Grid> grid_coords{num_points, 0.0};
  // Points along the x-axis. The second point is at the inner radius of the
  // first object, and the last point is at its outer radius.
  get<0>(grid_coords) = DataVector{1.0, 1.8, 2.5, 3.5, -1.0, -3.0, 5.0};
  for (size_t i = 1; i < Dim; ++i) {
    grid_coords.get(i) = i == 1 ? 0.5 : -0.5;
  }

  const auto no_weights = create("  InitialGaugeWeights: None\n");
  CHECK_FALSE(no_weights->is_harmonic());
  const auto& no_weights_derived =
      dynamic_cast<const gh::gauges::DampedHarmonicRollon&>(*no_weights);
  CHECK(get(no_weights_derived.initial_gauge_weight(grid_coords)) ==
        DataVector(num_points, 1.0));

  const auto with_weights = create(
      "  InitialGaugeWeights:\n"
      "    - Center: [1.0, 0.5, -0.5]\n"
      "      InnerRadius: 0.8\n"
      "      OuterRadius: 4.0\n"
      "    - Center: [-2.0, 0.5, -0.5]\n"
      "      InnerRadius: 0.5\n"
      "      OuterRadius: 3.0\n");
  const auto& with_weights_derived =
      dynamic_cast<const gh::gauges::DampedHarmonicRollon&>(*with_weights);
  const auto weight = with_weights_derived.initial_gauge_weight(grid_coords);
  for (size_t s = 0; s < num_points; ++s) {
    CAPTURE(s);
    const double x = get<0>(grid_coords)[s];
    const double expected =
        exp(-34.5 * pow((std::abs(x - 1.0) - 0.8) / 3.2, 4)) +
        exp(-34.5 * pow((std::abs(x + 2.0) - 0.5) / 2.5, 4));
    CHECK(get(weight)[s] == approx(expected));
  }
  // At the inner radius the weight of the object is one, and at the outer
  // radius it is at roundoff.
  CHECK(get(weight)[1] == approx(1.0 + exp(-34.5 * pow((3.8 - 0.5) / 2.5, 4))));
  CHECK(get(weight)[6] < 1.0e-14);

  CHECK_THROWS_WITH(create("  InitialGaugeWeights:\n"
                           "    - Center: [1.0, 0.5, -0.5]\n"
                           "      InnerRadius: 2.0\n"
                           "      OuterRadius: 2.0\n"),
                    Catch::Matchers::ContainsSubstring(
                        "must be larger than the InnerRadius"));
}

template <size_t Dim>
void test_gauge_and_spacetime_derivative(
    const gsl::not_null<std::mt19937*> generator) {
  CAPTURE(Dim);
  const auto gauge_condition = create("  InitialGaugeWeights: None\n");
  const auto& rollon_gauge =
      dynamic_cast<const gh::gauges::DampedHarmonicRollon&>(*gauge_condition);
  // The start time is 1 and the time window is 10
  CHECK(rollon_gauge.initial_gauge_is_active(0.5));
  CHECK(rollon_gauge.initial_gauge_is_active(1.0));
  CHECK(rollon_gauge.initial_gauge_is_active(16.0));
  CHECK_FALSE(rollon_gauge.initial_gauge_is_active(31.0));

  const Mesh<Dim> mesh{5, Spectral::Basis::Legendre,
                       Spectral::Quadrature::GaussLobatto};
  const size_t num_points = mesh.number_of_grid_points();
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
  const auto [det_spatial_metric, inverse_spatial_metric] =
      determinant_and_inverse(spatial_metric);
  const Scalar<DataVector> sqrt_det_spatial_metric(
      sqrt(get(det_spatial_metric)));
  const auto shift = gr::shift(spacetime_metric, inverse_spatial_metric);
  const auto lapse = gr::lapse(shift, spacetime_metric);
  const auto spacetime_normal_vector =
      gr::spacetime_normal_vector(lapse, shift);
  std::uniform_real_distribution<> coords_dist(1.0, 100.0);
  const auto inertial_coords =
      make_with_random_values<tnsr::I<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&coords_dist), num_points);
  tnsr::abb<DataVector, Dim, Frame::Inertial> d4_spacetime_metric{};
  gh::spacetime_derivative_of_spacetime_metric(
      make_not_null(&d4_spacetime_metric), lapse, shift, pi, phi);
  Scalar<DataVector> half_pi_two_normals{num_points, 0.0};
  tnsr::i<DataVector, Dim, Frame::Inertial> half_phi_two_normals{num_points,
                                                                 0.0};
  gh::gauges::half_pi_and_phi_two_normals(make_not_null(&half_pi_two_normals),
                                          make_not_null(&half_phi_two_normals),
                                          spacetime_normal_vector, pi, phi);
  InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Inertial>
      inverse_jacobian{num_points, 0.0};
  for (size_t i = 0; i < Dim; ++i) {
    inverse_jacobian.get(i, i) = 1.0;
  }
  const auto frozen_gauge = make_with_random_values<
      Variables<gh::gauges::Tags::frozen_gauge_tags<Dim>>>(
      generator, make_not_null(&deriv_dist), num_points);

  // The frozen initial gauge on a mesh that is not moving
  tnsr::a<DataVector, Dim, Frame::Inertial> d4_lapse{};
  tnsr::aI<DataVector, Dim, Frame::Inertial> d4_shift{};
  gh::gauges::spacetime_derivatives_of_lapse_and_shift(
      make_not_null(&d4_lapse), make_not_null(&d4_shift), lapse, shift,
      inverse_spatial_metric, d4_spacetime_metric, half_pi_two_normals,
      half_phi_two_normals);
  tnsr::a<DataVector, Dim, Frame::Inertial> initial_gauge_h{};
  tnsr::ab<DataVector, Dim, Frame::Inertial> d4_initial_gauge_h{};
  gh::gauges::frozen_gauge_and_spacetime_derivative(
      make_not_null(&initial_gauge_h), make_not_null(&d4_initial_gauge_h),
      get<gh::gauges::Tags::FrozenSpatialGaugeH<Dim>>(frozen_gauge),
      get<gh::gauges::Tags::FrozenNormalGaugeH>(frozen_gauge), lapse, shift,
      d4_lapse, d4_shift, mesh, inverse_jacobian, {});

  tnsr::a<DataVector, Dim, Frame::Inertial> gauge_h{};
  tnsr::ab<DataVector, Dim, Frame::Inertial> d4_gauge_h{};
  const auto dispatch =
      [&](const double time,
          const Variables<gh::gauges::Tags::frozen_gauge_tags<Dim>>&
              local_frozen_gauge) {
        gh::gauges::dispatch<gh::Solutions::all_solutions<Dim>>(
            make_not_null(&gauge_h), make_not_null(&d4_gauge_h), lapse, shift,
            sqrt_det_spatial_metric, inverse_spatial_metric,
            d4_spacetime_metric, half_pi_two_normals, half_phi_two_normals,
            spacetime_metric, phi, mesh, time, inertial_coords,
            inverse_jacobian, *gauge_condition, local_frozen_gauge, {});
      };

  // Before the roll-on starts the gauge is the frozen initial gauge
  dispatch(0.5, frozen_gauge);
  CHECK_ITERABLE_APPROX(gauge_h, initial_gauge_h);
  CHECK_ITERABLE_APPROX(d4_gauge_h, d4_initial_gauge_h);
  dispatch(1.0, frozen_gauge);
  CHECK_ITERABLE_APPROX(gauge_h, initial_gauge_h);
  CHECK_ITERABLE_APPROX(d4_gauge_h, d4_initial_gauge_h);

  // During the roll-on the gauge is a mix of the two
  tnsr::a<DataVector, Dim, Frame::Inertial> expected_gauge_h{};
  tnsr::ab<DataVector, Dim, Frame::Inertial> expected_d4_gauge_h{};
  dispatch(6.0, frozen_gauge);
  gh::gauges::damped_harmonic_rollon(
      make_not_null(&expected_gauge_h), make_not_null(&expected_d4_gauge_h),
      initial_gauge_h, d4_initial_gauge_h, lapse, shift,
      sqrt_det_spatial_metric, inverse_spatial_metric, d4_spacetime_metric,
      half_pi_two_normals, half_phi_two_normals, spacetime_metric, phi, 6.0,
      inertial_coords, 0.5, 1.5, 2.5, 2, 4, 6, 1.0, 10.0, 100.0);
  CHECK_ITERABLE_APPROX(gauge_h, expected_gauge_h);
  CHECK_ITERABLE_APPROX(d4_gauge_h, expected_d4_gauge_h);
  CHECK_FALSE(gauge_h == initial_gauge_h);

  // After the roll-on the gauge is the damped harmonic gauge, and the frozen
  // gauge is not needed anymore.
  gh::gauges::damped_harmonic(
      make_not_null(&expected_gauge_h), make_not_null(&expected_d4_gauge_h),
      lapse, shift, sqrt_det_spatial_metric, inverse_spatial_metric,
      d4_spacetime_metric, half_pi_two_normals, half_phi_two_normals,
      spacetime_metric, phi, inertial_coords, 0.5, 1.5, 2.5, 2, 4, 6, 100.0);
  dispatch(31.0, frozen_gauge);
  CHECK_ITERABLE_APPROX(gauge_h, expected_gauge_h);
  CHECK_ITERABLE_APPROX(d4_gauge_h, expected_d4_gauge_h);
  dispatch(31.0, {});
  CHECK_ITERABLE_APPROX(gauge_h, expected_gauge_h);
  CHECK_ITERABLE_APPROX(d4_gauge_h, expected_d4_gauge_h);
  // The gauge is continuous across the time when the frozen gauge is dropped
  dispatch(30.0, frozen_gauge);
  CHECK(rollon_gauge.initial_gauge_is_active(30.0) == false);
  dispatch(24.0, frozen_gauge);
  CHECK(rollon_gauge.initial_gauge_is_active(24.0));
  Approx custom_approx = Approx::custom().epsilon(1.e-11).scale(1.0);
  CHECK_ITERABLE_CUSTOM_APPROX(gauge_h, expected_gauge_h, custom_approx);

  CHECK_THROWS_WITH(
      dispatch(0.5, {}),
      Catch::Matchers::ContainsSubstring(
          "The frozen initial gauge source function has 0 grid points"));
}
}  // namespace

SPECTRE_TEST_CASE("Unit.Evolution.Systems.GH.Gauge.DampedHarmonicRollon",
                  "[Unit][Evolution]") {
  gh::gauges::register_derived_with_charm();
  MAKE_GENERATOR(generator);
  test_initial_gauge_weight<1>();
  test_initial_gauge_weight<2>();
  test_initial_gauge_weight<3>();
  test_gauge_and_spacetime_derivative<1>(make_not_null(&generator));
  test_gauge_and_spacetime_derivative<2>(make_not_null(&generator));
  test_gauge_and_spacetime_derivative<3>(make_not_null(&generator));
}
