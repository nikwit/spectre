// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "DataStructures/DataBox/DataBox.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "DataStructures/VariablesTag.hpp"
#include "Domain/CoordinateMaps/CoordinateMap.hpp"
#include "Domain/CoordinateMaps/CoordinateMap.tpp"
#include "Domain/CoordinateMaps/Identity.hpp"
#include "Domain/CoordinateMaps/Tags.hpp"
#include "Domain/CoordinateMaps/TimeDependent/CubicScale.hpp"
#include "Domain/Creators/Tags/FunctionsOfTime.hpp"
#include "Domain/ElementMap.hpp"
#include "Domain/FunctionsOfTime/FunctionOfTime.hpp"
#include "Domain/FunctionsOfTime/PiecewisePolynomial.hpp"
#include "Domain/Tags.hpp"
#include "Evolution/Initialization/Tags.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/Actions/SetInitialData.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/Constraints.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonic.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonicRollon.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Dispatch.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Gauges.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/HalfPiPhiTwoNormals.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/SetPiAndPhiFromConstraints.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Tags/FrozenGauge.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Tags/GaugeCondition.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/Tags.hpp"
#include "Framework/ActionTesting.hpp"
#include "Framework/TestHelpers.hpp"
#include "Helpers/DataStructures/DataBox/TestHelpers.hpp"
#include "Helpers/DataStructures/MakeWithRandomValues.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Factory.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpacetimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Lapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/Shift.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalOneForm.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalVector.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpatialMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "Time/Tags/Time.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Serialization/RegisterDerivedClassesWithCharm.hpp"
#include "Utilities/TMPL.hpp"

namespace {
template <size_t Dim>
using evolved_vars_tags =
    tmpl::list<gr::Tags::SpacetimeMetric<DataVector, Dim>,
               gh::Tags::Pi<DataVector, Dim>, gh::Tags::Phi<DataVector, Dim>>;

template <typename Metavariables>
struct Component {
  using metavariables = Metavariables;
  using chare_type = ActionTesting::MockArrayChare;
  using array_index = int;
  using simple_tags = db::AddSimpleTags<
      ::Tags::Time,
      ::Tags::Variables<evolved_vars_tags<Metavariables::volume_dim>>,
      domain::Tags::Mesh<Metavariables::volume_dim>,
      domain::Tags::ElementMap<Metavariables::volume_dim, Frame::Grid>,
      domain::CoordinateMaps::Tags::CoordinateMap<Metavariables::volume_dim,
                                                  Frame::Grid, Frame::Inertial>,
      domain::Tags::FunctionsOfTimeInitialize,
      domain::Tags::Coordinates<Metavariables::volume_dim,
                                Frame::ElementLogical>>;
  using compute_tags = db::AddComputeTags<>;

  using phase_dependent_action_list = tmpl::list<
      Parallel::PhaseActions<Parallel::Phase::Initialization,
                             tmpl::list<ActionTesting::InitializeDataBox<
                                 simple_tags, compute_tags>>>,
      Parallel::PhaseActions<
          Parallel::Phase::Testing,
          tmpl::list<gh::gauges::SetPiAndPhiFromConstraints<
              gh::Solutions::all_solutions<Metavariables::volume_dim>,
              Metavariables::volume_dim>>>>;
};

template <size_t Dim>
struct Metavariables {
  static constexpr size_t volume_dim = Dim;
  using component_list = tmpl::list<Component<Metavariables>>;
};

template <size_t Dim>
void test(const gsl::not_null<std::mt19937*> generator) {
  CAPTURE(Dim);
  using metavariables = Metavariables<Dim>;
  using component = Component<metavariables>;
  using MockRuntimeSystem = ActionTesting::MockRuntimeSystem<metavariables>;

  register_classes_with_charm<
      domain::CoordinateMap<Frame::BlockLogical, Frame::Grid,
                            domain::CoordinateMaps::Identity<Dim>>,
      domain::CoordinateMap<Frame::Grid, Frame::Inertial,
                            domain::CoordinateMaps::Identity<Dim>>,
      gh::gauges::DampedHarmonic>();

  std::uniform_real_distribution<> metric_dist(0.1, 1.);
  std::uniform_real_distribution<> deriv_dist(-1.e-5, 1.e-5);

  const Mesh<Dim> mesh{5, Spectral::Basis::Legendre,
                       Spectral::Quadrature::GaussLobatto};
  const size_t num_points = mesh.number_of_grid_points();
  Variables<evolved_vars_tags<Dim>> evolved_vars{mesh.number_of_grid_points()};
  get<gh::Tags::Pi<DataVector, Dim>>(evolved_vars) =
      make_with_random_values<tnsr::aa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&deriv_dist), num_points);
  get<gh::Tags::Phi<DataVector, Dim>>(evolved_vars) =
      make_with_random_values<tnsr::iaa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&deriv_dist), num_points);
  get<gr::Tags::SpacetimeMetric<DataVector, Dim>>(evolved_vars) =
      make_with_random_values<tnsr::aa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&metric_dist), num_points);
  get<0, 0>(get<gr::Tags::SpacetimeMetric<DataVector, Dim>>(evolved_vars)) +=
      -2.0;
  for (size_t i = 0; i < Dim; ++i) {
    get<gr::Tags::SpacetimeMetric<DataVector, Dim>>(evolved_vars)
        .get(i + 1, i + 1) += 4.0;
    get<gr::Tags::SpacetimeMetric<DataVector, Dim>>(evolved_vars)
        .get(i + 1, 0) *= 0.01;
  }

  // Testing SetPiAndPhiFromConstraints = False.
  {
    MockRuntimeSystem runner{
        {std::unique_ptr<gh::gauges::GaugeCondition>(
            std::make_unique<gh::gauges::DampedHarmonic>(
                100., std::array{1.2, 1.5, 1.7}, std::array{2, 4, 6}))},
        {false}};
    ActionTesting::emplace_component_and_initialize<component>(
        &runner, 0,
        {0., evolved_vars, mesh,
         ElementMap<Dim, Frame::Grid>{
             ElementId<Dim>{0},
             domain::make_coordinate_map_base<Frame::BlockLogical, Frame::Grid>(
                 domain::CoordinateMaps::Identity<Dim>{})},
         domain::make_coordinate_map_base<Frame::Grid, Frame::Inertial>(
             domain::CoordinateMaps::Identity<Dim>{}),
         std::unordered_map<
             std::string,
             std::unique_ptr<domain::FunctionsOfTime::FunctionOfTime>>{},
         logical_coordinates(mesh)});

    ActionTesting::set_phase(make_not_null(&runner), Parallel::Phase::Testing);
    ActionTesting::next_action<component>(make_not_null(&runner), 0);

    // Should be exact since we didn't compute anything
    const auto& box = ActionTesting::get_databox<component>(runner, 0);
    CHECK(get<gh::Tags::Pi<DataVector, Dim>>(evolved_vars) ==
          db::get<gh::Tags::Pi<DataVector, Dim>>(box));
    CHECK(get<gh::Tags::Phi<DataVector, Dim>>(evolved_vars) ==
          db::get<gh::Tags::Phi<DataVector, Dim>>(box));
    // The frozen gauge is only set for the roll-on gauge condition
    CHECK(db::get<gh::gauges::Tags::FrozenGauge<Dim>>(box) ==
          Variables<gh::gauges::Tags::frozen_gauge_tags<Dim>>{num_points, 0.0});
  }

  MockRuntimeSystem runner{
      {std::unique_ptr<gh::gauges::GaugeCondition>(
          std::make_unique<gh::gauges::DampedHarmonic>(
              100., std::array{1.2, 1.5, 1.7}, std::array{2, 4, 6}))},
      {true}};
  ActionTesting::emplace_component_and_initialize<component>(
      &runner, 0,
      {0., evolved_vars, mesh,
       ElementMap<Dim, Frame::Grid>{
           ElementId<Dim>{0},
           domain::make_coordinate_map_base<Frame::BlockLogical, Frame::Grid>(
               domain::CoordinateMaps::Identity<Dim>{})},
       domain::make_coordinate_map_base<Frame::Grid, Frame::Inertial>(
           domain::CoordinateMaps::Identity<Dim>{}),
       std::unordered_map<
           std::string,
           std::unique_ptr<domain::FunctionsOfTime::FunctionOfTime>>{},
       logical_coordinates(mesh)});

  ActionTesting::set_phase(make_not_null(&runner), Parallel::Phase::Testing);
  ActionTesting::next_action<component>(make_not_null(&runner), 0);

  // Verify that the gauge constraint is satisfied
  const auto& box = ActionTesting::get_databox<component>(runner, 0);
  const auto& spacetime_metric =
      db::get<gr::Tags::SpacetimeMetric<DataVector, Dim>>(box);
  const auto& pi = db::get<gh::Tags::Pi<DataVector, Dim>>(box);
  const auto& phi = db::get<gh::Tags::Phi<DataVector, Dim>>(box);
  CHECK(db::get<gh::gauges::Tags::FrozenGauge<Dim>>(box) ==
        Variables<gh::gauges::Tags::frozen_gauge_tags<Dim>>{num_points, 0.0});

  const auto spatial_metric = gr::spatial_metric(spacetime_metric);
  auto [sqrt_det_spatial_metric, inverse_spatial_metric] =
      determinant_and_inverse(spatial_metric);
  get(sqrt_det_spatial_metric) = sqrt(get(sqrt_det_spatial_metric));
  const auto shift = gr::shift(spacetime_metric, inverse_spatial_metric);
  const auto lapse = gr::lapse(shift, spacetime_metric);
  const auto inverse_spacetime_metric =
      gr::inverse_spacetime_metric(lapse, shift, inverse_spatial_metric);
  const auto spacetime_normal_one_form =
      gr::spacetime_normal_one_form<DataVector, Dim, Frame::Inertial>(lapse);
  const auto spacetime_normal_vector =
      gr::spacetime_normal_vector(lapse, shift);
  tnsr::abb<DataVector, Dim, Frame::Inertial> d4_spacetime_metric{};
  gh::spacetime_derivative_of_spacetime_metric(
      make_not_null(&d4_spacetime_metric), lapse, shift, pi, phi);

  Scalar<DataVector> half_pi_two_normals{get(lapse).size(), 0.0};
  tnsr::i<DataVector, Dim, Frame::Inertial> half_phi_two_normals{
      get(lapse).size(), 0.0};
  for (size_t a = 0; a < Dim + 1; ++a) {
    get(half_pi_two_normals) += spacetime_normal_vector.get(a) *
                                spacetime_normal_vector.get(a) * pi.get(a, a);
    for (size_t i = 0; i < Dim; ++i) {
      half_phi_two_normals.get(i) += 0.5 * spacetime_normal_vector.get(a) *
                                     spacetime_normal_vector.get(a) *
                                     phi.get(i, a, a);
    }
    for (size_t b = a + 1; b < Dim + 1; ++b) {
      get(half_pi_two_normals) += 2.0 * spacetime_normal_vector.get(a) *
                                  spacetime_normal_vector.get(b) * pi.get(a, b);
      for (size_t i = 0; i < Dim; ++i) {
        half_phi_two_normals.get(i) += spacetime_normal_vector.get(a) *
                                       spacetime_normal_vector.get(b) *
                                       phi.get(i, a, b);
      }
    }
  }
  get(half_pi_two_normals) *= 0.5;

  tnsr::a<DataVector, Dim, Frame::Inertial> gauge_h(num_points);
  tnsr::ab<DataVector, Dim, Frame::Inertial> d4_gauge_h(num_points);
  gh::gauges::dispatch<gh::Solutions::all_solutions<Dim>>(
      make_not_null(&gauge_h), make_not_null(&d4_gauge_h), lapse, shift,
      sqrt_det_spatial_metric, inverse_spatial_metric, d4_spacetime_metric,
      half_pi_two_normals, half_phi_two_normals, spacetime_metric, phi, mesh,
      db::get<::Tags::Time>(box),
      db::get<domain::CoordinateMaps::Tags::CoordinateMap<Dim, Frame::Grid,
                                                          Frame::Inertial>>(
          box)(db::get<domain::Tags::ElementMap<Dim, Frame::Grid>>(box)(
          db::get<domain::Tags::Coordinates<Dim, Frame::ElementLogical>>(box))),
      {}, db::get<gh::gauges::Tags::GaugeCondition>(box), {}, {});

  const auto gauge_constraint = gh::gauge_constraint(
      gauge_h, spacetime_normal_one_form, spacetime_normal_vector,
      inverse_spatial_metric, inverse_spacetime_metric, pi, phi);
  const tnsr::a<DataVector, Dim, Frame::Inertial> expected_gauge_constraint{
      get<0>(gauge_constraint).size(), 0.};

  Approx local_approx = Approx::custom().epsilon(1.e-10).scale(1.);
  CHECK_ITERABLE_CUSTOM_APPROX(gauge_constraint, expected_gauge_constraint,
                               local_approx);
}

// Test the initialization of the frozen gauge for the roll-on gauge condition
template <size_t Dim>
void test_rollon(const gsl::not_null<std::mt19937*> generator,
                 const bool moving_mesh, const bool with_weights) {
  CAPTURE(Dim);
  CAPTURE(moving_mesh);
  CAPTURE(with_weights);
  using metavariables = Metavariables<Dim>;
  using component = Component<metavariables>;
  using MockRuntimeSystem = ActionTesting::MockRuntimeSystem<metavariables>;
  using CubicScale = domain::CoordinateMaps::TimeDependent::CubicScale<Dim>;
  using FunctionsOfTime = std::unordered_map<
      std::string, std::unique_ptr<domain::FunctionsOfTime::FunctionOfTime>>;
  using FrozenGauge = Variables<gh::gauges::Tags::frozen_gauge_tags<Dim>>;

  register_classes_with_charm<
      domain::CoordinateMap<Frame::Grid, Frame::Inertial, CubicScale>,
      domain::FunctionsOfTime::PiecewisePolynomial<3>,
      gh::gauges::DampedHarmonicRollon>();

  const double time = 0.3;
  const auto make_functions_of_time = []() {
    FunctionsOfTime functions_of_time{};
    functions_of_time["ExpansionA"] =
        std::make_unique<domain::FunctionsOfTime::PiecewisePolynomial<3>>(
            -1.0, std::array<DataVector, 4>{{{1.0}, {0.02}, {0.03}, {-0.02}}},
            std::numeric_limits<double>::infinity());
    functions_of_time["ExpansionB"] =
        std::make_unique<domain::FunctionsOfTime::PiecewisePolynomial<3>>(
            -1.0, std::array<DataVector, 4>{{{0.9}, {-0.03}, {0.01}, {0.04}}},
            std::numeric_limits<double>::infinity());
    return functions_of_time;
  };
  const auto make_grid_to_inertial_map = [&moving_mesh]()
      -> std::unique_ptr<
          domain::CoordinateMapBase<Frame::Grid, Frame::Inertial, Dim>> {
    if (moving_mesh) {
      return domain::make_coordinate_map_base<Frame::Grid, Frame::Inertial>(
          CubicScale{10.0, "ExpansionA", "ExpansionB"});
    }
    return domain::make_coordinate_map_base<Frame::Grid, Frame::Inertial>(
        domain::CoordinateMaps::Identity<Dim>{});
  };
  const auto make_gauge_condition = [](const bool local_with_weights) {
    using Weight = gh::gauges::DampedHarmonicRollon::InitialGaugeWeight;
    return std::unique_ptr<gh::gauges::GaugeCondition>(
        std::make_unique<gh::gauges::DampedHarmonicRollon>(
            100., std::array{1.2, 1.5, 1.7}, std::array{2, 4, 6}, 0.5, 10.0,
            local_with_weights ? std::optional{std::vector{
                                     Weight{{{0.3, 0.2, -0.1}}, 0.2, 1.5},
                                     Weight{{{-0.4, 0.1, 0.3}}, 0.1, 1.2}}}
                               : std::nullopt));
  };

  std::uniform_real_distribution<> metric_dist(0.1, 1.);
  std::uniform_real_distribution<> deriv_dist(-0.1, 0.1);
  const Mesh<Dim> mesh{5, Spectral::Basis::Legendre,
                       Spectral::Quadrature::GaussLobatto};
  const size_t num_points = mesh.number_of_grid_points();
  Variables<evolved_vars_tags<Dim>> evolved_vars{num_points};
  get<gh::Tags::Pi<DataVector, Dim>>(evolved_vars) =
      make_with_random_values<tnsr::aa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&deriv_dist), num_points);
  auto& initial_spacetime_metric =
      get<gr::Tags::SpacetimeMetric<DataVector, Dim>>(evolved_vars);
  initial_spacetime_metric =
      make_with_random_values<tnsr::aa<DataVector, Dim, Frame::Inertial>>(
          generator, make_not_null(&metric_dist), num_points);
  get<0, 0>(initial_spacetime_metric) += -2.0;
  for (size_t i = 0; i < Dim; ++i) {
    initial_spacetime_metric.get(i + 1, i + 1) += 4.0;
    initial_spacetime_metric.get(i + 1, 0) *= 0.1;
  }

  const auto run = [&](const bool local_with_weights,
                       const bool set_pi_and_phi_from_constraints) {
    MockRuntimeSystem runner{{make_gauge_condition(local_with_weights)},
                             {set_pi_and_phi_from_constraints}};
    ActionTesting::emplace_component_and_initialize<component>(
        &runner, 0,
        {time, evolved_vars, mesh,
         ElementMap<Dim, Frame::Grid>{
             ElementId<Dim>{0},
             domain::make_coordinate_map_base<Frame::BlockLogical, Frame::Grid>(
                 domain::CoordinateMaps::Identity<Dim>{})},
         make_grid_to_inertial_map(), make_functions_of_time(),
         logical_coordinates(mesh)});
    ActionTesting::set_phase(make_not_null(&runner), Parallel::Phase::Testing);
    ActionTesting::next_action<component>(make_not_null(&runner), 0);
    const auto& box = ActionTesting::get_databox<component>(runner, 0);
    return std::tuple{db::get<gh::Tags::Pi<DataVector, Dim>>(box),
                      db::get<gh::Tags::Phi<DataVector, Dim>>(box),
                      db::get<gh::gauges::Tags::FrozenGauge<Dim>>(box)};
  };

  // The gauge of the initial data can only be frozen if Pi is set from it
  CHECK_THROWS_WITH(run(with_weights, false),
                    Catch::Matchers::ContainsSubstring(
                        "setting Pi and Phi from the constraints is disabled"));

  const auto [pi, phi, frozen_gauge] = run(with_weights, true);
  const auto& spacetime_metric = initial_spacetime_metric;

  // Grid and 3+1 quantities
  const auto gauge_condition = make_gauge_condition(with_weights);
  const auto functions_of_time = make_functions_of_time();
  const auto grid_to_inertial_map = make_grid_to_inertial_map();
  tnsr::I<DataVector, Dim, Frame::Grid> grid_coords{};
  InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Grid>
      inverse_jacobian_logical_to_grid{num_points, 0.0};
  {
    const auto logical_coords = logical_coordinates(mesh);
    grid_coords = tnsr::I<DataVector, Dim, Frame::Grid>{num_points};
    for (size_t i = 0; i < Dim; ++i) {
      grid_coords.get(i) = logical_coords.get(i);
      inverse_jacobian_logical_to_grid.get(i, i) = 1.0;
    }
  }
  const auto quantities_at_time = [&](const double local_time) {
    return grid_to_inertial_map->coords_frame_velocity_jacobians(
        grid_coords, local_time, functions_of_time);
  };
  const std::optional grid_to_inertial_quantities{quantities_at_time(time)};
  const auto& [inertial_coords, inverse_jacobian_grid_to_inertial,
               jacobian_grid_to_inertial, mesh_velocity] =
      *grid_to_inertial_quantities;
  InverseJacobian<DataVector, Dim, Frame::ElementLogical, Frame::Inertial>
      inverse_jacobian{num_points};
  for (size_t i = 0; i < Dim; ++i) {
    for (size_t j = 0; j < Dim; ++j) {
      inverse_jacobian.get(i, j) = inverse_jacobian_grid_to_inertial.get(i, j);
    }
  }

  const auto spatial_metric = gr::spatial_metric(spacetime_metric);
  auto [sqrt_det_spatial_metric, inverse_spatial_metric] =
      determinant_and_inverse(spatial_metric);
  get(sqrt_det_spatial_metric) = sqrt(get(sqrt_det_spatial_metric));
  const auto shift = gr::shift(spacetime_metric, inverse_spatial_metric);
  const auto lapse = gr::lapse(shift, spacetime_metric);
  const auto inverse_spacetime_metric =
      gr::inverse_spacetime_metric(lapse, shift, inverse_spatial_metric);
  const auto spacetime_normal_one_form =
      gr::spacetime_normal_one_form<DataVector, Dim, Frame::Inertial>(lapse);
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

  // The gauge constraint is satisfied with the frozen gauge. The time is
  // before the start of the roll-on, so the gauge is the frozen gauge.
  tnsr::a<DataVector, Dim, Frame::Inertial> gauge_h(num_points);
  tnsr::ab<DataVector, Dim, Frame::Inertial> d4_gauge_h(num_points);
  gh::gauges::dispatch<gh::Solutions::all_solutions<Dim>>(
      make_not_null(&gauge_h), make_not_null(&d4_gauge_h), lapse, shift,
      sqrt_det_spatial_metric, inverse_spatial_metric, d4_spacetime_metric,
      half_pi_two_normals, half_phi_two_normals, spacetime_metric, phi, mesh,
      time, inertial_coords, inverse_jacobian, *gauge_condition, frozen_gauge,
      moving_mesh ? grid_to_inertial_quantities : std::nullopt);
  const auto gauge_constraint = gh::gauge_constraint(
      gauge_h, spacetime_normal_one_form, spacetime_normal_vector,
      inverse_spatial_metric, inverse_spacetime_metric, pi, phi);
  Approx local_approx = Approx::custom().epsilon(1.e-10).scale(1.);
  CHECK_ITERABLE_CUSTOM_APPROX(
      gauge_constraint,
      (tnsr::a<DataVector, Dim, Frame::Inertial>{num_points, 0.0}),
      local_approx);
  CHECK(max(abs(get<0>(gauge_h))) > 1.0e-3);

  // Without weights the lapse and shift are frozen in the grid frame, and
  // with weights the frozen gauge is multiplied by the weight.
  const auto [unweighted_pi, unweighted_phi, unweighted_frozen_gauge] =
      run(false, true);
  CHECK(unweighted_phi == phi);
  if (with_weights) {
    const auto weight =
        dynamic_cast<const gh::gauges::DampedHarmonicRollon&>(*gauge_condition)
            .initial_gauge_weight(grid_coords);
    CHECK_FALSE(get(weight) == DataVector(num_points, 1.0));
    FrozenGauge expected_frozen_gauge = unweighted_frozen_gauge;
    expected_frozen_gauge *= get(weight);
    CHECK_VARIABLES_CUSTOM_APPROX(frozen_gauge, expected_frozen_gauge,
                                  local_approx);
    return;
  }
  const auto dt_lapse =
      gh::time_deriv_of_lapse(lapse, shift, spacetime_normal_vector, phi, pi);
  const auto d_lapse =
      gh::spatial_deriv_of_lapse(lapse, spacetime_normal_vector, phi);
  const auto dt_shift = gh::time_deriv_of_shift(
      lapse, shift, inverse_spatial_metric, spacetime_normal_vector, phi, pi);
  const auto d_shift = gh::spatial_deriv_of_shift(
      lapse, inverse_spacetime_metric, spacetime_normal_vector, phi);
  // The lapse is constant along the worldlines of the grid points
  DataVector comoving_dt_lapse = get(dt_lapse);
  for (size_t k = 0; k < Dim; ++k) {
    comoving_dt_lapse += mesh_velocity.get(k) * d_lapse.get(k);
  }
  CHECK_ITERABLE_CUSTOM_APPROX(comoving_dt_lapse, DataVector(num_points, 0.0),
                               local_approx);
  // The grid-frame components of the shift of the grid coordinates,
  //   \beta'^j = (\partial x'^j / \partial x^i) (\beta^i + v^i),
  // are constant along the worldlines of the grid points. The time
  // derivatives of the inverse Jacobian and the mesh velocity at fixed grid
  // coordinates are computed with finite differences in time.
  const double time_step = 1.0e-3;
  const auto plus_one = quantities_at_time(time + time_step);
  const auto plus_two = quantities_at_time(time + 2.0 * time_step);
  const auto minus_one = quantities_at_time(time - time_step);
  const auto minus_two = quantities_at_time(time - 2.0 * time_step);
  const auto finite_difference = [&time_step](const DataVector& two_back,
                                              const DataVector& one_back,
                                              const DataVector& one_ahead,
                                              const DataVector& two_ahead) {
    return DataVector{(8.0 * (one_ahead - one_back) - (two_ahead - two_back)) /
                      (12.0 * time_step)};
  };
  for (size_t j = 0; j < Dim; ++j) {
    CAPTURE(j);
    DataVector comoving_dt_grid_shift{num_points, 0.0};
    for (size_t i = 0; i < Dim; ++i) {
      const DataVector dt_inverse_jacobian = finite_difference(
          std::get<1>(minus_two).get(j, i), std::get<1>(minus_one).get(j, i),
          std::get<1>(plus_one).get(j, i), std::get<1>(plus_two).get(j, i));
      const DataVector acceleration = finite_difference(
          std::get<3>(minus_two).get(i), std::get<3>(minus_one).get(i),
          std::get<3>(plus_one).get(i), std::get<3>(plus_two).get(i));
      DataVector comoving_dt_shift = dt_shift.get(i);
      for (size_t k = 0; k < Dim; ++k) {
        comoving_dt_shift += mesh_velocity.get(k) * d_shift.get(k, i);
      }
      comoving_dt_grid_shift +=
          dt_inverse_jacobian * (shift.get(i) + mesh_velocity.get(i)) +
          inverse_jacobian_grid_to_inertial.get(j, i) *
              (comoving_dt_shift + acceleration);
    }
    CHECK_ITERABLE_CUSTOM_APPROX(comoving_dt_grid_shift,
                                 DataVector(num_points, 0.0), local_approx);
  }
  if (moving_mesh) {
    // Make sure the test is not trivial
    CHECK(max(abs(get(dt_lapse))) > 1.0e-4);
    CHECK(max(abs(get<0>(dt_shift))) > 1.0e-4);
  } else {
    CHECK_ITERABLE_CUSTOM_APPROX(get(dt_lapse), DataVector(num_points, 0.0),
                                 local_approx);
  }
}

SPECTRE_TEST_CASE("Unit.Evolution.Systems.GH.Gauge.SetPiAndPhiFromConstraints",
                  "[Unit][Evolution][Actions]") {
  MAKE_GENERATOR(generator);
  test<1>(make_not_null(&generator));
  test<2>(make_not_null(&generator));
  test<3>(make_not_null(&generator));
  for (const bool moving_mesh : {false, true}) {
    for (const bool with_weights : {false, true}) {
      test_rollon<1>(make_not_null(&generator), moving_mesh, with_weights);
      test_rollon<2>(make_not_null(&generator), moving_mesh, with_weights);
      test_rollon<3>(make_not_null(&generator), moving_mesh, with_weights);
    }
  }
}
}  // namespace
