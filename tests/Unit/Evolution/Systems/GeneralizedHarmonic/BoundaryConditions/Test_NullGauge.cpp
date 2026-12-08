// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <memory>
#include <optional>
#include <random>
#include <tuple>

#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/EagerMath/DotProduct.hpp"
#include "DataStructures/Tensor/EagerMath/RaiseOrLowerIndex.hpp"
#include "DataStructures/Tensor/Expressions/Evaluate.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/BoundaryConditions/NullGauge.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/BoundaryCorrections/AveragedUpwindPenalty.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/Characteristics.hpp"
#include "Framework/TestCreation.hpp"
#include "Framework/TestHelpers.hpp"
#include "Helpers/DataStructures/MakeWithRandomValues.hpp"
#include "Helpers/DataStructures/RandomUnitNormal.hpp"
#include "Helpers/PointwiseFunctions/GeneralRelativity/TestHelpers.hpp"
#include "NumericalAlgorithms/DiscontinuousGalerkin/Formulation.hpp"
#include "Options/Protocols/FactoryCreation.hpp"
#include "PointwiseFunctions/GeneralRelativity/Christoffel.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpacetimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/InterfaceNullNormal.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalVector.hpp"

#include "PointwiseFunctions/MathFunctions/Sinusoid.hpp"
#include "Utilities/Serialization/RegisterDerivedClassesWithCharm.hpp"

namespace {
template <size_t Dim>
struct Metavariables {
  struct factory_creation
      : tt::ConformsTo<Options::protocols::FactoryCreation> {
    using factory_classes = tmpl::map<
        tmpl::pair<MathFunction<1, Frame::Inertial>,
                   tmpl::list<MathFunctions::Sinusoid<1, Frame::Inertial>>>,
        tmpl::pair<gh::BoundaryConditions::BoundaryCondition<Dim>,
                   tmpl::list<gh::BoundaryConditions::NullGauge<Dim>,
                              gh::BoundaryConditions::
                                  ConstraintPreservingBjorhus<Dim>>>>;
  };
};

template <size_t Dim>
void test_null_gauge() {
  CAPTURE(Dim);
  MAKE_GENERATOR(gen);
  const size_t size = 5;
  const DataVector used_for_size(size);
  const Scalar<DataVector> lapse(size, 0.9), gamma1(size, -1.),
      gamma2(size, 0.6);
  std::uniform_real_distribution<double> dist(-0.2, 0.2);
  const auto spatial_metric =
      TestHelpers::gr::random_spatial_metric<Dim>(&gen, used_for_size);
  const auto inv_spatial = determinant_and_inverse(spatial_metric).second;
  const auto normal = random_unit_normal(&gen, spatial_metric);
  const auto s = raise_or_lower_index(normal, spatial_metric);
  const auto shift = make_with_random_values<tnsr::I<DataVector, Dim>>(
      make_not_null(&gen), make_not_null(&dist), used_for_size);
  const auto metric = gr::spacetime_metric(lapse, shift, spatial_metric);
  const auto inverse = determinant_and_inverse(metric).second;
  const auto n = gr::spacetime_normal_vector(lapse, shift);
  const auto ell = gr::interface_null_normal(n, normal, 1.);
  const auto k =
      raise_or_lower_index(gr::interface_null_normal(n, normal, -1.), metric);
  const auto pi = make_with_random_values<tnsr::aa<DataVector, Dim>>(
      make_not_null(&gen), make_not_null(&dist), used_for_size);
  const auto phi = make_with_random_values<tnsr::iaa<DataVector, Dim>>(
      make_not_null(&gen), make_not_null(&dist), used_for_size);
  const tnsr::I<DataVector, Dim> coords(size, 10.);
  const tnsr::a<DataVector, Dim> gauge_source(size, 0.);
  const tnsr::ab<DataVector, Dim> d_gauge_source(size, 0.);
  const tnsr::ijaa<DataVector, Dim> d_phi(size, 0.);
  const double time = 0.5;
  std::optional<tnsr::I<DataVector, Dim>> mesh_velocity{};
  const auto face_args =
      std::tie(mesh_velocity, s, normal, metric, pi, phi, coords, gamma1,
               gamma2, lapse, shift, inverse, n, phi, gauge_source,
               d_gauge_source, pi, pi, phi, phi, phi, d_phi, time);

  // The complement of the gauge sector is the restriction to pairs of
  // vectors orthogonal to k. The vectors e_i + k_i ell span that subspace.
  const auto check_only_gauge_changed = [&](const auto& before,
                                            const auto& after) {
    using namespace gh::Tags;
    using Fr = Frame::Inertial;
    CHECK_ITERABLE_APPROX((get<VSpacetimeMetric<DataVector, Dim, Fr>>(before)),
                          (get<VSpacetimeMetric<DataVector, Dim, Fr>>(after)));
    CHECK_ITERABLE_APPROX((get<VPlus<DataVector, Dim, Fr>>(before)),
                          (get<VPlus<DataVector, Dim, Fr>>(after)));
    CHECK_ITERABLE_APPROX((get<VZero<DataVector, Dim, Fr>>(before)),
                          (get<VZero<DataVector, Dim, Fr>>(after)));
    const auto& old_minus = get<VMinus<DataVector, Dim, Fr>>(before);
    const auto& new_minus = get<VMinus<DataVector, Dim, Fr>>(after);
    for (size_t i = 0; i < Dim; ++i) {
      for (size_t j = i; j < Dim; ++j) {
        DataVector difference(size, 0.);
        for (size_t a = 0; a <= Dim; ++a) {
          for (size_t b = 0; b <= Dim; ++b) {
            difference += ((a == i + 1 ? 1. : 0.) + k.get(i + 1) * ell.get(a)) *
                          ((b == j + 1 ? 1. : 0.) + k.get(j + 1) * ell.get(b)) *
                          (new_minus.get(a, b) - old_minus.get(a, b));
          }
        }
        CHECK(max(abs(difference)) < 1.e-12);
      }
    }
  };

  using NullGauge = gh::BoundaryConditions::NullGauge<Dim>;
  using Bjorhus = gh::BoundaryConditions::ConstraintPreservingBjorhus<Dim>;
  tnsr::aa<DataVector, Dim> ghost_metric(size), ghost_pi(size);
  tnsr::iaa<DataVector, Dim> ghost_phi(size);
  Scalar<DataVector> ghost_gamma1(size), ghost_gamma2(size), ghost_lapse(size);
  tnsr::I<DataVector, Dim> ghost_shift(size);
  tnsr::II<DataVector, Dim> ghost_inv_spatial(size);
  REQUIRE_FALSE(std::apply(
      [&](const auto&... args) {
        return NullGauge{}.dg_ghost(
            make_not_null(&ghost_metric), make_not_null(&ghost_pi),
            make_not_null(&ghost_phi), make_not_null(&ghost_gamma1),
            make_not_null(&ghost_gamma2), make_not_null(&ghost_lapse),
            make_not_null(&ghost_shift), make_not_null(&ghost_inv_spatial),
            args...);
      },
      face_args));
  CHECK_ITERABLE_APPROX(ghost_gamma1, gamma1);
  CHECK_ITERABLE_APPROX(ghost_gamma2, gamma2);
  CHECK_ITERABLE_APPROX(ghost_lapse, lapse);
  CHECK_ITERABLE_APPROX(ghost_shift, shift);
  CHECK_ITERABLE_APPROX(ghost_inv_spatial, inv_spatial);
  check_only_gauge_changed(
      gh::characteristic_fields(gamma2, inv_spatial, metric, pi, phi, s),
      gh::characteristic_fields(gamma2, inv_spatial, ghost_metric, ghost_pi,
                                ghost_phi, s));

  tnsr::abb<DataVector, Dim> derivative(size);
  gh::spacetime_derivative_of_spacetime_metric(
      make_not_null(&derivative), lapse, shift, ghost_pi, ghost_phi);
  const auto christoffel = gr::christoffel_second_kind(derivative, inverse);
  const auto residual = tenex::evaluate<ti::A>(
      christoffel(ti::A, ti::b, ti::c) * ell(ti::B) * ell(ti::C));
  for (const auto& component : residual) {
    CHECK(max(abs(component)) < 1.e-12);
  }

  // Check the speed and sign of the penalty on a moving face. The second
  // velocity makes u^- outgoing, so its ghost trace drops out of the flux.
  auto exterior_normal = s;
  for (auto& component : exterior_normal) {
    component *= -1.;
  }
  tnsr::aa<DataVector, Dim> dt_metric(size), dt_pi(size);
  tnsr::iaa<DataVector, Dim> dt_phi(size);
  for (const double speed : {-0.1, -2.}) {
    mesh_velocity = normal;
    for (auto& component : *mesh_velocity) {
      component *= speed;
    }
    gh::BoundaryCorrections::AveragedUpwindPenalty<Dim>{}.dg_boundary_terms(
        make_not_null(&dt_metric), make_not_null(&dt_pi),
        make_not_null(&dt_phi), metric, pi, phi, gamma1, gamma2, s,
        *mesh_velocity, ghost_metric, ghost_pi, ghost_phi, ghost_gamma1,
        ghost_gamma2, exterior_normal, *mesh_velocity,
        dg::Formulation::StrongInertial);
    DataVector incoming_speed =
        -get(lapse) - get(dot_product(s, shift)) - speed;
    for (double& value : incoming_speed) {
      value = std::min(value, 0.);
    }
    for (size_t a = 0; a <= Dim; ++a) {
      for (size_t b = a; b <= Dim; ++b) {
        CHECK(max(abs(dt_metric.get(a, b))) < 1.e-12);
        CHECK_ITERABLE_APPROX(
            dt_pi.get(a, b),
            incoming_speed * (ghost_pi.get(a, b) - pi.get(a, b)));
        for (size_t i = 0; i < Dim; ++i) {
          CHECK_ITERABLE_APPROX(
              dt_phi.get(i, a, b),
              incoming_speed * (ghost_phi.get(i, a, b) - phi.get(i, a, b)));
        }
      }
    }
  }

  mesh_velocity.reset();
  register_classes_with_charm<NullGauge,
                              MathFunctions::Sinusoid<1, Frame::Inertial>>();
  for (const std::string type :
       {"ConstraintPreserving", "ConstraintPreservingPhysical"}) {
    const std::string options =
        ":\n  Type: " + type +
        (Dim == 3
             ? "\n  IncomingWaveProfile:\n    Sinusoid:\n"
               "      Amplitude: 1.2\n      Wavenumber: 0.7\n      Phase: 0.4"
             : "");
    const auto parse = [&](const std::string& name) {
      return TestHelpers::test_creation<
          std::unique_ptr<gh::BoundaryConditions::BoundaryCondition<Dim>>,
          Metavariables<Dim>>(name + options);
    };
    const auto correction = [&](const auto& bc) {
      REQUIRE_FALSE(std::apply(
          [&](const auto&... args) {
            return bc.dg_time_derivative(make_not_null(&dt_metric),
                                         make_not_null(&dt_pi),
                                         make_not_null(&dt_phi), args...);
          },
          face_args));
      return gh::characteristic_fields(gamma2, inv_spatial, dt_metric, dt_pi,
                                       dt_phi, s);
    };
    const auto original = parse("ConstraintPreservingBjorhus");
    const auto restored =
        serialize_and_deserialize(parse("NullGauge")->get_clone());
    const auto old_rhs = correction(dynamic_cast<const Bjorhus&>(*original));
    const auto new_rhs = correction(dynamic_cast<const NullGauge&>(*restored));
    check_only_gauge_changed(old_rhs, new_rhs);
    const auto& minus =
        get<gh::Tags::VMinus<DataVector, Dim, Frame::Inertial>>(new_rhs);
    const auto gauge_rhs =
        tenex::evaluate<ti::a>(minus(ti::a, ti::b) * ell(ti::B));
    for (const auto& component : gauge_rhs) {
      CHECK(max(abs(component)) < 1.e-12);
    }
  }
}
}  // namespace

SPECTRE_TEST_CASE("Unit.Evolution.Systems.GeneralizedHarmonic.NullGauge",
                  "[Unit][Evolution]") {
  test_null_gauge<1>();
  test_null_gauge<2>();
  test_null_gauge<3>();
}
