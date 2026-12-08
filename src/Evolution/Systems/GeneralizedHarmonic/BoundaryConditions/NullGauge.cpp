// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Evolution/Systems/GeneralizedHarmonic/BoundaryConditions/NullGauge.hpp"

#include <cmath>

#include "DataStructures/Tensor/Expressions/Evaluate.hpp"
#include "PointwiseFunctions/GeneralRelativity/Christoffel.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpacetimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/InterfaceNullNormal.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalOneForm.hpp"
#include "Utilities/GenerateInstantiations.hpp"

namespace gh::BoundaryConditions {
template <size_t Dim>
std::unique_ptr<domain::BoundaryConditions::BoundaryCondition>
NullGauge<Dim>::get_clone() const {
  return std::make_unique<NullGauge>(*this);
}

template <size_t Dim>
std::optional<std::string> NullGauge<Dim>::dg_ghost(
    gsl::not_null<tnsr::aa<DataVector, Dim>*> ghost_metric,
    gsl::not_null<tnsr::aa<DataVector, Dim>*> ghost_pi,
    gsl::not_null<tnsr::iaa<DataVector, Dim>*> ghost_phi,
    gsl::not_null<Scalar<DataVector>*> ghost_gamma1,
    gsl::not_null<Scalar<DataVector>*> ghost_gamma2,
    gsl::not_null<Scalar<DataVector>*> ghost_lapse,
    gsl::not_null<tnsr::I<DataVector, Dim>*> ghost_shift,
    gsl::not_null<tnsr::II<DataVector, Dim>*> ghost_inverse_spatial_metric,
    const std::optional<tnsr::I<DataVector, Dim>>& /*face_mesh_velocity*/,
    const tnsr::i<DataVector, Dim>& normal_covector,
    const tnsr::I<DataVector, Dim>& normal_vector,
    const tnsr::aa<DataVector, Dim>& spacetime_metric,
    const tnsr::aa<DataVector, Dim>& pi, const tnsr::iaa<DataVector, Dim>& phi,
    const tnsr::I<DataVector, Dim>& /*coords*/,
    const Scalar<DataVector>& gamma1, const Scalar<DataVector>& gamma2,
    const Scalar<DataVector>& lapse, const tnsr::I<DataVector, Dim>& shift,
    const tnsr::AA<DataVector, Dim>& inverse_spacetime_metric,
    const tnsr::A<DataVector, Dim>& spacetime_unit_normal_vector,
    const tnsr::iaa<DataVector, Dim>& /*three_index_constraint*/,
    const tnsr::a<DataVector, Dim>& /*gauge_source*/,
    const tnsr::ab<DataVector, Dim>& /*spacetime_deriv_gauge_source*/,
    const tnsr::aa<DataVector, Dim>& /*logical_dt_spacetime_metric*/,
    const tnsr::aa<DataVector, Dim>& /*logical_dt_pi*/,
    const tnsr::iaa<DataVector, Dim>& /*logical_dt_phi*/,
    const tnsr::iaa<DataVector, Dim>& /*d_spacetime_metric*/,
    const tnsr::iaa<DataVector, Dim>& /*d_pi*/,
    const tnsr::ijaa<DataVector, Dim>& /*d_phi*/, double /*time*/) const {
  *ghost_metric = spacetime_metric;
  *ghost_gamma1 = gamma1;
  *ghost_gamma2 = gamma2;
  *ghost_lapse = lapse;
  *ghost_shift = shift;
  for (size_t i = 0; i < Dim; ++i) {
    for (size_t j = i; j < Dim; ++j) {
      ghost_inverse_spatial_metric->get(i, j) =
          inverse_spacetime_metric.get(i + 1, j + 1) +
          spacetime_unit_normal_vector.get(i + 1) *
              spacetime_unit_normal_vector.get(j + 1);
    }
  }

  const auto ell = gr::interface_null_normal(spacetime_unit_normal_vector,
                                             normal_vector, 1.);
  const auto k = gr::interface_null_normal(
      gr::spacetime_normal_one_form<DataVector, Dim, Frame::Inertial>(lapse),
      normal_covector, shift, -1.);
  tnsr::abb<DataVector, Dim> deriv_metric(get(lapse).size());
  gh::spacetime_derivative_of_spacetime_metric(make_not_null(&deriv_metric),
                                               lapse, shift, pi, phi);
  const auto christoffel = gr::christoffel_first_kind(deriv_metric);
  const auto acceleration = tenex::evaluate<ti::a>(
      christoffel(ti::a, ti::b, ti::c) * ell(ti::B) * ell(ti::C));

  for (size_t a = 0; a <= Dim; ++a) {
    for (size_t b = a; b <= Dim; ++b) {
      const DataVector delta_pi =
          -(k.get(a) * acceleration.get(b) + k.get(b) * acceleration.get(a)) /
          sqrt(2.);
      ghost_pi->get(a, b) = pi.get(a, b) + delta_pi;
      for (size_t i = 0; i < Dim; ++i) {
        ghost_phi->get(i, a, b) =
            phi.get(i, a, b) - normal_covector.get(i) * delta_pi;
      }
    }
  }
  return {};
}

template <size_t Dim>
PUP::able::PUP_ID NullGauge<Dim>::my_PUP_ID = 0;

#define DIM(data) BOOST_PP_TUPLE_ELEM(0, data)
#define INSTANTIATION(r, data) template class NullGauge<DIM(data)>;

GENERATE_INSTANTIATIONS(INSTANTIATION, (1, 2, 3))

#undef INSTANTIATION
#undef DIM
}  // namespace gh::BoundaryConditions
