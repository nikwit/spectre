// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/FrozenGauge.hpp"

#include <cstddef>
#include <optional>
#include <tuple>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tags/TempTensor.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "NumericalAlgorithms/LinearOperators/PartialDerivatives.hpp"
#include "NumericalAlgorithms/LinearOperators/PartialDerivatives.tpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/SetNumberOfGridPoints.hpp"
#include "Utilities/TMPL.hpp"

namespace gh::gauges {
template <size_t Dim>
void freeze_gauge(
    const gsl::not_null<tnsr::i<DataVector, Dim, Frame::Grid>*>
        frozen_spatial_gauge_h,
    const gsl::not_null<Scalar<DataVector>*> frozen_normal_gauge_h,
    const tnsr::a<DataVector, Dim, Frame::Inertial>& gauge_h,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& shift,
    const std::optional<std::tuple<
        tnsr::I<DataVector, Dim, Frame::Inertial>,
        ::InverseJacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        ::Jacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        tnsr::I<DataVector, Dim, Frame::Inertial>>>&
        grid_to_inertial_quantities) {
  const size_t num_points = get(lapse).size();
  set_number_of_grid_points(frozen_spatial_gauge_h, num_points);
  set_number_of_grid_points(frozen_normal_gauge_h, num_points);
  if (grid_to_inertial_quantities.has_value()) {
    const auto& jacobian = std::get<2>(*grid_to_inertial_quantities);
    for (size_t j = 0; j < Dim; ++j) {
      frozen_spatial_gauge_h->get(j) = jacobian.get(0, j) * get<1>(gauge_h);
      for (size_t i = 1; i < Dim; ++i) {
        frozen_spatial_gauge_h->get(j) +=
            jacobian.get(i, j) * gauge_h.get(i + 1);
      }
    }
  } else {
    for (size_t j = 0; j < Dim; ++j) {
      frozen_spatial_gauge_h->get(j) = gauge_h.get(j + 1);
    }
  }
  get(*frozen_normal_gauge_h) = get<0>(gauge_h);
  for (size_t i = 0; i < Dim; ++i) {
    get(*frozen_normal_gauge_h) -= shift.get(i) * gauge_h.get(i + 1);
  }
  get(*frozen_normal_gauge_h) /= get(lapse);
}

template <size_t Dim>
void frozen_gauge_and_spacetime_derivative(
    const gsl::not_null<tnsr::a<DataVector, Dim, Frame::Inertial>*> gauge_h,
    const gsl::not_null<tnsr::ab<DataVector, Dim, Frame::Inertial>*> d4_gauge_h,
    const tnsr::i<DataVector, Dim, Frame::Grid>& frozen_spatial_gauge_h,
    const Scalar<DataVector>& frozen_normal_gauge_h,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& shift,
    const tnsr::a<DataVector, Dim, Frame::Inertial>& d4_lapse,
    const tnsr::aI<DataVector, Dim, Frame::Inertial>& d4_shift,
    const Mesh<Dim>& mesh,
    const InverseJacobian<DataVector, Dim, Frame::ElementLogical,
                          Frame::Inertial>& inverse_jacobian,
    const std::optional<std::tuple<
        tnsr::I<DataVector, Dim, Frame::Inertial>,
        ::InverseJacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        ::Jacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        tnsr::I<DataVector, Dim, Frame::Inertial>>>&
        grid_to_inertial_quantities) {
  const size_t num_points = get(lapse).size();
  ASSERT(get(frozen_normal_gauge_h).size() == num_points and
             mesh.number_of_grid_points() == num_points,
         "The frozen gauge source function has "
             << get(frozen_normal_gauge_h).size()
             << " grid points and the mesh has " << mesh.number_of_grid_points()
             << " grid points, but the lapse has " << num_points
             << " grid points.");
  set_number_of_grid_points(gauge_h, num_points);
  set_number_of_grid_points(d4_gauge_h, num_points);

  // Spatial components and normal component in the inertial frame. Both are
  // differentiated numerically, so they are stored in a Variables.
  using spatial_tag = ::Tags::Tempi<0, Dim, Frame::Inertial>;
  using normal_tag = ::Tags::TempScalar<1>;
  using differentiated_tags = tmpl::list<spatial_tag, normal_tag>;
  Variables<differentiated_tags> vars{num_points};
  auto& spatial_gauge_h = get<spatial_tag>(vars);
  if (grid_to_inertial_quantities.has_value()) {
    const auto& inverse_jacobian_grid_to_inertial =
        std::get<1>(*grid_to_inertial_quantities);
    for (size_t i = 0; i < Dim; ++i) {
      spatial_gauge_h.get(i) = inverse_jacobian_grid_to_inertial.get(0, i) *
                               get<0>(frozen_spatial_gauge_h);
      for (size_t j = 1; j < Dim; ++j) {
        spatial_gauge_h.get(i) += inverse_jacobian_grid_to_inertial.get(j, i) *
                                  frozen_spatial_gauge_h.get(j);
      }
    }
  } else {
    for (size_t i = 0; i < Dim; ++i) {
      spatial_gauge_h.get(i) = frozen_spatial_gauge_h.get(i);
    }
  }
  get(get<normal_tag>(vars)) = get(frozen_normal_gauge_h);

  const auto derivs =
      partial_derivatives<differentiated_tags>(vars, mesh, inverse_jacobian);
  const auto& d_spatial_gauge_h =
      get<::Tags::deriv<spatial_tag, tmpl::size_t<Dim>, Frame::Inertial>>(
          derivs);
  const auto& d_normal_gauge_h =
      get<::Tags::deriv<normal_tag, tmpl::size_t<Dim>, Frame::Inertial>>(
          derivs);

  // H_a
  get<0>(*gauge_h) = get(lapse) * get(frozen_normal_gauge_h);
  for (size_t i = 0; i < Dim; ++i) {
    gauge_h->get(i + 1) = spatial_gauge_h.get(i);
    get<0>(*gauge_h) += shift.get(i) * spatial_gauge_h.get(i);
  }

  // Derivatives of the spatial components
  for (size_t i = 0; i < Dim; ++i) {
    for (size_t k = 0; k < Dim; ++k) {
      d4_gauge_h->get(k + 1, i + 1) = d_spatial_gauge_h.get(k, i);
    }
    d4_gauge_h->get(0, i + 1) = 0.0;
  }
  // Time derivative of the normal component, multiplied by the lapse
  get<0, 0>(*d4_gauge_h) = 0.0;
  if (grid_to_inertial_quantities.has_value()) {
    const auto& mesh_velocity = std::get<3>(*grid_to_inertial_quantities);
    const auto d_mesh_velocity =
        partial_derivative(mesh_velocity, mesh, inverse_jacobian);
    for (size_t k = 0; k < Dim; ++k) {
      for (size_t i = 0; i < Dim; ++i) {
        d4_gauge_h->get(0, i + 1) -=
            mesh_velocity.get(k) * d_spatial_gauge_h.get(k, i) +
            spatial_gauge_h.get(k) * d_mesh_velocity.get(i, k);
      }
      get<0, 0>(*d4_gauge_h) -=
          get(lapse) * mesh_velocity.get(k) * d_normal_gauge_h.get(k);
    }
  }

  // Derivatives of the time component
  get<0, 0>(*d4_gauge_h) += get(frozen_normal_gauge_h) * get<0>(d4_lapse);
  for (size_t i = 0; i < Dim; ++i) {
    get<0, 0>(*d4_gauge_h) += spatial_gauge_h.get(i) * d4_shift.get(0, i) +
                              shift.get(i) * d4_gauge_h->get(0, i + 1);
  }
  for (size_t k = 0; k < Dim; ++k) {
    d4_gauge_h->get(k + 1, 0) =
        get(frozen_normal_gauge_h) * d4_lapse.get(k + 1) +
        get(lapse) * d_normal_gauge_h.get(k);
    for (size_t i = 0; i < Dim; ++i) {
      d4_gauge_h->get(k + 1, 0) +=
          spatial_gauge_h.get(i) * d4_shift.get(k + 1, i) +
          shift.get(i) * d4_gauge_h->get(k + 1, i + 1);
    }
  }
}

template <size_t Dim>
void spacetime_derivatives_of_lapse_and_shift(
    const gsl::not_null<tnsr::a<DataVector, Dim, Frame::Inertial>*> d4_lapse,
    const gsl::not_null<tnsr::aI<DataVector, Dim, Frame::Inertial>*> d4_shift,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& shift,
    const tnsr::II<DataVector, Dim, Frame::Inertial>& inverse_spatial_metric,
    const tnsr::abb<DataVector, Dim, Frame::Inertial>& d4_spacetime_metric,
    const Scalar<DataVector>& half_pi_two_normals,
    const tnsr::i<DataVector, Dim, Frame::Inertial>& half_phi_two_normals) {
  const size_t num_points = get(lapse).size();
  set_number_of_grid_points(d4_lapse, num_points);
  set_number_of_grid_points(d4_shift, num_points);

  get<0>(*d4_lapse) = get(lapse) * get(half_pi_two_normals);
  for (size_t i = 0; i < Dim; ++i) {
    get<0>(*d4_lapse) -= shift.get(i) * half_phi_two_normals.get(i);
    d4_lapse->get(i + 1) = -get(lapse) * half_phi_two_normals.get(i);
  }
  get<0>(*d4_lapse) *= get(lapse);

  // d_a shift_i = d_a g_{ti} - shift^k d_a g_{ik}, where shift_i has a lower
  // index but the derivative acts on the shift with an upper index.
  DataVector d4_lower_shift{num_points};
  for (size_t a = 0; a < Dim + 1; ++a) {
    for (size_t j = 0; j < Dim; ++j) {
      d4_shift->get(a, j) = 0.0;
    }
    for (size_t i = 0; i < Dim; ++i) {
      d4_lower_shift = d4_spacetime_metric.get(a, 0, i + 1);
      for (size_t k = 0; k < Dim; ++k) {
        d4_lower_shift -=
            shift.get(k) * d4_spacetime_metric.get(a, i + 1, k + 1);
      }
      for (size_t j = 0; j < Dim; ++j) {
        d4_shift->get(a, j) +=
            inverse_spatial_metric.get(j, i) * d4_lower_shift;
      }
    }
  }
}

#define DIM(data) BOOST_PP_TUPLE_ELEM(0, data)

#define INSTANTIATE(_, data)                                                   \
  template void freeze_gauge(                                                  \
      gsl::not_null<tnsr::i<DataVector, DIM(data), Frame::Grid>*>              \
          frozen_spatial_gauge_h,                                              \
      gsl::not_null<Scalar<DataVector>*> frozen_normal_gauge_h,                \
      const tnsr::a<DataVector, DIM(data), Frame::Inertial>& gauge_h,          \
      const Scalar<DataVector>& lapse,                                         \
      const tnsr::I<DataVector, DIM(data), Frame::Inertial>& shift,            \
      const std::optional<std::tuple<                                          \
          tnsr::I<DataVector, DIM(data), Frame::Inertial>,                     \
          ::InverseJacobian<DataVector, DIM(data), Frame::Grid,                \
                            Frame::Inertial>,                                  \
          ::Jacobian<DataVector, DIM(data), Frame::Grid, Frame::Inertial>,     \
          tnsr::I<DataVector, DIM(data), Frame::Inertial>>>&                   \
          grid_to_inertial_quantities);                                        \
  template void frozen_gauge_and_spacetime_derivative(                         \
      gsl::not_null<tnsr::a<DataVector, DIM(data), Frame::Inertial>*> gauge_h, \
      gsl::not_null<tnsr::ab<DataVector, DIM(data), Frame::Inertial>*>         \
          d4_gauge_h,                                                          \
      const tnsr::i<DataVector, DIM(data), Frame::Grid>&                       \
          frozen_spatial_gauge_h,                                              \
      const Scalar<DataVector>& frozen_normal_gauge_h,                         \
      const Scalar<DataVector>& lapse,                                         \
      const tnsr::I<DataVector, DIM(data), Frame::Inertial>& shift,            \
      const tnsr::a<DataVector, DIM(data), Frame::Inertial>& d4_lapse,         \
      const tnsr::aI<DataVector, DIM(data), Frame::Inertial>& d4_shift,        \
      const Mesh<DIM(data)>& mesh,                                             \
      const InverseJacobian<DataVector, DIM(data), Frame::ElementLogical,      \
                            Frame::Inertial>& inverse_jacobian,                \
      const std::optional<std::tuple<                                          \
          tnsr::I<DataVector, DIM(data), Frame::Inertial>,                     \
          ::InverseJacobian<DataVector, DIM(data), Frame::Grid,                \
                            Frame::Inertial>,                                  \
          ::Jacobian<DataVector, DIM(data), Frame::Grid, Frame::Inertial>,     \
          tnsr::I<DataVector, DIM(data), Frame::Inertial>>>&                   \
          grid_to_inertial_quantities);                                        \
  template void spacetime_derivatives_of_lapse_and_shift(                      \
      gsl::not_null<tnsr::a<DataVector, DIM(data), Frame::Inertial>*>          \
          d4_lapse,                                                            \
      gsl::not_null<tnsr::aI<DataVector, DIM(data), Frame::Inertial>*>         \
          d4_shift,                                                            \
      const Scalar<DataVector>& lapse,                                         \
      const tnsr::I<DataVector, DIM(data), Frame::Inertial>& shift,            \
      const tnsr::II<DataVector, DIM(data), Frame::Inertial>&                  \
          inverse_spatial_metric,                                              \
      const tnsr::abb<DataVector, DIM(data), Frame::Inertial>&                 \
          d4_spacetime_metric,                                                 \
      const Scalar<DataVector>& half_pi_two_normals,                           \
      const tnsr::i<DataVector, DIM(data), Frame::Inertial>&                   \
          half_phi_two_normals);

GENERATE_INSTANTIATIONS(INSTANTIATE, (1, 2, 3))

#undef INSTANTIATE
#undef DIM
}  // namespace gh::gauges
