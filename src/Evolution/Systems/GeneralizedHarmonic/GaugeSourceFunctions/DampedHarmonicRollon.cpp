// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonicRollon.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <pup.h>
#include <pup_stl.h>
#include <tuple>
#include <utility>
#include <vector>

#include "DataStructures/Blaze/IntegerPow.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/DampedHarmonic.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/FrozenGauge.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "Options/ParseError.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Serialization/PupStlCpp17.hpp"

namespace gh::gauges {
namespace {
// The frozen initial gauge enters with the factor 1 - R(t) = exp(-x^4). Below
// this value it is at roundoff compared to the damped harmonic gauge.
constexpr double roundoff_of_initial_gauge = 1.0e-14;
}  // namespace

DampedHarmonicRollon::InitialGaugeWeight::InitialGaugeWeight(
    const std::array<double, 3>& center_in, const double inner_radius_in,
    const double outer_radius_in, const Options::Context& context)
    : center(center_in),
      inner_radius(inner_radius_in),
      outer_radius(outer_radius_in) {
  if (outer_radius <= inner_radius) {
    PARSE_ERROR(context, "The OuterRadius ("
                             << outer_radius
                             << ") must be larger than the InnerRadius ("
                             << inner_radius << ").");
  }
}

void DampedHarmonicRollon::InitialGaugeWeight::pup(PUP::er& p) {
  p | center;
  p | inner_radius;
  p | outer_radius;
}

DampedHarmonicRollon::DampedHarmonicRollon(
    const double width, const std::array<double, 3>& amps,
    const std::array<int, 3>& exps, const double rollon_start_time,
    const double rollon_time_window,
    std::optional<std::vector<InitialGaugeWeight>> initial_gauge_weights)
    : spatial_decay_width_(width),
      amplitudes_(amps),
      exponents_(exps),
      rollon_start_time_(rollon_start_time),
      rollon_time_window_(rollon_time_window),
      initial_gauge_weights_(std::move(initial_gauge_weights)
                                 .value_or(std::vector<InitialGaugeWeight>{})) {
}

DampedHarmonicRollon::DampedHarmonicRollon(CkMigrateMessage* const msg)
    : GaugeCondition(msg) {}

void DampedHarmonicRollon::pup(PUP::er& p) {
  GaugeCondition::pup(p);
  p | spatial_decay_width_;
  p | amplitudes_;
  p | exponents_;
  p | rollon_start_time_;
  p | rollon_time_window_;
  p | initial_gauge_weights_;
}

std::unique_ptr<GaugeCondition> DampedHarmonicRollon::get_clone() const {
  return std::make_unique<DampedHarmonicRollon>(*this);
}

bool DampedHarmonicRollon::initial_gauge_is_active(const double time) const {
  return 1.0 - DampedHarmonicGauge_detail::roll_on_function(
                   time, rollon_start_time_, rollon_time_window_) >
         roundoff_of_initial_gauge;
}

template <size_t SpatialDim>
Scalar<DataVector> DampedHarmonicRollon::initial_gauge_weight(
    const tnsr::I<DataVector, SpatialDim, Frame::Grid>& grid_coords) const {
  const size_t num_points = get<0>(grid_coords).size();
  if (initial_gauge_weights_.empty()) {
    return Scalar<DataVector>{num_points, 1.0};
  }
  Scalar<DataVector> weight{num_points, 0.0};
  DataVector radius{num_points};
  for (const auto& object : initial_gauge_weights_) {
    radius = 0.0;
    for (size_t i = 0; i < SpatialDim; ++i) {
      radius += square(grid_coords.get(i) - gsl::at(object.center, i));
    }
    radius = sqrt(radius);
    get(weight) +=
        exp(-initial_gauge_weight_falloff *
            integer_pow((radius - object.inner_radius) /
                            (object.outer_radius - object.inner_radius),
                        initial_gauge_weight_power));
  }
  return weight;
}

template <size_t SpatialDim>
void DampedHarmonicRollon::gauge_and_spacetime_derivative(
    const gsl::not_null<tnsr::a<DataVector, SpatialDim, Frame::Inertial>*>
        gauge_h,
    const gsl::not_null<tnsr::ab<DataVector, SpatialDim, Frame::Inertial>*>
        d4_gauge_h,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, SpatialDim, Frame::Inertial>& shift,
    const Scalar<DataVector>& sqrt_det_spatial_metric,
    const tnsr::II<DataVector, SpatialDim, Frame::Inertial>&
        inverse_spatial_metric,
    const tnsr::abb<DataVector, SpatialDim, Frame::Inertial>&
        d4_spacetime_metric,
    const Scalar<DataVector>& half_pi_two_normals,
    const tnsr::i<DataVector, SpatialDim, Frame::Inertial>&
        half_phi_two_normals,
    const tnsr::aa<DataVector, SpatialDim, Frame::Inertial>& spacetime_metric,
    const tnsr::iaa<DataVector, SpatialDim, Frame::Inertial>& phi,
    const Mesh<SpatialDim>& mesh, const double time,
    const tnsr::I<DataVector, SpatialDim, Frame::Inertial>& inertial_coords,
    const InverseJacobian<DataVector, SpatialDim, Frame::ElementLogical,
                          Frame::Inertial>& inverse_jacobian,
    const Variables<Tags::frozen_gauge_tags<SpatialDim>>& frozen_gauge,
    const std::optional<std::tuple<
        tnsr::I<DataVector, SpatialDim, Frame::Inertial>,
        ::InverseJacobian<DataVector, SpatialDim, Frame::Grid, Frame::Inertial>,
        ::Jacobian<DataVector, SpatialDim, Frame::Grid, Frame::Inertial>,
        tnsr::I<DataVector, SpatialDim, Frame::Inertial>>>&
        grid_to_inertial_quantities) const {
  if (not initial_gauge_is_active(time)) {
    damped_harmonic(gauge_h, d4_gauge_h, lapse, shift, sqrt_det_spatial_metric,
                    inverse_spatial_metric, d4_spacetime_metric,
                    half_pi_two_normals, half_phi_two_normals, spacetime_metric,
                    phi, inertial_coords, amplitudes_[0], amplitudes_[1],
                    amplitudes_[2], exponents_[0], exponents_[1], exponents_[2],
                    spatial_decay_width_);
    return;
  }
  const size_t num_points = get(lapse).size();
  if (frozen_gauge.number_of_grid_points() != num_points) {
    ERROR("The frozen initial gauge source function has "
          << frozen_gauge.number_of_grid_points()
          << " grid points but the element has " << num_points
          << " grid points at time " << time
          << ", where the frozen initial gauge is still active. The "
             "'DampedHarmonicRollon' gauge condition requires that the frozen "
             "initial gauge is set up by 'SetPiAndPhiFromConstraints' on the "
             "grid that the gauge source function is evaluated on.");
  }
  tnsr::a<DataVector, SpatialDim, Frame::Inertial> d4_lapse{num_points};
  tnsr::aI<DataVector, SpatialDim, Frame::Inertial> d4_shift{num_points};
  spacetime_derivatives_of_lapse_and_shift(
      make_not_null(&d4_lapse), make_not_null(&d4_shift), lapse, shift,
      inverse_spatial_metric, d4_spacetime_metric, half_pi_two_normals,
      half_phi_two_normals);
  tnsr::a<DataVector, SpatialDim, Frame::Inertial> initial_gauge_h{num_points};
  tnsr::ab<DataVector, SpatialDim, Frame::Inertial> d4_initial_gauge_h{
      num_points};
  frozen_gauge_and_spacetime_derivative(
      make_not_null(&initial_gauge_h), make_not_null(&d4_initial_gauge_h),
      get<Tags::FrozenSpatialGaugeH<SpatialDim>>(frozen_gauge),
      get<Tags::FrozenNormalGaugeH>(frozen_gauge), lapse, shift, d4_lapse,
      d4_shift, mesh, inverse_jacobian, grid_to_inertial_quantities);
  damped_harmonic_rollon(
      gauge_h, d4_gauge_h, initial_gauge_h, d4_initial_gauge_h, lapse, shift,
      sqrt_det_spatial_metric, inverse_spatial_metric, d4_spacetime_metric,
      half_pi_two_normals, half_phi_two_normals, spacetime_metric, phi, time,
      inertial_coords, amplitudes_[0], amplitudes_[1], amplitudes_[2],
      exponents_[0], exponents_[1], exponents_[2], rollon_start_time_,
      rollon_time_window_, spatial_decay_width_);
}

// NOLINTNEXTLINE
PUP::able::PUP_ID DampedHarmonicRollon::my_PUP_ID = 0;

#define DIM(data) BOOST_PP_TUPLE_ELEM(0, data)

#define INSTANTIATE(_, data)                                                   \
  template Scalar<DataVector> DampedHarmonicRollon::initial_gauge_weight(      \
      const tnsr::I<DataVector, DIM(data), Frame::Grid>& grid_coords) const;   \
  template void DampedHarmonicRollon::gauge_and_spacetime_derivative(          \
      gsl::not_null<tnsr::a<DataVector, DIM(data), Frame::Inertial>*> gauge_h, \
      gsl::not_null<tnsr::ab<DataVector, DIM(data), Frame::Inertial>*>         \
          d4_gauge_h,                                                          \
      const Scalar<DataVector>& lapse,                                         \
      const tnsr::I<DataVector, DIM(data), Frame::Inertial>& shift,            \
      const Scalar<DataVector>& sqrt_det_spatial_metric,                       \
      const tnsr::II<DataVector, DIM(data), Frame::Inertial>&                  \
          inverse_spatial_metric,                                              \
      const tnsr::abb<DataVector, DIM(data), Frame::Inertial>&                 \
          d4_spacetime_metric,                                                 \
      const Scalar<DataVector>& half_pi_two_normals,                           \
      const tnsr::i<DataVector, DIM(data), Frame::Inertial>&                   \
          half_phi_two_normals,                                                \
      const tnsr::aa<DataVector, DIM(data), Frame::Inertial>&                  \
          spacetime_metric,                                                    \
      const tnsr::iaa<DataVector, DIM(data), Frame::Inertial>& phi,            \
      const Mesh<DIM(data)>& mesh, double time,                                \
      const tnsr::I<DataVector, DIM(data), Frame::Inertial>& inertial_coords,  \
      const InverseJacobian<DataVector, DIM(data), Frame::ElementLogical,      \
                            Frame::Inertial>& inverse_jacobian,                \
      const Variables<Tags::frozen_gauge_tags<DIM(data)>>& frozen_gauge,       \
      const std::optional<std::tuple<                                          \
          tnsr::I<DataVector, DIM(data), Frame::Inertial>,                     \
          ::InverseJacobian<DataVector, DIM(data), Frame::Grid,                \
                            Frame::Inertial>,                                  \
          ::Jacobian<DataVector, DIM(data), Frame::Grid, Frame::Inertial>,     \
          tnsr::I<DataVector, DIM(data), Frame::Inertial>>>&                   \
          grid_to_inertial_quantities) const;

GENERATE_INSTANTIATIONS(INSTANTIATE, (1, 2, 3))

#undef INSTANTIATE
#undef DIM
}  // namespace gh::gauges
