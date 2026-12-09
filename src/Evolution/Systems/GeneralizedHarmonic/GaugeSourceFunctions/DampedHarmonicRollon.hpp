// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <tuple>
#include <vector>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "DataStructures/Variables.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Gauges.hpp"
#include "Evolution/Systems/GeneralizedHarmonic/GaugeSourceFunctions/Tags/FrozenGauge.hpp"
#include "Options/Auto.hpp"
#include "Options/String.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Serialization/CharmPupable.hpp"
#include "Utilities/TMPL.hpp"

/// \cond
template <size_t Dim>
class Mesh;
namespace PUP {
class er;
}  // namespace PUP
/// \endcond

namespace gh::gauges {
/*!
 * \brief Freeze the gauge of the initial data on the grid and then slowly roll
 * on the damped harmonic gauge.
 *
 * \details This gauge condition follows the procedure that SpEC uses to start
 * binary black hole evolutions. The gauge source function is
 *
 * \f{align*}
 * H_a(t) = \left[1 - R(t)\right] H_a^\mathrm{init}
 *   + H_a^\mathrm{DH}\left[R(t)\right],
 * \f}
 *
 * where \f$R(t) = 1 - \exp\left[-((t - t_0) / \sigma_t)^4\right]\f$ rolls
 * from zero at the `RollOnStartTime` \f$t_0\f$ to one over the
 * `RollOnTimeWindow` \f$\sigma_t\f$, and \f$H_a^\mathrm{DH}\f$ is the damped
 * harmonic gauge source function with its amplitudes multiplied by
 * \f$R(t)\f$ (see `gh::gauges::damped_harmonic_rollon`). Once
 * \f$1 - R(t)\f$ has dropped below roundoff the gauge is identical to
 * `gh::gauges::DampedHarmonic` and the frozen initial gauge is no longer
 * evaluated.
 *
 * The initial gauge source function \f$H_a^\mathrm{init}\f$ is frozen on the
 * grid as described in `gh::gauges::frozen_gauge_and_spacetime_derivative`.
 * It is set up by `gh::gauges::SetPiAndPhiFromConstraints` as follows:
 *
 * 1. The time derivatives of the lapse and shift are chosen such that the
 *    lapse and the shift are constant in time in the grid frame, i.e. in the
 *    frame that is comoving with the black holes. Here "the shift" is the
 *    shift of the comoving coordinates, so that this reproduces the
 *    quasi-equilibrium condition of the initial data. This determines
 *    \f$\Pi_{ab}\f$.
 * 2. The gauge source function is set by the gauge constraint,
 *    \f$H_a = -\Gamma_a\f$.
 * 3. If `InitialGaugeWeights` are specified, the gauge source function is
 *    multiplied by the sum of the weights
 *
 *    \f{align*}
 *    W(r) = \exp\left[-34.5 \left(
 *      \frac{r - r_\mathrm{inner}}{r_\mathrm{outer} - r_\mathrm{inner}}
 *      \right)^4\right]
 *    \f}
 *
 *    of all objects, where \f$r\f$ is the grid-frame coordinate distance from
 *    the `Center` of the object. Then \f$\Pi_{ab}\f$ is recomputed from the
 *    weighted gauge source function so that the gauge constraint remains
 *    satisfied. This restricts the frozen gauge to the vicinity of the
 *    objects and leaves harmonic gauge far away.
 *
 * \note SpEC holds the lapse and shift fixed in the distorted frame rather
 * than in the grid frame. The two agree as long as the shape and size maps
 * have no initial time dependence.
 */
class DampedHarmonicRollon final : public GaugeCondition {
 public:
  /// The exponent of the initial gauge weight function.
  static constexpr int initial_gauge_weight_power = 4;
  /// The falloff of the initial gauge weight function. With this value the
  /// weight is at roundoff at the outer radius.
  static constexpr double initial_gauge_weight_falloff = 34.5;

  /// A radial weight function around an object that restricts the frozen
  /// initial gauge to the vicinity of the object.
  struct InitialGaugeWeight {
    struct Center {
      using type = std::array<double, 3>;
      static constexpr Options::String help{
          "Grid-frame coordinates of the center of the object."};
    };
    struct InnerRadius {
      using type = double;
      static constexpr Options::String help{
          "Radius where the weight is one. Typically the excision radius."};
      static double lower_bound() { return 0.0; }
    };
    struct OuterRadius {
      using type = double;
      static constexpr Options::String help{
          "Radius where the weight has dropped to roundoff. Typically the "
          "radius of the outermost spherical shell around the object."};
    };
    using options = tmpl::list<Center, InnerRadius, OuterRadius>;
    static constexpr Options::String help{
        "The weight exp(-34.5 * ((r - InnerRadius) / (OuterRadius - "
        "InnerRadius))^4) centered on an object."};

    InitialGaugeWeight() = default;
    InitialGaugeWeight(const std::array<double, 3>& center_in,
                       double inner_radius_in, double outer_radius_in,
                       const Options::Context& context = {});

    // NOLINTNEXTLINE(google-runtime-references)
    void pup(PUP::er& p);

    std::array<double, 3> center{
        {std::numeric_limits<double>::signaling_NaN(),
         std::numeric_limits<double>::signaling_NaN(),
         std::numeric_limits<double>::signaling_NaN()}};
    double inner_radius{std::numeric_limits<double>::signaling_NaN()};
    double outer_radius{std::numeric_limits<double>::signaling_NaN()};
  };

  /// The width of the Gaussian for the spatial decay of the damped harmonic
  /// gauge.
  struct SpatialDecayWidth {
    using type = double;
    static constexpr Options::String help{
        "Spatial width (sigma_r) of weight function (W(x^i)) used in the "
        "damped harmonic gauge."};
  };
  /// The amplitudes for the L1, L2, and S terms, respectively, for the damped
  /// harmonic gauge.
  struct Amplitudes {
    using type = std::array<double, 3>;
    static constexpr Options::String help{
        "Amplitudes [A_{L1}, A_{L2}, A_{S}] for the damped harmonic gauge."};
  };
  /// The exponents for the L1, L2, and S terms, respectively, for the damped
  /// harmonic gauge.
  struct Exponents {
    using type = std::array<int, 3>;
    static constexpr Options::String help{
        "Exponents [e_{L1}, e_{L2}, e_{S}] for the damped harmonic gauge."};
  };
  /// The time when the damped harmonic gauge starts to roll on. Before this
  /// time the gauge is the frozen initial gauge.
  struct RollOnStartTime {
    using type = double;
    static constexpr Options::String help{
        "Time when the damped harmonic gauge starts to roll on."};
  };
  /// The timescale over which the damped harmonic gauge rolls on.
  struct RollOnTimeWindow {
    using type = double;
    static constexpr Options::String help{
        "Timescale (sigma_t) over which the damped harmonic gauge rolls on "
        "and the frozen initial gauge rolls off."};
    static double lower_bound() { return 0.0; }
  };
  /// Weights that restrict the frozen initial gauge to the vicinity of the
  /// objects.
  struct InitialGaugeWeights {
    using type = Options::Auto<std::vector<InitialGaugeWeight>,
                               Options::AutoLabel::None>;
    static constexpr Options::String help{
        "Multiply the initial gauge source function by the sum of these "
        "weight functions, one per object. Specify 'None' to freeze the "
        "gauge source function of the initial data everywhere."};
  };

  static constexpr Options::String help{
      "Freeze the gauge of the initial data on the grid, then roll on damped "
      "harmonic gauge."};

  using options =
      tmpl::list<SpatialDecayWidth, Amplitudes, Exponents, RollOnStartTime,
                 RollOnTimeWindow, InitialGaugeWeights>;

  DampedHarmonicRollon(
      double width, const std::array<double, 3>& amps,
      const std::array<int, 3>& exps, double rollon_start_time,
      double rollon_time_window,
      std::optional<std::vector<InitialGaugeWeight>> initial_gauge_weights);

  DampedHarmonicRollon() = default;
  DampedHarmonicRollon(const DampedHarmonicRollon&) = default;
  DampedHarmonicRollon& operator=(const DampedHarmonicRollon&) = default;
  DampedHarmonicRollon(DampedHarmonicRollon&&) = default;
  DampedHarmonicRollon& operator=(DampedHarmonicRollon&&) = default;
  ~DampedHarmonicRollon() override = default;

  /// \cond
  explicit DampedHarmonicRollon(CkMigrateMessage* msg);
  using PUP::able::register_constructor;
  WRAPPED_PUPable_decl_template(DampedHarmonicRollon);  // NOLINT
  /// \endcond

  std::unique_ptr<GaugeCondition> get_clone() const override;

  /// Whether the frozen initial gauge still contributes at this time. Once it
  /// doesn't, the gauge is the damped harmonic gauge.
  bool initial_gauge_is_active(double time) const;

  /// The weight that multiplies the initial gauge source function before it is
  /// frozen. It is one if no `InitialGaugeWeights` are specified.
  template <size_t SpatialDim>
  Scalar<DataVector> initial_gauge_weight(
      const tnsr::I<DataVector, SpatialDim, Frame::Grid>& grid_coords) const;

  template <size_t SpatialDim>
  void gauge_and_spacetime_derivative(
      gsl::not_null<tnsr::a<DataVector, SpatialDim, Frame::Inertial>*> gauge_h,
      gsl::not_null<tnsr::ab<DataVector, SpatialDim, Frame::Inertial>*>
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
      const Mesh<SpatialDim>& mesh, double time,
      const tnsr::I<DataVector, SpatialDim, Frame::Inertial>& inertial_coords,
      const InverseJacobian<DataVector, SpatialDim, Frame::ElementLogical,
                            Frame::Inertial>& inverse_jacobian,
      const Variables<Tags::frozen_gauge_tags<SpatialDim>>& frozen_gauge,
      const std::optional<std::tuple<
          tnsr::I<DataVector, SpatialDim, Frame::Inertial>,
          ::InverseJacobian<DataVector, SpatialDim, Frame::Grid,
                            Frame::Inertial>,
          ::Jacobian<DataVector, SpatialDim, Frame::Grid, Frame::Inertial>,
          tnsr::I<DataVector, SpatialDim, Frame::Inertial>>>&
          grid_to_inertial_quantities) const;

  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p) override;

 private:
  double spatial_decay_width_{std::numeric_limits<double>::signaling_NaN()};
  std::array<double, 3> amplitudes_{
      {std::numeric_limits<double>::signaling_NaN(),
       std::numeric_limits<double>::signaling_NaN(),
       std::numeric_limits<double>::signaling_NaN()}};
  std::array<int, 3> exponents_{{std::numeric_limits<int>::max(),
                                 std::numeric_limits<int>::max(),
                                 std::numeric_limits<int>::max()}};
  double rollon_start_time_{std::numeric_limits<double>::signaling_NaN()};
  double rollon_time_window_{std::numeric_limits<double>::signaling_NaN()};
  std::vector<InitialGaugeWeight> initial_gauge_weights_{};
};
}  // namespace gh::gauges
