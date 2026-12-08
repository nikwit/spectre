// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <memory>
#include <optional>
#include <string>

#include "Evolution/Systems/GeneralizedHarmonic/BoundaryConditions/Bjorhus.hpp"

namespace gh::BoundaryConditions {
/*!
 * \brief Constraint-preserving outer boundary with a zero-source null gauge.
 *
 * In inertial coordinates the gauge condition is
 * \f$\Gamma^a{}_{bc}\ell^b\ell^c=0\f$, where
 * \f$\ell^a=(n^a+s^a)/\sqrt{2}\f$ is the future outgoing null vector,
 * \f$n^a\f$ is the future unit normal to the slice and \f$s^a\f$ the
 * outward spatial unit normal to the face. The condition fixes the gauge
 * components of the incoming GH characteristic at a timelike outer boundary.
 *
 * Let \f$A_a=\Gamma_{abc}\ell^b\ell^c\f$ and
 * \f$k^a=(n^a-s^a)/\sqrt{2}\f$. At fixed metric, choosing the ghost trace
 * \f{align*}{
 *   \Delta\Pi_{ab} &= -(k_a A_b + k_b A_a)/\sqrt{2},\\
 *   \Delta\Phi_{iab} &= -s_i \Delta\Pi_{ab}
 * \f}
 * changes the connection contraction by \f$-A_a\f$. Only the gauge
 * projection of \f$u^-_{ab}\f$ changes. The upwind flux penalizes this jump
 * with the incoming characteristic speed relative to the moving face.
 * The time-derivative correction supplies the constraint and physical
 * conditions selected by the same options as ConstraintPreservingBjorhus.
 *
 * \par Example input in three spatial dimensions
 * \code{.yaml}
 * NullGauge:
 *   Type: ConstraintPreservingPhysical
 *   IncomingWaveProfile: None
 * \endcode
 */
template <size_t Dim>
class NullGauge final : public detail::BjorhusBase<Dim> {
 public:
  using detail::BjorhusBase<Dim>::BjorhusBase;

  static std::string name() { return "NullGauge"; }
  static constexpr Options::String help{
      "Impose the outgoing null connection contraction Gamma^a_bc l^b l^c = 0 "
      "through the incoming gauge characteristic at the outer boundary."};
  static constexpr evolution::BoundaryConditions::Type bc_type =
      evolution::BoundaryConditions::Type::GhostAndTimeDerivative;

  WRAPPED_PUPable_decl_base_template(
      domain::BoundaryConditions::BoundaryCondition, NullGauge);
  std::unique_ptr<domain::BoundaryConditions::BoundaryCondition> get_clone()
      const override;

  std::optional<std::string> dg_ghost(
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
      const tnsr::aa<DataVector, Dim>& pi,
      const tnsr::iaa<DataVector, Dim>& phi,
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
      const tnsr::ijaa<DataVector, Dim>& /*d_phi*/, double /*time*/) const;

 private:
  bool use_sommerfeld_gauge() const override { return false; }
};
}  // namespace gh::BoundaryConditions
