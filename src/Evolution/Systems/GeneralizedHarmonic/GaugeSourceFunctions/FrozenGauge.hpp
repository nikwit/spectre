// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <optional>
#include <tuple>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "Utilities/Gsl.hpp"

/// \cond
template <size_t Dim>
class Mesh;
/// \endcond

namespace gh::gauges {
/*!
 * \brief Transform a gauge source function \f$H_a\f$ into the quantities that
 * are held fixed on the grid by a frozen gauge.
 *
 * \details Following SpEC, a gauge source function is frozen by holding fixed
 * on the grid (i) the grid-frame components of its spatial part,
 *
 * \f{align*}
 * G_j = \frac{\partial x^{\bar\imath}}{\partial x^j} H_{\bar\imath},
 * \f}
 *
 * where \f$x^{\bar\imath}\f$ are the inertial coordinates and \f$x^j\f$ are
 * the grid coordinates, and (ii) its contraction with the unit normal to the
 * spatial slice,
 *
 * \f{align*}
 * \hat{H} = n^a H_a = \frac{1}{\alpha}\left(H_t - \beta^i H_i\right).
 * \f}
 *
 * The `grid_to_inertial_quantities` are the inertial coordinates, the inverse
 * Jacobian and the Jacobian of the grid-to-inertial map, and the mesh
 * velocity. They are `std::nullopt` if the mesh is not moving, in which case
 * the grid and inertial frames coincide.
 */
template <size_t Dim>
void freeze_gauge(
    gsl::not_null<tnsr::i<DataVector, Dim, Frame::Grid>*>
        frozen_spatial_gauge_h,
    gsl::not_null<Scalar<DataVector>*> frozen_normal_gauge_h,
    const tnsr::a<DataVector, Dim, Frame::Inertial>& gauge_h,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& shift,
    const std::optional<std::tuple<
        tnsr::I<DataVector, Dim, Frame::Inertial>,
        ::InverseJacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        ::Jacobian<DataVector, Dim, Frame::Grid, Frame::Inertial>,
        tnsr::I<DataVector, Dim, Frame::Inertial>>>&
        grid_to_inertial_quantities);

/*!
 * \brief Compute the inertial-frame gauge source function \f$H_a\f$ and its
 * spacetime derivative \f$\partial_a H_b\f$ from a gauge that is frozen on the
 * grid.
 *
 * \details This is the inverse of `gh::gauges::freeze_gauge`. The spatial
 * components are
 *
 * \f{align*}
 * H_{\bar\imath} = \frac{\partial x^j}{\partial x^{\bar\imath}} G_j,
 * \f}
 *
 * and the time component follows from the current lapse and shift:
 *
 * \f{align*}
 * H_t = \alpha \hat{H} + \beta^i H_i.
 * \f}
 *
 * This means the gauge source function seen by an inertial observer changes
 * as the grid moves and as the lapse and shift evolve, even though \f$G_j\f$
 * and \f$\hat{H}\f$ are constant at every grid point.
 *
 * Spatial derivatives are taken numerically. Time derivatives at fixed
 * inertial coordinates follow from the fact that \f$G_j\f$ and \f$\hat{H}\f$
 * are Lie-dragged along the mesh velocity \f$v^i\f$:
 *
 * \f{align*}
 * \partial_t H_i &= -v^k \partial_k H_i - H_k \partial_i v^k, \\
 * \partial_t \hat{H} &= -v^k \partial_k \hat{H},
 * \f}
 *
 * where all components and derivatives are in the inertial frame. The
 * gradient of the mesh velocity is also taken numerically, so no second
 * derivatives of the coordinate maps are needed. The derivative of the time
 * component is
 *
 * \f{align*}
 * \partial_a H_t = \hat{H} \partial_a \alpha + \alpha \partial_a \hat{H}
 *   + H_i \partial_a \beta^i + \beta^i \partial_a H_i.
 * \f}
 *
 * The first index of `d4_gauge_h` is the derivative index. The
 * `grid_to_inertial_quantities` are `std::nullopt` if the mesh is not moving.
 */
template <size_t Dim>
void frozen_gauge_and_spacetime_derivative(
    gsl::not_null<tnsr::a<DataVector, Dim, Frame::Inertial>*> gauge_h,
    gsl::not_null<tnsr::ab<DataVector, Dim, Frame::Inertial>*> d4_gauge_h,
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
        grid_to_inertial_quantities);

/*!
 * \brief Compute the spacetime derivatives of the lapse and shift from the
 * spacetime derivative of the spacetime metric.
 *
 * \details The lapse derivatives are computed from the contractions of
 * \f$\Pi_{ab}\f$ and \f$\Phi_{iab}\f$ with two unit normal vectors that the
 * generalized harmonic time derivative already computes:
 *
 * \f{align*}
 * \partial_t \alpha &= \alpha \left(\frac{\alpha}{2} n^a n^b \Pi_{ab}
 *   - \frac{1}{2} \beta^i n^a n^b \Phi_{iab}\right), \\
 * \partial_i \alpha &= -\frac{\alpha}{2} n^a n^b \Phi_{iab}.
 * \f}
 *
 * The shift derivatives follow from \f$g_{ti} = \gamma_{ij} \beta^j\f$:
 *
 * \f{align*}
 * \partial_a \beta^j = \gamma^{ji} \left(\partial_a g_{ti}
 *   - \beta^k \partial_a g_{ik}\right).
 * \f}
 */
template <size_t Dim>
void spacetime_derivatives_of_lapse_and_shift(
    gsl::not_null<tnsr::a<DataVector, Dim, Frame::Inertial>*> d4_lapse,
    gsl::not_null<tnsr::aI<DataVector, Dim, Frame::Inertial>*> d4_shift,
    const Scalar<DataVector>& lapse,
    const tnsr::I<DataVector, Dim, Frame::Inertial>& shift,
    const tnsr::II<DataVector, Dim, Frame::Inertial>& inverse_spatial_metric,
    const tnsr::abb<DataVector, Dim, Frame::Inertial>& d4_spacetime_metric,
    const Scalar<DataVector>& half_pi_two_normals,
    const tnsr::i<DataVector, Dim, Frame::Inertial>& half_phi_two_normals);
}  // namespace gh::gauges
