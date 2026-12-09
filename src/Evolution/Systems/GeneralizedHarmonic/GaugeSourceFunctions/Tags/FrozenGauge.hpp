// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>

#include "DataStructures/DataBox/Tag.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "DataStructures/VariablesTag.hpp"
#include "Utilities/TMPL.hpp"

namespace gh::gauges::Tags {
/*!
 * \brief The spatial components of the initial gauge source function
 * \f$H_a\f$, transformed as a spatial one-form to the grid frame.
 *
 * These components are set once at the initial time and then held fixed on the
 * grid. See `gh::gauges::frozen_gauge_and_spacetime_derivative` for how the
 * inertial-frame gauge source function is reconstructed from them.
 */
template <size_t Dim>
struct FrozenSpatialGaugeH : db::SimpleTag {
  using type = tnsr::i<DataVector, Dim, Frame::Grid>;
};

/*!
 * \brief The initial gauge source function contracted with the unit normal to
 * the spatial slice, \f$n^a H_a\f$.
 *
 * This scalar is set once at the initial time and then held fixed on the
 * grid.
 */
struct FrozenNormalGaugeH : db::SimpleTag {
  using type = Scalar<DataVector>;
};

/// The tags of the initial gauge source function that is frozen on the grid
template <size_t Dim>
using frozen_gauge_tags =
    tmpl::list<FrozenSpatialGaugeH<Dim>, FrozenNormalGaugeH>;

/*!
 * \brief The initial gauge source function that is frozen on the grid.
 *
 * It is zero unless the gauge condition is
 * `gh::gauges::DampedHarmonicRollon`.
 */
template <size_t Dim>
using FrozenGauge = ::Tags::Variables<frozen_gauge_tags<Dim>>;
}  // namespace gh::gauges::Tags
