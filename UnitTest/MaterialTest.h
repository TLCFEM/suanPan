/*******************************************************************************
 * Copyright (C) 2017-2026 Theodore Chang
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/
/**
 * @file MaterialTest.h
 * @brief Shared helpers for constitutive model tests.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#ifndef MATERIALTEST_H
#define MATERIALTEST_H

#include "CatchHeader.h"

#include <algorithm>
#include <cmath>
#include <suanPan.h>

namespace suanpan::test {
    // Compares the algorithmic tangent with a numerical one obtained by
    // perturbing each strain component of a freshly loaded material.
    template<typename F> void require_consistent_tangent(F&& make_loaded, const vec& increment, const double relative_tolerance = 1E-4) {
        auto material = make_loaded();
        const vec target = material->get_current_strain() + increment;

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(target));

        const mat tangent = material->get_trial_stiffness();
        const vec stress = material->get_trial_stress();

        mat numerical(tangent.n_rows, tangent.n_cols, fill::none);

        for(uword I = 0; I < tangent.n_cols; ++I) {
            const auto delta = 1E-8 * std::max(1., std::fabs(target(I)));
            auto perturbed = target;
            perturbed(I) += delta;

            auto other = make_loaded();
            REQUIRE(SUANPAN_SUCCESS == other->update_trial_status(perturbed));

            numerical.col(I) = (other->get_trial_stress() - stress) / delta;
        }

        REQUIRE(norm(tangent - numerical) <= relative_tolerance * norm(numerical));
    }

    template<typename M> void require_zero_increment(const M& material) {
        const auto stress = material->get_current_stress();
        const auto stiffness = material->get_current_stiffness();

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(material->get_current_strain()));
        REQUIRE(norm(material->get_trial_stress() - stress) < 1E-12);
        REQUIRE(norm(material->get_trial_stiffness() - stiffness) < 1E-12);
    }
} // namespace suanpan::test

#endif

//! @}
