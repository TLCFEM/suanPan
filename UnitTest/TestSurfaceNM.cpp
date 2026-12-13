/*******************************************************************************
 * Copyright (C) 2017-2027 Theodore Chang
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

#include "CatchHeader.h"

#include <Section/SectionNM/SurfaceNM2D.h>

TEST_CASE("Surface Nodal Mass", "[Section][Section.Surface]") {
    const SurfaceNM2D A(1.);

    const auto F = A.compute_sf(vec{.5, .9}, ones(2));

    REQUIRE(Approx(.8406756) == F);

    const auto DF = A.compute_dsf(vec{.5, .9}, ones(2));

    REQUIRE(Approx(4.122700) == DF(0));
    REQUIRE(Approx(3.451500) == DF(1));

    const auto DDF = A.compute_ddsf(vec{.5, .9}, ones(2));

    REQUIRE(Approx(8.245400) == DDF(0, 0));
    REQUIRE(Approx(3.835000) == DDF(1, 1));
    REQUIRE(Approx(6.606000) == DDF(0, 1));
    REQUIRE(Approx(6.606000) == DDF(1, 0));
}
