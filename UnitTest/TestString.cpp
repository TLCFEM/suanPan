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

#include <Toolbox/utility.h>

using suanpan::is_equal;

TEST_CASE("String Comparison", "[Utility][Utility.String]") {
    const std::string A = "logic";
    const std::string B = "LoGicAnD";
    const std::string C = "LoGic";

    REQUIRE(!is_equal(A, B));
    REQUIRE(is_equal(A, B.substr(0, 5)));
    REQUIRE(is_equal(A, C));
}

TEST_CASE("String View Comparison", "[Utility][Utility.String]") {
    constexpr std::string_view SOURCE = "LoGicAndMore";

    REQUIRE(is_equal(SOURCE.substr(0, 5), "logic"));
    REQUIRE(!is_equal(SOURCE.substr(0, 6), "logic"));
    REQUIRE(!is_equal(SOURCE.substr(1, 5), "logic"));

    const std::string WITH_NULL{"Lo\0gic", 6};

    REQUIRE(is_equal(std::string_view{WITH_NULL}, std::string_view{"Lo\0gic", 6}));
    REQUIRE(!is_equal(std::string_view{WITH_NULL}, std::string_view{"Lo\0gid", 6}));
    REQUIRE(!is_equal(std::string_view{WITH_NULL}, std::string_view{"Lo\0gicX", 7}));
}
