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

#include <Toolbox/TokenRegistry.h>
#include <Toolbox/container.h>

TEST_CASE("Ordered Set To Vector", "[Utility][Utility.Container]") {
    const suanpan::set<int> s{3, 1, 2};
    const auto v = to_uvec(s);
    REQUIRE(3 == v.n_elem);
    REQUIRE(1 == v(0));
    REQUIRE(2 == v(1));
    REQUIRE(3 == v(2));
}

TEST_CASE("Unordered Set To Vector", "[Utility][Utility.Container]") {
    const suanpan::unordered_set<int> s{5, 3, 8};
    const auto v = to_uvec(s);
    REQUIRE(3 == v.n_elem);
    // order of unordered set is unspecified; only membership matters
    uvec vals = sort(v);
    REQUIRE(3 == vals(0));
    REQUIRE(5 == vals(1));
    REQUIRE(8 == vals(2));
}

TEST_CASE("Token Registry Lookup", "[Utility][Utility.Container]") {
    const TokenRegistry<int> registry{{"One", 1}, {"Two", 2}};
    REQUIRE(1 == registry.fetch("One"));
    REQUIRE(1 == registry.fetch("one"));
    REQUIRE(1 == registry.fetch("ONE"));
    REQUIRE(2 == registry.fetch("tWo"));
    REQUIRE(0 == registry.fetch("Three"));
    REQUIRE(2 == registry.size());
}

TEST_CASE("Container Aliases", "[Utility][Utility.Container]") {
    suanpan::vector<int> v{1, 2, 3};
    REQUIRE(3 == v.size());
    v.emplace_back(4);
    REQUIRE(4 == v.size());
    REQUIRE(4 == v.at(3));

    suanpan::unordered_map<int, int> um;
    um[10] = 100;
    REQUIRE(100 == um[10]);

    suanpan::set<int> s{1, 2};
    s.insert(3);
    REQUIRE(3 == s.size());
    REQUIRE(1 == s.count(2));

    suanpan::unordered_set<int> us{1, 2, 3};
    REQUIRE(3 == us.size());
}
