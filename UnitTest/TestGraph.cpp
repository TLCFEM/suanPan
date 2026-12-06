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
 * @file TestGraph.cpp
 * @brief Tests for the compressed sparse row graph container.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "CatchHeader.h"

#include <Toolbox/graph.hpp>

TEST_CASE("Graph Construction From Adjacency", "[Utility][Utility.Graph]") {
    const std::vector<std::vector<unsigned>> adjacency{{2, 1, 1}, {2, 0}, {0, 1, 2}};
    const auto graph = suanpan::graph<unsigned>::from_adjacency(adjacency);

    REQUIRE(3 == graph.size());
    REQUIRE_FALSE(graph.empty());

    REQUIRE(2 == graph.degree(0));
    REQUIRE(2 == graph.degree(1));
    REQUIRE(3 == graph.degree(2));

    REQUIRE(2 == graph[0].size());
    REQUIRE(1 == graph[0][0]);
    REQUIRE(2 == graph[0][1]);

    REQUIRE(3 == graph[2].size());
    REQUIRE(0 == graph[2][0]);
    REQUIRE(1 == graph[2][1]);
    REQUIRE(2 == graph[2][2]);

    const auto degree_list = graph.degrees();
    REQUIRE(3 == degree_list.size());
    REQUIRE(2 == degree_list[0]);
    REQUIRE(2 == degree_list[1]);
    REQUIRE(3 == degree_list[2]);
}

TEST_CASE("Graph Empty And Isolated Nodes", "[Utility][Utility.Graph]") {
    const suanpan::graph<unsigned> empty;
    REQUIRE(empty.empty());
    REQUIRE(0 == empty.size());

    const auto built_empty = suanpan::graph<unsigned>::from_adjacency({});
    REQUIRE(built_empty.empty());
    REQUIRE(0 == built_empty.size());

    const suanpan::graph<unsigned> isolated(5);
    REQUIRE(5 == isolated.size());
    for(auto I = unsigned{0}; I < 5; ++I) {
        REQUIRE(0 == isolated.degree(I));
        REQUIRE(isolated[I].empty());
    }
}

//! @}
