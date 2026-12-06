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

namespace {
    std::vector<unsigned> sorted_row(const std::span<const unsigned> row) {
        std::vector<unsigned> result(row.begin(), row.end());
        std::sort(result.begin(), result.end());
        return result;
    }
} // namespace

TEST_CASE("Graph Construction From Connectivity", "[Utility][Utility.Graph]") {
    const std::vector<unsigned> off{0, 3, 5, 7, 9}, idx{0, 1, 2, 2, 3, 3, 3, 2, 3};
    const auto cliques = suanpan::make_cliques(off, idx);

    REQUIRE(4 == cliques.size());

    const auto graph = suanpan::graph<unsigned>::from_connectivity(cliques, 4u);

    REQUIRE(4 == graph.size());
    REQUIRE(3 == graph.degree(0));
    REQUIRE(3 == graph.degree(1));
    REQUIRE(4 == graph.degree(2));
    REQUIRE(2 == graph.degree(3));

    REQUIRE(std::vector<unsigned>{0, 1, 2} == sorted_row(graph[0]));
    REQUIRE(std::vector<unsigned>{0, 1, 2} == sorted_row(graph[1]));
    REQUIRE(std::vector<unsigned>{0, 1, 2, 3} == sorted_row(graph[2]));
    REQUIRE(std::vector<unsigned>{2, 3} == sorted_row(graph[3]));

    const std::vector<std::span<const unsigned>> empty;
    const auto isolated = suanpan::graph<unsigned>::from_connectivity(empty, 3u);
    REQUIRE(3 == isolated.size());
    for(auto I = unsigned{0}; I < 3; ++I) REQUIRE(0 == isolated.degree(I));
}

TEST_CASE("Graph Empty And Isolated Nodes", "[Utility][Utility.Graph]") {
    const suanpan::graph<unsigned> empty;
    REQUIRE(empty.empty());
    REQUIRE(0 == empty.size());

    const auto built_empty = suanpan::graph<unsigned>::from_connectivity({}, 0u);
    REQUIRE(built_empty.empty());
    REQUIRE(0 == built_empty.size());

    const std::vector<unsigned> zero_off{0, 0, 0}, empty_idx;
    const auto empty_cliques = suanpan::make_cliques(zero_off, empty_idx);
    REQUIRE(2 == empty_cliques.size());
    for(const auto clique : empty_cliques) REQUIRE(clique.empty());

    const suanpan::graph<unsigned> isolated(5);
    REQUIRE(5 == isolated.size());
    for(auto I = unsigned{0}; I < 5; ++I) {
        REQUIRE(0 == isolated.degree(I));
        REQUIRE(isolated[I].empty());
    }
}

//! @}
