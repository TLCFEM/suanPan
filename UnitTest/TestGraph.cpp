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
#include <random>

namespace {
    std::vector<unsigned> sorted_row(const std::span<const unsigned> row) {
        std::vector<unsigned> result(row.begin(), row.end());
        std::sort(result.begin(), result.end());
        return result;
    }
} // namespace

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

TEST_CASE("Graph Construction From Connectivity", "[Utility][Utility.Graph]") {
    const std::vector<std::vector<unsigned>> cliques{{0, 1, 2}, {2, 3}, {3, 3}};

    std::vector<std::span<const unsigned>> spans;
    for(const auto& clique : cliques) spans.emplace_back(clique);

    const auto graph = suanpan::graph<unsigned>::from_connectivity(spans, 4u);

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

TEST_CASE("Graph From Connectivity Matches Adjacency", "[Utility][Utility.Graph]") {
    constexpr unsigned N = 30;

    std::mt19937 engine{20261206}; // NOLINT(cert-msc51-cpp): reproducible test input
    std::uniform_int_distribution<unsigned> node(0, N - 1), size(0, 6);

    for(auto trial = 0; trial < 10; ++trial) {
        std::vector<std::vector<unsigned>> cliques(20);
        std::vector<std::vector<unsigned>> adjacency(N);
        for(auto& clique : cliques) {
            clique.resize(size(engine));
            for(auto& I : clique) I = node(engine);
            for(const auto I : clique) suanpan::append_to(adjacency[I], clique);
        }

        std::vector<std::span<const unsigned>> spans;
        for(const auto& clique : cliques) spans.emplace_back(clique);

        const auto expected = suanpan::graph<unsigned>::from_adjacency(std::move(adjacency));
        const auto actual = suanpan::graph<unsigned>::from_connectivity(spans, N);

        REQUIRE(expected.off == actual.off);
        for(auto I = unsigned{0}; I < N; ++I) REQUIRE(sorted_row(expected[I]) == sorted_row(actual[I]));
    }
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
