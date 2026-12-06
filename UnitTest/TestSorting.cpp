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

#include "CatchHeader.h"

#include <Toolbox/graph.hpp>
#include <random>

namespace {
    suanpan::graph<unsigned> make_graph(const unsigned N, const std::vector<std::pair<unsigned, unsigned>>& edges, const bool self_loop = true) {
        std::vector<std::vector<unsigned>> adjacency(N);

        if(self_loop)
            for(auto I = unsigned{0}; I < N; ++I) adjacency[I].push_back(I);

        for(const auto& [A, B] : edges) {
            adjacency[A].push_back(B);
            adjacency[B].push_back(A);
        }

        return suanpan::graph<unsigned>::from_adjacency(std::move(adjacency));
    }

    suanpan::graph<unsigned> make_random_graph(const unsigned N, const double density, std::mt19937& engine) {
        std::uniform_real_distribution<double> distribution(0., 1.);

        std::vector<std::vector<unsigned>> adjacency(N);

        for(auto I = unsigned{0}; I < N; ++I) {
            adjacency[I].push_back(I);
            for(auto J = I + 1; J < N; ++J)
                if(distribution(engine) < density) {
                    adjacency[I].push_back(J);
                    adjacency[J].push_back(I);
                }
        }

        return suanpan::graph<unsigned>::from_adjacency(std::move(adjacency));
    }

    unsigned bandwidth(const suanpan::graph<unsigned>& graph, const uvec& order) {
        const uvec inverse = sort_index(order);

        auto width = unsigned{0};
        for(auto I = unsigned{0}; I < graph.size(); ++I)
            for(const auto J : graph[I]) width = std::max(width, static_cast<unsigned>(std::max(inverse(I), inverse(J)) - std::min(inverse(I), inverse(J))));

        return width;
    }

    void validate_permutation(const uvec& permutation, const unsigned N) {
        REQUIRE(N == permutation.n_elem);
        const uvec sorted = sort(permutation);
        for(auto I = unsigned{0}; I < N; ++I) REQUIRE(I == sorted(I));
    }
} // namespace

TEST_CASE("CSR Graph Construction", "[Utility.Graph]") {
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

TEST_CASE("CSR Graph Empty And Isolated", "[Utility.Graph]") {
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

TEST_CASE("RCM Is A Valid Permutation", "[Utility.Sorting]") {
    constexpr unsigned N = 100;

    std::mt19937 engine{20261206}; // NOLINT(cert-msc51-cpp): reproducible test input

    for(auto trial = 0; trial < 10; ++trial) validate_permutation(suanpan::rcm(make_random_graph(N, .02, engine)), N);
}

TEST_CASE("RCM Handles Empty And Singular Graphs", "[Utility.Sorting]") {
    const uvec empty = suanpan::rcm(suanpan::graph<unsigned>{});
    REQUIRE(0 == empty.n_elem);

    for(auto N = unsigned{1}; N < 6; ++N) {
        const auto graph = make_graph(N, {});
        validate_permutation(suanpan::rcm(graph), N);

        const suanpan::graph<unsigned> isolated(N);
        validate_permutation(suanpan::rcm(isolated), N);
    }
}

TEST_CASE("RCM Restores Path Bandwidth", "[Utility.Sorting]") {
    constexpr unsigned N = 200;

    std::vector<unsigned> permutation(N);
    for(auto I = 0u; I < N; ++I) permutation[I] = (I * 37U) % N;

    std::vector<std::pair<unsigned, unsigned>> edges;
    edges.reserve(N - 1);
    for(auto I = unsigned{0}; I + 1 < N; ++I) edges.emplace_back(permutation[I], permutation[I + 1]);

    const auto graph = make_graph(N, edges);
    const auto order = suanpan::rcm(graph);

    validate_permutation(order, N);
    REQUIRE(1 == bandwidth(graph, order));
}

TEST_CASE("RCM Handles Disconnected Graphs", "[Utility.Sorting]") {
    constexpr unsigned N = 60;

    std::vector<std::pair<unsigned, unsigned>> edges;
    for(auto I = unsigned{0}; I + 1 < N; I += 2) edges.emplace_back(I, I + 1);

    const auto graph = make_graph(N, edges);
    const auto order = suanpan::rcm(graph);

    validate_permutation(order, N);
    REQUIRE(1 == bandwidth(graph, order));
}

TEST_CASE("RCM Of Complete Graph Is A Valid Permutation", "[Utility.Sorting]") {
    constexpr unsigned N = 30;

    std::vector<std::pair<unsigned, unsigned>> edges;
    for(auto I = unsigned{0}; I < N; ++I)
        for(auto J = I + 1; J < N; ++J) edges.emplace_back(I, J);

    const auto graph = make_graph(N, edges);
    const auto order = suanpan::rcm(graph);

    validate_permutation(order, N);
    REQUIRE(N - 1 == bandwidth(graph, order));
}

TEST_CASE("RCM Benchmark", "[.benchmark]") {
    std::mt19937 engine{20261206}; // NOLINT(cert-msc51-cpp): reproducible test input

    for(const auto N : {256u, 1024u}) {
        const auto graph = make_random_graph(N, .01, engine);
        BENCHMARK(std::string("RCM N=" + std::to_string(N)).c_str()) { return suanpan::rcm(graph); };
    }
}
