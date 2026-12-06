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

#include <Domain/DomainBase.h>
#include <random>

namespace {
    suanpan::graph<unsigned> make_graph(const unsigned N, const std::vector<std::pair<unsigned, unsigned>>& edges) {
        std::vector<std::vector<unsigned>> adjacency(N);

        for(auto I = unsigned{0}; I < N; ++I) adjacency[I].push_back(I); // self loop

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

    void validate_coloring(const suanpan::graph<unsigned>& graph, const std::vector<std::vector<unsigned>>& color_map) {
        std::vector<unsigned> color(graph.size(), graph.size());

        for(auto C = unsigned{0}; C < color_map.size(); ++C) {
            const auto& group = color_map[C];
            REQUIRE_FALSE(group.empty());
            for(const auto node : group) {
                REQUIRE(node < graph.size());
                REQUIRE(graph.size() == color[node]);
                color[node] = C;
            }
        }

        for(auto I = unsigned{0}; I < graph.size(); ++I) {
            REQUIRE(graph.size() != color[I]);
            for(const auto J : graph[I])
                if(I != J) REQUIRE(color[I] != color[J]);
        }
    }

    void validate_both(const suanpan::graph<unsigned>& graph) {
        const auto mis = suanpan::color_mis(graph);
        validate_coloring(graph, mis);

        const auto jp = suanpan::color_jp(graph);
        validate_coloring(graph, jp);

        // both implementations are deterministic
        REQUIRE(mis == suanpan::color_mis(graph));
        REQUIRE(jp == suanpan::color_jp(graph));
    }
} // namespace

TEST_CASE("Color Method Aliases", "[Utility][Utility.Color]") {
    STATIC_REQUIRE(DomainBase::ColorMethod::WP == DomainBase::ColorMethod::MIS);
    STATIC_REQUIRE(DomainBase::ColorMethod::JP != DomainBase::ColorMethod::MIS);
    STATIC_REQUIRE(DomainBase::ColorMethod::JP != DomainBase::ColorMethod::OFF);
}

TEST_CASE("Coloring Empty Graph", "[Utility][Utility.Color]") {
    const suanpan::graph<unsigned> empty;
    REQUIRE(suanpan::color_mis(empty).empty());
    REQUIRE(suanpan::color_jp(empty).empty());
}

TEST_CASE("Coloring Single Node Graph", "[Utility][Utility.Color]") {
    const auto graph = make_graph(1, {});

    const auto mis = suanpan::color_mis(graph);
    REQUIRE(1 == mis.size());
    REQUIRE(1 == mis[0].size());
    REQUIRE(0 == mis[0][0]);

    const auto jp = suanpan::color_jp(graph);
    REQUIRE(1 == jp.size());
    REQUIRE(1 == jp[0].size());
    REQUIRE(0 == jp[0][0]);
}

TEST_CASE("Coloring Complete Graph", "[Utility][Utility.Color]") {
    constexpr unsigned N = 7;

    std::vector<std::pair<unsigned, unsigned>> edges;
    for(auto I = unsigned{0}; I < N; ++I)
        for(auto J = I + 1; J < N; ++J) edges.emplace_back(I, J);

    const auto graph = make_graph(N, edges);
    validate_both(graph);

    REQUIRE(N == suanpan::color_mis(graph).size());
    REQUIRE(N == suanpan::color_jp(graph).size());
}

TEST_CASE("Coloring Nodes With Only Self Loops", "[Utility][Utility.Color]") {
    constexpr unsigned N = 17;
    const auto graph = make_graph(N, {});
    validate_both(graph);

    REQUIRE(1 == suanpan::color_mis(graph).size());
    REQUIRE(1 == suanpan::color_jp(graph).size());
}

TEST_CASE("Coloring Isolated Nodes", "[Utility][Utility.Color]") {
    constexpr unsigned N = 6;

    const suanpan::graph<unsigned> graph(N);

    const auto mis = suanpan::color_mis(graph);
    REQUIRE(1 == mis.size());
    REQUIRE(N == mis[0].size());

    const auto jp = suanpan::color_jp(graph);
    REQUIRE(1 == jp.size());
    REQUIRE(N == jp[0].size());
}

TEST_CASE("Coloring Paths And Cycles", "[Utility][Utility.Color]") {
    constexpr unsigned N = 50;
    constexpr unsigned ODD_N = 49;

    std::vector<std::pair<unsigned, unsigned>> path_edges, cycle_edges, odd_cycle_edges;
    for(auto I = unsigned{0}; I + 1 < N; ++I) path_edges.emplace_back(I, I + 1);
    for(auto I = unsigned{0}; I < N; ++I) cycle_edges.emplace_back(I, (I + 1) % N);
    for(auto I = unsigned{0}; I + 1 < ODD_N; ++I) odd_cycle_edges.emplace_back(I, I + 1);
    odd_cycle_edges.emplace_back(ODD_N - 1, 0);

    const auto path = make_graph(N, path_edges);
    validate_both(path);

    const auto cycle = make_graph(N, cycle_edges);
    validate_both(cycle);

    const auto odd_cycle = make_graph(ODD_N, odd_cycle_edges);
    validate_both(odd_cycle);
    REQUIRE(3 == suanpan::color_mis(odd_cycle).size());
    REQUIRE(3 == suanpan::color_jp(odd_cycle).size());
}

TEST_CASE("Coloring Bipartite Graph", "[Utility][Utility.Color]") {
    constexpr unsigned N = 20;

    std::vector<std::pair<unsigned, unsigned>> edges;
    for(auto I = unsigned{0}; I < N / 2; ++I)
        for(auto J = N / 2; J < N; ++J) edges.emplace_back(I, J);

    const auto graph = make_graph(N, edges);
    validate_both(graph);

    REQUIRE(2 == suanpan::color_mis(graph).size());
    REQUIRE(2 == suanpan::color_jp(graph).size());
}

TEST_CASE("Coloring Random Graphs", "[Utility][Utility.Color]") {
    constexpr unsigned N = 80;

    std::mt19937 engine{20261206}; // NOLINT(cert-msc51-cpp): reproducible test input

    for(const auto density : {.01, .05, .1, .25})
        for(auto trial = 0; trial < 5; ++trial) validate_both(make_random_graph(N, density, engine));
}

TEST_CASE("Jones-Plassmann Parallel Rounds", "[Utility][Utility.Color]") {
    // Enough independent maxima to exercise the parallel coloring rounds.
    constexpr unsigned N = 20000;

    std::vector<std::pair<unsigned, unsigned>> edges;
    edges.reserve(N / 2);
    for(auto I = 0u; I < N; I += 2) edges.emplace_back(I, I + 1);

    const auto graph = make_graph(N, edges);
    const auto color_map = suanpan::color_jp(graph);

    validate_coloring(graph, color_map);
    REQUIRE(2 == color_map.size());
}

TEST_CASE("Jones-Plassmann Parallel Grid", "[Utility][Utility.Color]") {
    // A grid forces conflicting neighbours across several parallel rounds.
    constexpr unsigned WIDTH = 100;
    constexpr unsigned N = WIDTH * WIDTH;

    std::vector<std::pair<unsigned, unsigned>> edges;
    edges.reserve(2 * N);
    for(auto I = 0u; I < WIDTH; ++I)
        for(auto J = 0u; J < WIDTH; ++J) {
            if(I + 1 < WIDTH) edges.emplace_back(I * WIDTH + J, (I + 1) * WIDTH + J);
            if(J + 1 < WIDTH) edges.emplace_back(I * WIDTH + J, I * WIDTH + J + 1);
        }

    const auto graph = make_graph(N, edges);
    const auto color_map = suanpan::color_jp(graph);

    validate_coloring(graph, color_map);
    REQUIRE(5 >= color_map.size()); // at most max_degree + 1
}

TEST_CASE("Coloring Benchmark", "[.benchmark][Utility][Utility.Color]") {
    std::mt19937 engine{20261206}; // NOLINT(cert-msc51-cpp): reproducible test input

    for(const auto N : {256u, 1024u}) {
        const auto graph = make_random_graph(N, .01, engine);

        BENCHMARK(std::string("MIS N=" + std::to_string(N)).c_str()) { return suanpan::color_mis(graph); };
        BENCHMARK(std::string("JP N=" + std::to_string(N)).c_str()) { return suanpan::color_jp(graph); };
    }
}
