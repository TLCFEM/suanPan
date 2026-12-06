#include "CatchHeader.h"

#include <Toolbox/sort_color.hpp>

namespace {
    /**
     * @brief Build a graph of N nodes without any edges.
     *
     * Self-loops are not required by the coloring algorithms. Tests that need
     * self-loops add them explicitly.
     */
    auto make_graph(const uword N) {
        return suanpan::graph<unsigned>(N);
    }

    void connect(suanpan::graph<unsigned>& g, const uword A, const uword B) {
        g[A].insert(static_cast<unsigned>(B));
        g[B].insert(static_cast<unsigned>(A));
    }

    auto make_grid(const uword width, const uword height) {
        auto g = make_graph(width * height);

        for(uword I = 0; I < width; ++I)
            for(uword J = 0; J < height; ++J) {
                const auto node = I * height + J;
                if(I + 1 < width) connect(g, node, node + height);
                if(J + 1 < height) connect(g, node, node + 1);
            }

        return g;
    }

    /**
     * @brief Validate that a coloring is valid for the given graph.
     *
     * A valid proper graph coloring must:
     *  - assign every node exactly once;
     *  - never assign two adjacent (connected, distinct) nodes the same color.
     */
    void validate_coloring(const suanpan::graph<unsigned>& node_register, const std::vector<std::vector<unsigned>>& color_map) {
        std::vector seen(node_register.size(), false);

        for(const auto& color : color_map) {
            REQUIRE_FALSE(color.empty());
            for(const auto node : color) {
                REQUIRE(node < node_register.size());
                REQUIRE_FALSE(seen[node]);
                seen[node] = true;
            }
        }

        for(const auto& color : color_map)
            for(auto I = 0u; I < color.size(); ++I)
                for(auto J = I + 1u; J < color.size(); ++J)
                    // nodes in a color are all distinct (see `seen` above), so a self-loop is impossible
                    REQUIRE_FALSE(node_register[color[I]].contains(color[J]));

        for(auto flag : seen) REQUIRE(flag);
    }
} // namespace

TEST_CASE("Coloring Empty Graph", "[Utility.Color]") {
    const suanpan::graph<unsigned> empty{};
    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) REQUIRE(algorithm(empty).empty());
}

TEST_CASE("Coloring Single Node Graph", "[Utility.Color]") {
    const auto g = make_graph(1);
    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) {
        const auto color_map = algorithm(g);
        REQUIRE(1 == color_map.size());
        REQUIRE(1 == color_map[0].size());
        REQUIRE(0u == color_map[0][0]);
    }
}

TEST_CASE("Coloring Complete Graph", "[Utility.Color]") {
    // a complete graph (every pair of distinct nodes connected) needs N colors
    constexpr uword N = 5;
    auto g = make_graph(N);
    for(uword I = 0; I < N; ++I)
        for(uword J = I + 1; J < N; ++J) connect(g, I, J);

    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) {
        const auto color_map = algorithm(g);
        REQUIRE(N == color_map.size());
        validate_coloring(g, color_map);
    }
}

TEST_CASE("Coloring Nodes With Only Self Loops", "[Utility.Color]") {
    // nodes with only self-loops are effectively independent: one color suffices
    constexpr uword N = 7;
    auto isolated = make_graph(N);
    for(uword I = 0; I < N; ++I) isolated[I].insert(static_cast<unsigned>(I)); // self loop

    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) {
        const auto color_map = algorithm(isolated);
        REQUIRE(1 == color_map.size());
        REQUIRE(N == color_map[0].size());
        validate_coloring(isolated, color_map);
    }
}

TEST_CASE("Coloring Nodes Without Self Loops", "[Utility.Color]") {
    // self-loops must not be required for termination
    constexpr uword N = 7;
    const auto isolated = make_graph(N);

    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) {
        const auto color_map = algorithm(isolated);
        REQUIRE(1 == color_map.size());
        REQUIRE(N == color_map[0].size());
        validate_coloring(isolated, color_map);
    }
}

TEST_CASE("Coloring Bipartite Graph", "[Utility.Color]") {
    // a complete bipartite graph - greedy coloring must still be valid
    constexpr uword N = 6;
    auto g = make_graph(N);
    for(uword I = 0; I < N / 2; ++I)
        for(uword J = N / 2; J < N; ++J) connect(g, I, J);

    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) validate_coloring(g, algorithm(g));
}

TEST_CASE("Coloring Graph With Isolated Nodes", "[Utility.Color]") {
    // a connected component plus isolated nodes must still be fully colored
    constexpr uword N = 6;
    auto g = make_graph(N);
    connect(g, 0, 1);
    connect(g, 1, 2);

    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) validate_coloring(g, algorithm(g));
}

TEST_CASE("Coloring Regular Graph", "[Utility.Color]") {
    // regular graphs stress the priority tie-breaking of the JP implementation
    const auto g = make_grid(20, 20);

    for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) validate_coloring(g, algorithm(g));
}

TEST_CASE("Coloring Random Graphs", "[Utility.Color]") {
    for(auto trial = 0; trial < 20; ++trial) {
        constexpr uword N = 40;
        auto g = make_graph(N);
        for(uword I = 0; I < N; ++I)
            for(uword J = I + 1; J < N; ++J)
                if(randu() < .1) connect(g, I, J);

        for(const auto algorithm : {&sort_color_mis<unsigned>, &sort_color_jp<unsigned>}) validate_coloring(g, algorithm(g));
    }
}

TEST_CASE("Coloring JP Deterministic", "[Utility.Color]") {
    constexpr uword N = 40;
    auto g = make_graph(N);
    for(uword I = 0; I < N; ++I)
        for(uword J = I + 1; J < N; ++J)
            if(randu() < .1) connect(g, I, J);

    const auto first = sort_color_jp(g);
    const auto second = sort_color_jp(g);

    REQUIRE(first == second);
    validate_coloring(g, first);
}
