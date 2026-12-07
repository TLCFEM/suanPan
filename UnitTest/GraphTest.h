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
 * @file GraphTest.h
 * @brief Helpers to build test graphs from edge lists.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#ifndef GRAPHTEST_H
#define GRAPHTEST_H

#include <Toolbox/graph.hpp>
#include <random>

namespace suanpan::test {
    inline suanpan::graph<unsigned> make_graph(const unsigned N, const std::vector<std::pair<unsigned, unsigned>>& edges) {
        std::vector<unsigned> off{0}, idx;
        off.reserve(edges.size() + N + 1);
        idx.reserve(2 * edges.size() + N);

        // One singleton clique per node, so every node carries a self-loop.
        for(auto I = unsigned{0}; I < N; ++I) {
            idx.emplace_back(I);
            off.emplace_back(static_cast<unsigned>(idx.size()));
        }

        for(const auto& [A, B] : edges) {
            idx.emplace_back(A);
            idx.emplace_back(B);
            off.emplace_back(static_cast<unsigned>(idx.size()));
        }

        return suanpan::graph<unsigned>::from_cliques(off, idx, N);
    }

    inline suanpan::graph<unsigned> make_random_graph(const unsigned N, const double density, std::mt19937& engine) {
        std::uniform_real_distribution<double> distribution(0., 1.);

        std::vector<std::pair<unsigned, unsigned>> edges;
        edges.reserve(static_cast<std::size_t>(N) * N / 2);
        for(auto I = unsigned{0}; I < N; ++I)
            for(auto J = I + 1; J < N; ++J)
                if(distribution(engine) < density) edges.emplace_back(I, J);

        return make_graph(N, edges);
    }
} // namespace suanpan::test

#endif

//! @}
