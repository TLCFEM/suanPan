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
 * @class graph
 * @brief A compact CSR graph together with graph ordering and coloring algorithms.
 *
 * The graph is undirected: each edge must be stored in both adjacency lists.
 * Self-loops are permitted. The coloring algorithms ignore them, while RCM simply
 * does not visit a vertex twice.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @file graph.h
 * @addtogroup Utility
 * @{
 */

#ifndef GRAPH_H
#define GRAPH_H

#include <concepts>
#include <span>
#include <suanPan.h>
#include <vector>

namespace suanpan {
    template<std::unsigned_integral T = unsigned> class graph {
    public:
        std::vector<T> off; // size n + 1
        std::vector<T> idx; // neighbour indices

        graph() = default;
        // Create N isolated vertices with no neighbours.
        explicit graph(const T N)
            : off(static_cast<std::size_t>(N) + 1, T{0}) {}

        [[nodiscard]] T size() const { return off.empty() ? T{0} : static_cast<T>(off.size()) - 1; }
        [[nodiscard]] bool empty() const { return 0 == size(); }

        [[nodiscard]] T degree(const T I) const { return off[I + 1] - off[I]; }

        // Precondition: I < size().
        [[nodiscard]] std::span<const T> operator[](const T I) const { return std::span<const T>(idx).subspan(off[I], degree(I)); }

        [[nodiscard]] std::vector<T> degrees() const;

        /**
         * @brief Build a graph from adjacency lists.
         *
         * Each row is sorted and deduplicated. Passing an rvalue avoids one copy.
         * Every neighbour index must lie in `[0, adjacency.size())`.
         */
        [[nodiscard]] static graph from_adjacency(std::vector<std::vector<T>> adjacency);
    };

    /**
     * @brief Reverse Cuthill--McKee reordering.
     * @return A permutation in which entry `i` stores the old index placed at `i`.
     */
    template<std::unsigned_integral T> [[nodiscard]] uvec rcm(const graph<T>&);

    /**
     * @brief Maximal independent-set (Welsh--Powell) coloring.
     * @return Color classes, each storing vertex indices.
     */
    template<std::unsigned_integral T> [[nodiscard]] std::vector<std::vector<T>> color_mis(const graph<T>&);

    /**
     * @brief Parallel Jones--Plassmann coloring.
     * @return Color classes, each storing vertex indices.
     */
    template<std::unsigned_integral T> [[nodiscard]] std::vector<std::vector<T>> color_jp(const graph<T>&);
} // namespace suanpan

#endif

//! @}
