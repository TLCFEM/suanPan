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
 * @class csr_graph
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

#include <span>
#include <suanPan.h>
#include <vector>

namespace suanpan {
    class csr_graph {
    public:
        std::vector<unsigned> off; // size n + 1
        std::vector<unsigned> idx; // neighbour indices

        csr_graph() = default;
        // Create N isolated vertices with no neighbours.
        explicit csr_graph(const unsigned N)
            : off(N + 1, 0) {}

        [[nodiscard]] unsigned size() const { return off.empty() ? 0 : static_cast<unsigned>(off.size()) - 1; }
        [[nodiscard]] bool empty() const { return 0 == size(); }

        [[nodiscard]] unsigned degree(const unsigned I) const { return off[I + 1] - off[I]; }

        // Precondition: I < size().
        [[nodiscard]] std::span<const unsigned> operator[](const unsigned I) const { return std::span<const unsigned>(idx).subspan(off[I], degree(I)); }

        [[nodiscard]] std::vector<unsigned> degrees() const;

        /**
         * @brief Build a graph from adjacency lists.
         *
         * Each row is sorted and deduplicated. Passing an rvalue avoids one copy.
         * Every neighbour index must lie in `[0, adjacency.size())`.
         */
        [[nodiscard]] static csr_graph from_adjacency(std::vector<std::vector<unsigned>> adjacency);
    };

    /**
     * @brief Reverse Cuthill--McKee reordering.
     * @return A permutation in which entry `i` stores the old index placed at `i`.
     */
    [[nodiscard]] uvec rcm(const csr_graph&);

    /**
     * @brief Maximal independent-set (Welsh--Powell) coloring.
     * @return Color classes, each storing vertex indices.
     */
    [[nodiscard]] std::vector<std::vector<unsigned>> color_mis(const csr_graph&);

    /**
     * @brief Parallel Jones--Plassmann coloring.
     * @return Color classes, each storing vertex indices.
     */
    [[nodiscard]] std::vector<std::vector<unsigned>> color_jp(const csr_graph&);
} // namespace suanpan

#endif

//! @}
