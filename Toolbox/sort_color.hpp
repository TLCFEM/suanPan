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
 * @file sort_color.hpp
 * @brief Graph coloring algorithms.
 *
 * `sort_color_mis` is a sequential greedy algorithm, `sort_color_jp` is a
 * parallel Jones-Plassmann algorithm. Both return a proper coloring of the
 * input graph as groups of node tags.
 *
 * @author tlc
 * @date 22/02/2022
 * @version 0.2.0
 * @addtogroup Utility
 * @{
 */

// ReSharper disable IdentifierTypo
#ifndef SORT_COLOR_HPP
#define SORT_COLOR_HPP

#include "container.h"
#include "utility.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace sort_color_detail {
    inline std::vector<int>& color_buffer() {
        thread_local std::vector<int> buffer;
        return buffer;
    }

    // invertible 32-bit mixer, used to break degree ties without creating priority collisions
    inline std::uint32_t scramble(const std::uint32_t x) {
        auto y = x;
        y ^= y >> 16;
        y *= 0x7feb352du;
        y ^= y >> 15;
        y *= 0x846ca68bu;
        y ^= y >> 16;
        return y;
    }
} // namespace sort_color_detail

template<typename T> std::vector<std::vector<T>> sort_color_mis(const suanpan::graph<T>& node_register) {
    wall_clock timer;
    timer.tic();

    const auto num_node = static_cast<uword>(node_register.size());

    uvec weight(num_node, fill::none);

    suanpan::for_each(num_node, [&](const auto I) { weight(I) = static_cast<uword>(node_register[I].size()); });

    // stable descending degree, equal degrees keep ascending node index
    const auto order = sort_index(weight, "descend").eval();

    // stamp[I] == generation marks a node adjacent to a colored node of the current color
    std::vector<uword> stamp(num_node, 0);
    std::vector<char> colored(num_node, false);

    std::vector<std::vector<T>> color_map;

    uword generation = 0;
    uword colored_count = 0;
    while(colored_count < num_node) {
        ++generation;
        color_map.emplace_back();
        auto& color = color_map.back();

        for(const auto I : order) {
            if(colored[I] || stamp[I] == generation) continue;

            color.emplace_back(static_cast<T>(I));
            colored[I] = true;
            ++colored_count;
            stamp[I] = generation;

            for(const auto neighbour : node_register[I]) stamp[static_cast<uword>(neighbour)] = generation;
        }
    }

    for(auto& color : color_map) color.shrink_to_fit();
    color_map.shrink_to_fit();

    suanpan_debug("Coloring algorithm takes {:.5E} seconds.\n", timer.toc());

    return color_map;
}

/**
 * @brief A parallel Jones-Plassmann graph coloring algorithm.
 *
 * The graph is converted to compressed sparse row storage so that each round
 * can scan adjacency in parallel. Vertices are prioritized by descending
 * degree, with an index-derived hash as a deterministic tie-breaker, so that
 * priorities are unique and the selected vertices always form an independent
 * set.
 */
template<typename T> std::vector<std::vector<T>> sort_color_jp(const suanpan::graph<T>& node_register) {
    wall_clock timer;
    timer.tic();

    const auto num_node = static_cast<uword>(node_register.size());

    std::vector<uword> offset(num_node + 1, 0);
    suanpan::for_each(num_node, [&](const auto I) { offset[I + 1] = static_cast<uword>(node_register[I].size()); });
    for(uword I = 0; I < num_node; ++I) offset[I + 1] += offset[I];

    std::vector<T> adjacency(offset.back());
    suanpan::for_each(num_node, [&](const auto I) {
        auto cursor = offset[I];
        for(const auto neighbour : node_register[I]) adjacency[cursor++] = neighbour;
    });

    // deterministic priorities: higher degree first, scrambled index breaks ties
    std::vector<std::uint64_t> priority(num_node);
    suanpan::for_each(num_node, [&](const auto I) {
        const auto degree = static_cast<std::uint64_t>(offset[I + 1] - offset[I]);
        priority[I] = (degree << 32) | sort_color_detail::scramble(static_cast<std::uint32_t>(I));
    });

    constexpr auto uncolored = -1;

    std::vector<int> color(num_node, uncolored);
    std::vector<char> selected(num_node, false);

    std::atomic<uword> remaining{num_node};

    while(remaining.load(std::memory_order_relaxed) > 0) {
        // select an independent set: vertices with no higher-priority uncolored neighbour
        suanpan::for_each(num_node, [&](const auto I) {
            selected[I] = false;
            if(color[I] != uncolored) return;
            for(auto J = offset[I]; J < offset[I + 1]; ++J) {
                const auto neighbour = static_cast<uword>(adjacency[J]);
                if(color[neighbour] == uncolored && priority[neighbour] > priority[I]) return;
            }
            selected[I] = true;
        });

        // selected vertices are independent, so their colors can be assigned concurrently
        suanpan::for_each(num_node, [&](const auto I) {
            if(!selected[I]) return;

            auto& used = sort_color_detail::color_buffer();
            used.clear();
            for(auto J = offset[I]; J < offset[I + 1]; ++J)
                if(const auto c = color[static_cast<uword>(adjacency[J])]; c != uncolored) used.emplace_back(c);
            std::sort(used.begin(), used.end());

            auto c = 0;
            for(const auto existing : used) {
                if(existing == c) ++c;
                else if(existing > c) break;
            }

            color[I] = c;
            remaining.fetch_sub(1, std::memory_order_relaxed);
        });
    }

    auto color_count = 0;
    for(const auto c : color) color_count = std::max(color_count, c + 1);

    std::vector<std::vector<T>> color_map(static_cast<std::size_t>(color_count));
    for(uword I = 0; I < num_node; ++I) color_map[static_cast<std::size_t>(color[I])].emplace_back(static_cast<T>(I));

    for(auto& group : color_map) group.shrink_to_fit();
    color_map.shrink_to_fit();

    suanpan_debug("Coloring algorithm takes {:.5E} seconds.\n", timer.toc());

    return color_map;
}

#endif

//! @}
