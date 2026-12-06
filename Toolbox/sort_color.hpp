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
 * @fn sort_color_mis
 * @brief A greedy graph coloring algorithm.
 * @author tlc
 * @date 22/02/2022
 * @version 0.1.2
 * @file sort_color.hpp
 * @addtogroup Utility
 * @{
 */

// ReSharper disable IdentifierTypo
#ifndef SORT_COLOR_HPP
#define SORT_COLOR_HPP

#include "container.h"
#include "utility.h"

#include <vector>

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

#endif

//! @}
