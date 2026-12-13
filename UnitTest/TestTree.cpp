/*******************************************************************************
 * Copyright (C) 2017-2027 Theodore Chang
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

#include <Toolbox/tree/quadtree.hpp>
#include <random>

TEST_CASE("Quadtree Benchmark", "[.benchmark][Utility][Utility.Tree]") {
    constexpr auto size = 1000.;
    constexpr auto n = 30'000;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution dis(-size, size);

    using tree_t = QuadTree<double, 2>;
    using node_t = tree_t::node_t;

    std::vector<node_t> points;
    points.reserve(n);
    for(auto i = 0; i < n; ++i) points.push_back(node_t{dis(gen), dis(gen)});

    BENCHMARK("Random Insertion") {
        std::vector<tree_t::node_ptr_t> ptrs;
        ptrs.reserve(points.size());
        for(auto&& p : points) ptrs.push_back(&p);
        tree_t tree({.center = {.x = 0.0, .y = 0.0}, .dimension = {.x = size, .y = size}});
        tree.insert(std::move(ptrs));
        tree.overlap({.center = {.x = dis(gen), .y = dis(gen)}, .dimension = {.x = 1, .y = 1}});
        return tree;
    };
}
