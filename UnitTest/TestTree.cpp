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
#include <algorithm>
#include <array>
#include <random>
#include <vector>

static BoundingBox<double> make_box(const double center_x, const double center_y, const double dimension_x, const double dimension_y) { return {.center = {.x = center_x, .y = center_y}, .dimension = {.x = dimension_x, .y = dimension_y}}; }

TEST_CASE("BoundingBox Overlap", "[Utility][Utility.Tree]") {
    const auto box = make_box(0., 0., 1., 1.);

    REQUIRE(box.overlap(box));
    REQUIRE(box.overlap(make_box(.5, .5, .5, .5)));
    // Closed boxes that only touch along an edge or at a corner still overlap.
    REQUIRE(box.overlap(make_box(2., 0., 1., 1.)));
    REQUIRE(box.overlap(make_box(2., 2., 1., 1.)));
    REQUIRE(box.overlap(make_box(1., 1., 0., 0.)));
    REQUIRE_FALSE(box.overlap(make_box(2.1, 0., 1., 1.)));
    REQUIRE_FALSE(box.overlap(make_box(0., 2.1, 1., 1.)));
}

TEST_CASE("Quadtree Empty State", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 1>;

    tree_t tree(make_box(0., 0., 10., 10.));
    const std::vector<tree_t::node_ptr_t> empty;

    REQUIRE(tree.overlap(make_box(0., 0., 1., 1.)).empty());

    tree.insert(empty.begin(), empty.end());
    REQUIRE(tree.overlap(make_box(0., 0., 1., 1.)).empty());
}

TEST_CASE("Quadtree Inserts Single Leaf Node", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 1>;
    using node_t = tree_t::node_t;

    tree_t tree(make_box(0., 0., 10., 10.));
    node_t node{-2., -2.};
    const std::array<tree_t::node_ptr_t, 1> nodes{&node};

    REQUIRE(node.tree == nullptr);

    tree.insert(nodes.begin(), nodes.end());

    REQUIRE(node.tree == &tree);
    REQUIRE_FALSE(node.tree == nullptr);

    const auto leaves = tree.overlap(make_box(-2., -2., .1, .1));
    REQUIRE(leaves.size() == 1);
    REQUIRE(leaves[0] == &tree);
    REQUIRE(leaves[0] == node.tree);

    REQUIRE(tree.overlap(make_box(100., 100., 1., 1.)).empty());
}

TEST_CASE("Quadtree Splits Into Quadrants", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 1>;
    using node_t = tree_t::node_t;

    tree_t tree(make_box(0., 0., 10., 10.));
    node_t lower_left{-2., -2.}, lower_right{2., -2.}, upper_left{-2., 2.}, upper_right{2., 2.};
    const std::vector<tree_t::node_ptr_t> nodes{&lower_left, &lower_right, &upper_left, &upper_right};

    tree.insert(nodes.begin(), nodes.end());

    REQUIRE(lower_left.tree != nullptr);
    REQUIRE(lower_right.tree != nullptr);
    REQUIRE(upper_left.tree != nullptr);
    REQUIRE(upper_right.tree != nullptr);

    REQUIRE_FALSE(lower_left.tree == lower_right.tree);
    REQUIRE_FALSE(lower_left.tree == upper_left.tree);
    REQUIRE_FALSE(lower_left.tree == upper_right.tree);
    REQUIRE_FALSE(lower_right.tree == upper_left.tree);
    REQUIRE_FALSE(lower_right.tree == upper_right.tree);
    REQUIRE_FALSE(upper_left.tree == upper_right.tree);
    REQUIRE_FALSE(lower_left.tree == &tree);

    const auto all_leaves = tree.overlap(make_box(0., 0., 10., 10.));
    REQUIRE(all_leaves.size() == 4);

    const auto check_query = [&tree](const node_t& node, const double x, const double y) {
        const auto leaves = tree.overlap(make_box(x, y, .1, .1));
        REQUIRE(leaves.size() == 1);
        REQUIRE(leaves[0] == node.tree);
    };

    check_query(lower_left, -2., -2.);
    check_query(lower_right, 2., -2.);
    check_query(upper_left, -2., 2.);
    check_query(upper_right, 2., 2.);
}

TEST_CASE("Quadtree Queries Touching Leaf Boundaries", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 1>;
    using node_t = tree_t::node_t;

    tree_t tree(make_box(0., 0., 10., 10.));
    node_t center{0., 0.}, opposite{5., 5.};
    tree.insert(std::vector<tree_t::node_ptr_t>{&center, &opposite});

    REQUIRE(center.tree != nullptr);
    const auto leaves = tree.overlap(make_box(0., 0., 0., 0.));
    REQUIRE(std::find(leaves.begin(), leaves.end(), center.tree) != leaves.end());

    tree_t boundary_tree(make_box(0., 0., 10., 10.));
    node_t corner{10., 10.}, other{-5., -5.};
    boundary_tree.insert(std::vector<tree_t::node_ptr_t>{&corner, &other});

    REQUIRE(corner.tree != nullptr);
    const auto boundary_leaves = boundary_tree.overlap(make_box(10., 10., 0., 0.));
    REQUIRE(boundary_leaves.size() == 1);
    REQUIRE(boundary_leaves[0] == corner.tree);
}

TEST_CASE("Quadtree Handles Coincident Nodes", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 1>;
    using node_t = tree_t::node_t;

    tree_t tree(make_box(0., 0., 10., 10.));
    node_t first{1., 1.}, second{1., 1.}, third{1., 1.};
    const std::vector<tree_t::node_ptr_t> nodes{&first, &second, &third};

    tree.insert(nodes.begin(), nodes.end());

    REQUIRE(first.tree != nullptr);
    REQUIRE(first.tree == second.tree);
    REQUIRE(second.tree == third.tree);

    const auto leaves = tree.overlap(make_box(1., 1., .1, .1));
    REQUIRE(leaves.size() == 1);
    REQUIRE(leaves[0] == first.tree);
}

TEST_CASE("Quadtree Supports Incremental Insertion", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 1>;
    using node_t = tree_t::node_t;

    tree_t tree(make_box(0., 0., 10., 10.));
    node_t first{-5., -5.}, second{5., 5.};
    tree.insert(std::vector<tree_t::node_ptr_t>{&first, &second});

    REQUIRE(first.tree != nullptr);
    REQUIRE(second.tree != nullptr);
    REQUIRE_FALSE(first.tree == second.tree);

    const std::vector<tree_t::node_ptr_t> empty;
    tree.insert(empty.begin(), empty.end());

    node_t third{-7., -7.}, fourth{-5., 5.};
    tree.insert(std::vector<tree_t::node_ptr_t>{&third, &fourth});

    const auto check_query = [&tree](const node_t& node, const double x, const double y) {
        REQUIRE(node.tree != nullptr);
        const auto leaves = tree.overlap(make_box(x, y, .1, .1));
        REQUIRE(std::find(leaves.begin(), leaves.end(), node.tree) != leaves.end());
    };

    check_query(first, -5., -5.);
    check_query(second, 5., 5.);
    check_query(third, -7., -7.);
    check_query(fourth, -5., 5.);

    using wide_tree_t = QuadTree<double, 2>;
    using wide_node_t = wide_tree_t::node_t;

    wide_tree_t wide_tree(make_box(0., 0., 10., 10.));
    wide_node_t wide_first{-1., -1.}, wide_second{-2., -2.};
    wide_tree.insert(std::vector<wide_tree_t::node_ptr_t>{&wide_first});
    wide_tree.insert(std::vector<wide_tree_t::node_ptr_t>{&wide_second});

    REQUIRE(wide_first.tree == &wide_tree);
    REQUIRE(wide_second.tree == &wide_tree);
    const auto wide_leaves = wide_tree.overlap(make_box(-1., -1., .1, .1));
    REQUIRE(wide_leaves.size() == 1);
    REQUIRE(wide_leaves[0] == &wide_tree);
}

TEST_CASE("Quadtree Queries Many Deterministic Nodes", "[Utility][Utility.Tree]") {
    using tree_t = QuadTree<double, 2>;
    using node_t = tree_t::node_t;

    constexpr auto count = 256;
    std::mt19937 engine{20261206}; // NOLINT(cert-msc51-cpp): reproducible test input
    std::uniform_real_distribution distribution(-100., 100.);

    std::vector<node_t> nodes;
    nodes.reserve(count);
    for(auto i = 0; i < count; ++i) nodes.emplace_back(node_t{distribution(engine), distribution(engine)});

    tree_t tree(make_box(0., 0., 100., 100.));
    std::vector<tree_t::node_ptr_t> pointers;
    pointers.reserve(count);
    for(auto& node : nodes) pointers.push_back(&node);

    tree.insert(pointers.begin(), pointers.end());

    const auto leaves = tree.overlap(make_box(0., 0., 100., 100.));
    REQUIRE_FALSE(leaves.empty());
    REQUIRE(leaves.size() <= pointers.size());

    for(const auto& node : nodes) {
        REQUIRE(node.tree != nullptr);
        const auto found = tree.overlap(make_box(node.x, node.y, .01, .01));
        REQUIRE(std::find(found.begin(), found.end(), node.tree) != found.end());
    }
}

TEST_CASE("Quadtree Default Template Arguments", "[Utility][Utility.Tree]") {
    QuadTree<> tree(make_box(0., 0., 10., 10.));
    RefNode2D<> node{0., 0.};

    tree.insert(std::vector<QuadTree<>::node_ptr_t>{&node});

    REQUIRE(node.tree != nullptr);
    const auto leaves = tree.overlap(make_box(0., 0., 1., 1.));
    REQUIRE(leaves.size() == 1);
    REQUIRE(leaves[0] == &tree);
}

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
