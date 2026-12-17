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
/**
 * @class QuadTree
 * @brief A bucketed quadtree for spatial queries.
 *
 * @author tlc
 * @date 25/04/2026
 * @version 0.1.0
 * @file quadtree.hpp
 * @addtogroup Utility
 * @{
 */

#pragma once

#include "common.hpp"

#include <array>
#include <memory>
#include <variant>
#include <vector>

#ifdef SUANPAN_MT
#include <oneapi/tbb/parallel_for.h>
#endif

template<std::floating_point T, unsigned BUCKET_SIZE> class QuadTree;

template<std::floating_point T = double, unsigned BUCKET_SIZE = 1> struct RefNode2D : Node2D<T> {
    const QuadTree<T, BUCKET_SIZE>* tree{nullptr};
};

template<std::floating_point T = double, unsigned BUCKET_SIZE = 1> class QuadTree {
public:
    using node_t = RefNode2D<T, BUCKET_SIZE>;
    using node_ptr_t = node_t*;

    static_assert(BUCKET_SIZE > 0, "The bucket size must be positive.");

private:
    using leaf_t = std::vector<node_ptr_t>;
    using subtree_t = std::array<std::unique_ptr<QuadTree>, 4>;

    static constexpr unsigned MAX_DEPTH = 64;

    const BoundingBox<T> box;

    std::variant<leaf_t, subtree_t> child;

    const QuadTree* parent{nullptr};

    void attach(const QuadTree* in_parent) { parent = in_parent; }

    [[nodiscard]] std::unique_ptr<QuadTree> make_subtree(const unsigned index) const {
        const auto dx = T(.5) * box.dimension.x, dy = T(.5) * box.dimension.y;
        auto subtree = std::make_unique<QuadTree>(BoundingBox<T>{{box.center.x + ((index & 1U) != 0U ? dx : -dx), box.center.y + ((index & 2U) != 0U ? dy : -dy)}, {dx, dy}});
        subtree->attach(this);
        return subtree;
    }

    void insert(leaf_t&& in_child, const unsigned depth) {
        if(in_child.empty()) return;

        if(auto* nodes = std::get_if<leaf_t>(&child)) {
            if(nodes->empty()) *nodes = std::move(in_child);
            else {
                nodes->reserve(nodes->size() + in_child.size());
                for(auto&& node : in_child) nodes->push_back(node);
            }

            if(nodes->size() <= BUCKET_SIZE || depth >= MAX_DEPTH) {
                for(auto&& node : *nodes) node->tree = this;
                return;
            }

            std::array<leaf_t, 4> buckets;
            for(auto&& node : *nodes) buckets[2 * (node->y > box.center.y) + (node->x > box.center.x)].push_back(node);
            for(auto&& bucket : buckets) bucket.shrink_to_fit();

            auto& subtrees = std::get<subtree_t>(child = subtree_t());

            for(auto i = 0U; i < 4U; ++i)
                if(!buckets[i].empty()) subtrees[i] = make_subtree(i);

#ifdef SUANPAN_MT
            tbb::parallel_for(0U, 4U, [&](const auto i) {
                if(subtrees[i]) subtrees[i]->insert(std::move(buckets[i]), depth + 1);
            });
#else
            for(auto i = 0U; i < 4U; ++i)
                if(subtrees[i]) subtrees[i]->insert(std::move(buckets[i]), depth + 1);
#endif
            return;
        }

        auto& subtrees = std::get<subtree_t>(child);

        std::array<leaf_t, 4> buckets;
        for(auto&& node : in_child) buckets[2 * (node->y > box.center.y) + (node->x > box.center.x)].push_back(node);
        for(auto&& bucket : buckets) bucket.shrink_to_fit();

        for(auto i = 0U; i < 4U; ++i)
            if(!buckets[i].empty() && !subtrees[i]) subtrees[i] = make_subtree(i);

#ifdef SUANPAN_MT
        tbb::parallel_for(0U, 4U, [&](const auto i) {
            if(!buckets[i].empty()) subtrees[i]->insert(std::move(buckets[i]), depth + 1);
        });
#else
        for(auto i = 0U; i < 4U; ++i)
            if(!buckets[i].empty()) subtrees[i]->insert(std::move(buckets[i]), depth + 1);
#endif
    }

public:
    explicit QuadTree(BoundingBox<T>&& in_box)
        : box(std::move(in_box)) {}

    template<std::forward_iterator IT> void insert(IT begin, IT end) requires std::is_convertible_v<std::iter_value_t<IT>, node_ptr_t> { insert(leaf_t(begin, end), 0); }

    void insert(leaf_t&& in_child) { insert(std::move(in_child), 0); }

    std::vector<const QuadTree*> overlap(const BoundingBox<T>& target) const {
        if(!box.overlap(target)) return {};

        if(const auto* nodes = std::get_if<leaf_t>(&child)) return nodes->empty() ? std::vector<const QuadTree*>{} : std::vector<const QuadTree*>{this};

        std::vector<const QuadTree*> result;
        for(auto&& subtree : std::get<subtree_t>(child)) {
            if(!subtree) continue;
            auto sub_result = subtree->overlap(target);
            result.insert(result.end(), sub_result.begin(), sub_result.end());
        }
        return result;
    }
};

//! @}
