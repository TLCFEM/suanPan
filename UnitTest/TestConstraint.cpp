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

#include <Constraint/UniformDisplacement.h>
#include <Domain/Domain.h>
#include <Domain/Group/NodeGroup.h>

TEST_CASE("GroupUniformDisplacement Resolves Node Groups", "[Constraint]") {
    auto domain = std::make_shared<Domain>(1);

    // 4 nodes with 2 DoF each; the reordering is a global permutation indexed by the original DoF,
    // as constructed by Domain::reorder_dof()
    const uvec reorder{7, 6, 5, 4, 3, 2, 1, 0};

    auto dof = 0u;
    for(auto tag = 1u; tag <= 4u; ++tag) {
        auto node = std::make_shared<Node>(tag, vec{static_cast<double>(tag), 0.});
        node->ensure_dof(2, {Node::DOF::U1, Node::DOF::U2});
        node->set_original_dof(dof);
        node->set_reordered_dof(reorder);
        REQUIRE(domain->insert(node));
    }

    REQUIRE(domain->insert(std::make_shared<NodeGroup>(1, uvec{1, 2})));
    REQUIRE(domain->insert(std::make_shared<NodeGroup>(2, uvec{2, 3})));
    REQUIRE(domain->insert(std::make_shared<NodeGroup>(3, uvec{4})));

    auto uniform = std::make_shared<UniformDisplacement>(1, uvec{1, 2, 3}, Node::DOF::U2);
    auto group = std::make_shared<GroupUniformDisplacement>(2, uvec{1, 2}, Node::DOF::U2);

    REQUIRE(SUANPAN_SUCCESS == uniform->initialize(domain));
    REQUIRE(SUANPAN_SUCCESS == group->initialize(domain));

    const auto& expected = uniform->get_node_dof();
    const auto& actual = group->get_node_dof();

    // groups 1 and 2 resolve to nodes 1, 2 and 3, whose U2 is reordered from {1, 3, 5} to {6, 4, 2}
    const uvec expected_dof{6, 4, 2};
    REQUIRE(expected.n_elem == actual.n_elem);
    REQUIRE(expected_dof.n_elem == actual.n_elem);
    for(auto I = 0u; I < expected_dof.n_elem; ++I) {
        REQUIRE(expected(I) == actual(I));
        REQUIRE(expected_dof(I) == actual(I));
    }

    REQUIRE(2 == uniform->get_multiplier_size());
    REQUIRE(2 == group->get_multiplier_size());

    auto insufficient = std::make_shared<GroupUniformDisplacement>(3, uvec{3}, Node::DOF::U2);
    REQUIRE(SUANPAN_FAIL == insufficient->initialize(domain));
}
