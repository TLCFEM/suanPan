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
#include <Domain/Node.h>

TEST_CASE("GroupUniformDisplacement Resolves Node Groups", "[Constraint]") {
    auto domain = std::make_shared<Domain>(1);

    auto dof = 0u;
    for(auto tag = 1u; tag <= 4u; ++tag) {
        auto node = std::make_shared<Node>(tag, vec{static_cast<double>(tag), 0.});
        node->ensure_dof(2, {Node::DOF::U1, Node::DOF::U2});
        node->set_original_dof(dof);
        node->set_reordered_dof(node->get_original_dof());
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

    REQUIRE(expected.n_elem == actual.n_elem);
    for(auto I = 0u; I < expected.n_elem; ++I) REQUIRE(expected(I) == actual(I));

    auto insufficient = std::make_shared<GroupUniformDisplacement>(3, uvec{3}, Node::DOF::U2);
    REQUIRE(SUANPAN_FAIL == insufficient->initialize(domain));
}
