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

#include "NodeFacet.h"

#include <Domain/Factory.hpp>
#include <Toolbox/tensor.h>

namespace transform = suanpan::transform;

NodeFacet::NodeFacet(const unsigned T, const unsigned A, uvec&& N)
    : Constraint(T, A, {Node::DOF::U1, Node::DOF::U2, Node::DOF::U3}, {}, 1) { target_node = std::move(N); }

int NodeFacet::initialize(const shared_ptr<DomainBase>& D) {
    if(SUANPAN_SUCCESS != Constraint::initialize(D)) return SUANPAN_FAIL;

    if(!validate_node(D)) return SUANPAN_FAIL;

    target_dof = collect_node_dof(D);

    set_multiplier_size(0u);

    return SUANPAN_SUCCESS;
}

int NodeFacet::process(const shared_ptr<DomainBase>& D) {
    const auto node_i = D->get<Node>(target_node(0))->trial_position(3u);
    const auto node_j = D->get<Node>(target_node(1))->trial_position(3u);
    const auto node_k = D->get<Node>(target_node(2))->trial_position(3u);
    const auto node_s = D->get<Node>(target_node(3))->trial_position(3u);

    const vec edge_i = node_k - node_j;
    const vec edge_j = node_i - node_k;
    const vec edge_k = node_j - node_i;
    const vec outer_normal = cross(edge_j, edge_k);
    vec s_i = node_s - node_i;

    const auto pen = dot(s_i, outer_normal);

    if(0u == lagrangian_size && (pen > 0. || dot(node_s - node_j, cross(edge_i, outer_normal)) > 0. || dot(node_s - node_k, cross(edge_j, outer_normal)) > 0. || dot(s_i, cross(edge_k, outer_normal)) > 0.)) return SUANPAN_SUCCESS;

    set_multiplier_size(1u);

    static constexpr span span_i{0, 2}, span_j{3, 5}, span_k{6, 8}, span_s{9, 11};

    auxiliary_stiffness.zeros(D->get_factory()->get_size(), lagrangian_size);
    auxiliary_resistance = pen;

    auto skew_edge_i = transform::skew_symm(edge_i);
    auto skew_edge_j = transform::skew_symm(edge_j);
    auto skew_edge_k = transform::skew_symm(edge_k);

    const rowvec dpdi = s_i.t() * skew_edge_i - outer_normal.t();
    const rowvec dpdj = s_i.t() * skew_edge_j;
    const rowvec dpdk = s_i.t() * skew_edge_k;

    for(auto I = 0, J = 3, K = 6, L = 9; I < 3; ++I, ++J, ++K, ++L) {
        auxiliary_stiffness(target_dof(I)) = dpdi(I);
        auxiliary_stiffness(target_dof(J)) = dpdj(I);
        auxiliary_stiffness(target_dof(K)) = dpdk(I);
        auxiliary_stiffness(target_dof(L)) = outer_normal(I);
    }

    skew_edge_i *= trial_lambda(0);
    skew_edge_j *= trial_lambda(0);
    skew_edge_k *= trial_lambda(0);

    const auto skew_s_i = transform::skew_symm(s_i *= trial_lambda(0));

    stiffness.zeros(target_dof.n_elem, target_dof.n_elem);
    stiffness(span_i, span_j) = -(stiffness(span_j, span_i) = skew_s_i + skew_edge_j);
    stiffness(span_i, span_k) = -(stiffness(span_k, span_i) = skew_edge_k - skew_s_i);
    stiffness(span_j, span_k) = -(stiffness(span_k, span_j) = skew_s_i);
    stiffness(span_i, span_s) = -(stiffness(span_s, span_i) = skew_edge_i);
    stiffness(span_j, span_s) = -(stiffness(span_s, span_j) = skew_edge_j);
    stiffness(span_k, span_s) = -(stiffness(span_s, span_k) = skew_edge_k);

    resistance = auxiliary_stiffness * trial_lambda;

    return SUANPAN_SUCCESS;
}

void NodeFacet::update_status(const vec& i_lambda) { trial_lambda += i_lambda; }

void NodeFacet::commit_status() {
    current_lambda = trial_lambda;
    set_multiplier_size(0u);
}

void NodeFacet::clear_status() {
    current_lambda = trial_lambda.zeros();
    set_multiplier_size(0u);
}

void NodeFacet::reset_status() {
    trial_lambda = current_lambda;
    set_multiplier_size(0u);
}
