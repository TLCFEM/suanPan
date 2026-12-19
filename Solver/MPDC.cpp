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

#include "MPDC.h"

#include <Converger/Converger.h>
#include <Domain/DomainBase.h>
#include <Domain/Factory.hpp>
#include <Solver/Integrator/Integrator.h>

MPDC::MPDC(const unsigned T)
    : Solver(T) {}

int MPDC::analyze() {
    auto& C = get_converger();
    auto& G = get_integrator();
    const auto D = G->get_domain();
    auto& W = D->get_factory();

    suanpan_highlight(">> Current Analysis Time: {:.5f}.\n", W->get_trial_time());

    const auto max_iteration = C->get_max_iteration();

    vec samurai;

    // get column index for each nonzero dof
    // uvec load_ref_idx = find(load_ref);
    // for(auto I = 0; I < load_ref_idx.n_elem; ++I) load_ref_idx(I) -= I * load_ref.n_rows;

    const auto idx = to_uvec(W->get_reference_dof());

    if(idx.empty()) {
        suanpan_error("Displacement controlled algorithm is activated but no valid displacement load is applied.\n");
        return SUANPAN_FAIL;
    }

    mat disp_a;

    wall_clock t_clock;

    // iteration counter
    auto counter = 0u;

    while(true) {
        set_step_amplifier(sqrt(max_iteration / (counter + 1.)));

        // update for nodes and elements
        t_clock.tic();
        if(SUANPAN_SUCCESS != G->update_trial_status(false)) return SUANPAN_FAIL;
        // process modifiers
        if(SUANPAN_SUCCESS != G->process_modifier()) return SUANPAN_FAIL;
        D->update<Statistics::UpdateStatus>(t_clock);
        // assemble resistance
        t_clock.tic();
        G->assemble_resistance();
        D->update<Statistics::Assembly>(t_clock);

        if(constant_matrix()) {
            // some loads may have resistance
            t_clock.tic();
            if(SUANPAN_SUCCESS != G->process_load_resistance()) return SUANPAN_FAIL;
            // some constraints may have resistance
            if(SUANPAN_SUCCESS != G->process_constraint_resistance()) return SUANPAN_FAIL;
            D->update<Statistics::ProcessConstraint>(t_clock);
        }
        else {
            // assemble stiffness
            t_clock.tic();
            G->assemble_matrix();
            D->update<Statistics::Assembly>(t_clock);
            // process loads
            t_clock.tic();
            if(SUANPAN_SUCCESS != G->process_load()) return SUANPAN_FAIL;
            // process constraints
            if(SUANPAN_SUCCESS != G->process_constraint()) return SUANPAN_FAIL;
            D->update<Statistics::ProcessConstraint>(t_clock);

            // indicate the global matrix has been assembled
            t_clock.tic();
            G->assemble_effective_matrix();
            G->set_matrix_assembled_switch();
            D->update<Statistics::Assembly>(t_clock);
        }

        t_clock.tic();

        // solve ninja
        if(SUANPAN_SUCCESS != G->solve(samurai, G->get_displacement_residual())) return SUANPAN_FAIL;
        // solve reference displacement
        if(SUANPAN_SUCCESS != G->solve(disp_a, G->get_reference_load())) return SUANPAN_FAIL;

        if(const auto n_size = W->get_size(); 0 != W->get_multiplier_size()) {
            auto& aux_lambda = W->modify_auxiliary_lambda();
            auto& aux_border = W->get_auxiliary_stiffness();
            mat aux_right, aux_kernel;
            if(SUANPAN_SUCCESS != G->solve(aux_right, aux_border)) return SUANPAN_FAIL;
            if(!solve(aux_lambda, aux_kernel = aux_border.t() * aux_right.head_rows(n_size), aux_border.t() * samurai.head(n_size) - G->get_auxiliary_residual())) return SUANPAN_FAIL;
            samurai -= aux_right * aux_lambda;
            disp_a -= aux_right * solve(aux_kernel, aux_border.t() * disp_a.head_rows(n_size));
        }

        const vec incre_lambda = solve(disp_a.rows(idx), W->get_trial_settlement()(idx) - G->get_trial_displacement()(idx) - samurai.rows(idx));

        samurai += disp_a * incre_lambda;

        D->update<Statistics::SolveSystem>(t_clock);

        t_clock.tic();
        // avoid machine error accumulation
        G->erase_machine_error(samurai);

        // exit if converged
        const auto converged = C->is_converged(counter);
        D->update<Statistics::SolveSystem>(t_clock);

        if(converged) {
            t_clock.tic();
            const auto code = G->sync_status(true);
            D->update<Statistics::UpdateStatus>(t_clock);
            return code;
        }
        // exit if maximum iteration is hit
        if(++counter > max_iteration) return SUANPAN_FAIL;

        t_clock.tic();
        // update internal variable
        G->update_internal(samurai);
        // update trial load factor
        G->update_trial_load_factor(incre_lambda);
        // update trial displacement
        G->update_from_ninja();
        // for tracking
        G->update_load();
        // for tracking
        G->update_constraint();
        D->update<Statistics::UpdateStatus>(t_clock);

        if(D->get_attribute(DomainBase::ModalAttribute::LinearSystem)) {
            t_clock.tic();
            const auto code = G->sync_status(false);
            D->update<Statistics::UpdateStatus>(t_clock);
            return code;
        }
    }
}
