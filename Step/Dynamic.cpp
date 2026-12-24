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

#include "Dynamic.h"

#include <Converger/AbsIncreDisp.h>
#include <Load/NodalDisplacement.h>
#include <Solver/BFGS.h>
#include <Solver/Integrator/Explicit/Tchamwa.h>
#include <Solver/Integrator/Implicit/LeeNewmark/LeeNewmarkBase.h>
#include <Solver/MPDC.h>
#include <Solver/Newton.h>
#include <Solver/Ramm.h>
#include <algorithm>
#include <limits>

Dynamic::Dynamic(const unsigned T, const double P, const Integrator::Type AT)
    : Step(T, P)
    , analysis_type(AT) {}

int Dynamic::initialize() {
    configure_storage_scheme();

    factory->set_analysis_type(AnalysisType::DYNAMICS);

    const auto t_domain = database.lock();

    if(SUANPAN_SUCCESS != t_domain->restart()) return SUANPAN_FAIL;

    // converger
    if(nullptr == tester) tester = std::make_shared<AbsIncreDisp>();
    tester->set_domain(t_domain);

    // integrator
    if(nullptr == modifier) {
        if(Integrator::Type::Implicit == analysis_type) modifier = std::make_shared<Newmark>();
        else modifier = std::make_shared<Tchamwa>(0, .8);
    }
    else if(Integrator::Type::Implicit == analysis_type) {
        if(Integrator::Type::Implicit != modifier->type()) {
            suanpan_error("An implicit integrator is required.\n");
            return SUANPAN_FAIL;
        }
    }
    else if(Integrator::Type::Implicit == modifier->type()) {
        suanpan_error("An explicit integrator is required.\n");
        return SUANPAN_FAIL;
    }
    modifier->set_domain(t_domain);

    auto has_displacement_load = false;
    for(const auto& I : t_domain->get_load_pool())
        if(I->if_displacement_control() && I->get_start_step() == get_tag()) {
            has_displacement_load = true;
            break;
        }

    if(Integrator::Type::Explicit == analysis_type && has_displacement_load) suanpan_warning("Explicit integrators use acceleration as the base quantity, displacement loads may not work as intended.\n");

    // avoid arc length solver
    if(std::dynamic_pointer_cast<Ramm>(solver)) solver = nullptr;
    // automatically enable displacement controlled solver
    if(nullptr == solver) {
        if(has_displacement_load) solver = std::make_shared<MPDC>();
        else solver = std::make_shared<Newton>();
    }

    if(std::dynamic_pointer_cast<BFGS>(solver) && std::dynamic_pointer_cast<LeeNewmarkBase>(modifier)) {
        suanpan_error("BFGS solver is not supported by Lee's damping model.\n");
        return SUANPAN_FAIL;
    }

    solver->set_converger(tester);
    solver->set_integrator(modifier);

    if(SUANPAN_SUCCESS != tester->initialize()) return SUANPAN_FAIL;
    if(SUANPAN_SUCCESS != modifier->initialize()) return SUANPAN_FAIL;
    if(SUANPAN_SUCCESS != solver->initialize()) return SUANPAN_FAIL;

    return SUANPAN_SUCCESS;
}

/**
 * Warn if the initial acceleration does not satisfy the equation of motion at the beginning
 * of the step. The load and the constraints are sampled at the current time, before the time
 * and the trial state are advanced, and are recomputed by the solver on the first iteration.
 */
int Dynamic::check_initial_condition() {
    auto& G = get_integrator();

    if(!G->initial_condition_sensitive()) return SUANPAN_SUCCESS;

    const auto D = get_domain().lock();
    auto& W = D->get_factory();

    if(const auto analysis_type = W->get_analysis_type(); AnalysisType::DYNAMICS != analysis_type || 0 == W->get_size()) return SUANPAN_SUCCESS;

    if(SUANPAN_SUCCESS != D->process_load(false)) return SUANPAN_FAIL;
    if(SUANPAN_SUCCESS != D->process_constraint(false)) return SUANPAN_FAIL;

    vec residual = W->get_trial_load() - W->get_current_resistance() - W->get_current_damping_force() - W->get_current_nonviscous_force() - W->get_current_inertial_force() - W->get_trial_constraint_resistance();

    const auto& constrained_dof = D->get_constrained_dof();
    for(const auto I : constrained_dof) residual(I) = 0.;

    // the constraint forces of the multiplier method are solved for, only the part of the
    // residual that they cannot balance indicates an inconsistent initial acceleration
    if(const auto multiplier_size = W->get_multiplier_size(); 0 != multiplier_size) {
        const auto& aux_border = W->get_auxiliary_stiffness();

        // dofs removed from the system cannot be balanced by multipliers either
        mat aux_kernel = mat(aux_border.t() * aux_border);
        for(const auto I : constrained_dof) {
            const mat row = mat(aux_border.rows(I, I));
            aux_kernel -= row.t() * row;
        }

        vec aux_lambda;
        if(!solve(aux_lambda, aux_kernel, vec(aux_border.t() * residual))) return SUANPAN_SUCCESS;

        residual -= aux_border * aux_lambda;
        for(const auto I : constrained_dof) residual(I) = 0.;
    }

    const auto scale = std::max({1., norm(W->get_trial_load()), norm(W->get_current_resistance()), norm(W->get_current_damping_force()), norm(W->get_current_nonviscous_force()), norm(W->get_current_inertial_force()), norm(W->get_trial_constraint_resistance())});

    if(const auto ratio = norm(residual) / scale; ratio > std::numeric_limits<float>::epsilon()) suanpan_warning("The initial conditions are not consistent with the equation of motion (relative residual {:.3E}). The response may oscillate and/or be less accurate than the theoretical order of the integrator. Specify a consistent initial acceleration to avoid this.\n", ratio);

    return SUANPAN_SUCCESS;
}

int Dynamic::analyze() {
    auto& S = get_solver();
    auto& G = get_integrator();
    const auto D = get_domain().lock();
    auto& W = get_factory();

    if(SUANPAN_SUCCESS != check_initial_condition()) return SUANPAN_FAIL;

    auto remain_time = get_time_period();
    auto step_time = get_ini_step_size();

    unsigned num_increment = 0, num_converged_step = 0;

    wall_clock t_clock;

    while(true) {
        // check if the target time point is hit
        if(remain_time <= get_min_step_size()) return SUANPAN_SUCCESS;
        // check if the maximum substep number is hit
        if(++num_increment > get_max_substep()) {
            suanpan_warning("The maximum sub-step number {} reached.\n", get_max_substep());
            return SUANPAN_FAIL;
        }
        // update incremental and trial time
        t_clock.tic();
        G->update_incre_time(step_time);
        D->update<Statistics::UpdateStatus>(t_clock);
        if(auto code = S->analyze(); SUANPAN_SUCCESS == code) {
            // success step
            // eat current increment
            set_time_left(remain_time -= W->get_incre_time());
            // commit converged iteration
            t_clock.tic();
            G->stage_and_commit_status();
            D->update<Statistics::UpdateStatus>(t_clock);
            // record response
            t_clock.tic();
            G->record();
            D->update<Statistics::Postprocessing>(t_clock);
            if(G->allow_to_change_time_step()) {
                if(!is_fixed_step_size() && ++num_converged_step > 5) {
                    step_time = std::min(get_max_step_size(), step_time * S->get_step_amplifier());
                    num_converged_step = 0;
                }
                // check if time overflows
                if(step_time > remain_time) step_time = remain_time;
            }
            // some criteria may update the model
            t_clock.tic();
            code = G->process_criterion();
            D->update<Statistics::Postprocessing>(t_clock);
            if(SUANPAN_SUCCESS != code) return code;
        }
        else if(SUANPAN_FAIL == code) {
            // failed step
            // reset to the start of current substep
            t_clock.tic();
            G->reset_status();
            D->update<Statistics::UpdateStatus>(t_clock);
            // check if minimum step size is hit
            if(step_time <= get_min_step_size()) {
                suanpan_error("The minimum step size {:.3E} reached.\n", get_min_step_size());
                return SUANPAN_FAIL;
            }
            // check if fixed step size
            if(is_fixed_step_size() || !G->allow_to_change_time_step()) {
                suanpan_error("Cannot converge with the given step size {:.3E}.\n", step_time);
                return SUANPAN_FAIL;
            }
            // step size is allowed to decrease
            step_time *= .5;
            set_max_substep(num_increment + static_cast<unsigned>(remain_time / step_time) + 1);
            num_converged_step = 0;
        }
        else return SUANPAN_FAIL; // positive codes are from lapack subroutines
    }
}
