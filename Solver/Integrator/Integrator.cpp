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

#include "Integrator.h"

#include <Domain/DomainBase.h>
#include <Domain/Factory.hpp>
#include <algorithm>

int Integrator::process_load_impl(const bool full) {
    const auto D = database.lock();

    const auto code = D->process_load(full);

    if(full) D->assemble_load_stiffness(load_scaling_factor());

    return code;
}

int Integrator::process_constraint_impl(const bool full) {
    const auto D = database.lock();
    auto& W = D->get_factory();

    const auto code = D->process_constraint(full);

    check_initial_condition();

    W->set_sushi(W->get_sushi() + W->get_trial_constraint_resistance());

    // some constraints may have stiffness
    if(full) D->assemble_constraint_stiffness();

    return code;
}

/**
 * Indicate whether the integrator has a corrector.
 * Some time integration methods adopt predictor-corrector type scheme.
 * The final committed state is different from the one used in computation.
 * Override this method to indicate whether the integrator has a corrector.
 * If it returns `true`, the `correct_trial_status()` method will be called
 * thus has to be implemented.
 */
bool Integrator::has_corrector() const { return false; }

/**
 * Correct the trial status.
 * This method is called when the integrator has a corrector.
 * It is used to correct the trial status after the computation.
 * The default implementation does nothing and returns success.
 * Override this method to implement the corrector.
 */
int Integrator::correct_trial_status() { return SUANPAN_SUCCESS; }

Integrator::Integrator(const unsigned T)
    : UniqueTag(T) {}

void Integrator::set_domain(const std::weak_ptr<DomainBase>& D) {
    if(database.lock() != D.lock()) database = D;
}

shared_ptr<DomainBase> Integrator::get_domain() const { return database.lock(); }

int Integrator::initialize() {
    if(nullptr != database.lock()) return SUANPAN_SUCCESS;

    suanpan_error("A valid domain is required.\n");
    return SUANPAN_FAIL;
}

/**
 * Sample the external load at the beginning of a dynamic step.
 * Integrators that are sensitive to the initial acceleration use it as the
 * starting point of the recurrence, so it must satisfy the equation of motion
 * at the beginning of the step. An inconsistent initial acceleration introduces
 * an error that does not vanish with mesh refinement and reduces the convergence
 * order of the method. Since the acceleration is often left as zero, a warning is
 * emitted instead of silently modifying user input.
 *
 * The solver samples the load at the end of the first substep, whereas the
 * initial equilibrium requires the load at the beginning of the step. The load
 * is therefore sampled here and stored; the residual is checked once the solver
 * has processed the constraints for the first substep, so no evaluation is
 * performed twice.
 */
int Integrator::prepare_initial_condition() {
    initial_condition_pending = false;

    if(!ic_sensitive()) return SUANPAN_SUCCESS;

    const auto D = database.lock();
    if(nullptr == D) return SUANPAN_SUCCESS;

    auto& W = D->get_factory();
    if(AnalysisType::DYNAMICS != W->get_analysis_type() || 0 == W->get_size()) return SUANPAN_SUCCESS;

    if(SUANPAN_SUCCESS != process_load_resistance()) return SUANPAN_FAIL;

    initial_load = W->get_trial_load();
    initial_condition_pending = true;

    return SUANPAN_SUCCESS;
}

/**
 * Check the consistency of the initial conditions.
 * This is called once per dynamic step, when the solver processes the
 * constraints for the first substep. At that moment, the trial displacement
 * still equals the committed one, so the committed resistance vectors together
 * with the sampled load describe the initial state. The constraints, including
 * the ones implemented by the multiplier method, have already been processed.
 */
void Integrator::check_initial_condition() {
    if(!initial_condition_pending) return;
    initial_condition_pending = false;

    const auto D = database.lock();
    if(nullptr == D) return;

    auto& W = D->get_factory();

    // the constraint forces of the multiplier method are part of the unknowns,
    // the initial equilibrium cannot be checked without solving for them
    if(0 != W->get_multiplier_size()) return;

    // the free dofs must satisfy the equation of motion at the beginning of the step
    vec residual = initial_load - W->get_current_resistance() - W->get_current_damping_force() - W->get_current_nonviscous_force() - W->get_current_inertial_force() - W->get_trial_constraint_resistance();
    for(const auto I : D->get_constrained_dof()) residual(I) = 0.;

    // a relative measure is used so that the check is independent of the magnitude of the problem
    const auto scale = std::max({1., norm(initial_load), norm(W->get_current_resistance()), norm(W->get_current_damping_force()), norm(W->get_current_nonviscous_force()), norm(W->get_current_inertial_force()), norm(W->get_trial_constraint_resistance())});

    if(const auto ratio = norm(residual) / scale; ratio > 1E-8) suanpan_warning("The initial conditions are not consistent with the equation of motion (relative residual {:.3E}). The response may oscillate and/or be less accurate than the theoretical order of the integrator. Specify a consistent initial acceleration to avoid this.\n", ratio);
}

void Integrator::set_time_step_switch(const bool T) { time_step_switch = T; }

/**
 * Some time integration methods (multistep methods) require
 * time step to be constant (for at least some consecutive steps).
 * Call this method in solvers to determine whether it is allowed to change time step.
 */
bool Integrator::allow_to_change_time_step() const { return time_step_switch; }

void Integrator::set_matrix_assembled_switch() { matrix_assembled_switch = true; }

bool Integrator::matrix_is_assembled() const { return matrix_assembled_switch; }

/**
 * Indicate whether the matrix is independent of time, that is, the system does not change with time.
 * This helps to determine whether the matrix needs to be reassembled.
 * For single-step methods, it is typically true.
 * For multistep methods, it is typically false.
 */
bool Integrator::time_independent_matrix() const { return true; }

int Integrator::process_load() { return process_load_impl(true); }

/**
 * The main task of this method is to apply constraints (of various forms implemented in various methods).
 * Combinations of different types need to be considered: 1) homogeneous, 2) inhomogeneous, 3) linear, 4) nonlinear.
 * Combinations of different methods need to be considered: 1) penalty, 2) multiplier.
 * On exit, the global stiffness matrix should be updated, the global residual vector should be updated.
 */
int Integrator::process_constraint() { return process_constraint_impl(true); }

int Integrator::process_criterion() const { return database.lock()->process_criterion(); }

int Integrator::process_modifier() const { return database.lock()->process_modifier(); }

int Integrator::process_load_resistance() { return process_load_impl(false); }

/**
 * This method is similar to process_constraint(), but it only updates the global residual vector.
 * The global stiffness matrix is not touched as in some solving schemes,
 * the global stiffness matrix is only assembled and factorised once at the beginning.
 * Subsequent iterations do not assemble the global stiffness matrix again and reuse the factorised matrix.
 * In this case, the factorised matrix cannot be modified.
 */
int Integrator::process_constraint_resistance() { return process_constraint_impl(false); }

void Integrator::record() const { database.lock()->record(); }

void Integrator::assemble_resistance_vectors() const {
    const auto D = database.lock();

    suanpan::parallel_invoke(
        [&] { D->assemble_resistance(); },
        [&] { D->assemble_damping_force(); },
        [&] { D->assemble_nonviscous_force(); },
        [&] { D->assemble_inertial_force(); }
    );
}

void Integrator::assemble_resistance() {
    const auto D = database.lock();
    auto& W = D->get_factory();
    D->assemble_resistance();
    W->set_sushi(W->get_trial_resistance());
}

/**
 * Assemble global matrices such as stiffness, mass, damping and geometry matrices.
 * This method should come with the companion method `assemble_effective_matrix()`.
 */
void Integrator::assemble_matrix() {
    const auto D = database.lock();
    suanpan::parallel_invoke(
        [&] { D->assemble_trial_stiffness(); },
        [&] { D->assemble_trial_geometry(); }
    );
}

/**
 * Assemble the global effective matrix A in AX=B.
 * For FEM applications, it is often a linear combination of stiffness, mass, damping and geometry matrices.
 */
void Integrator::assemble_effective_matrix() {
    if(auto& W = database.lock()->get_factory(); W->is_nlgeom()) W->get_stiffness() += W->get_geometry();
}

/**
 * Assemble the global residual vector.
 * If displacement-controlled, apart from the global resistance and external load vectors, the reference load vector shall also be considered.
 */
vec Integrator::get_residual(const bool disp_ctrl) {
    const auto D = database.lock();
    auto& W = D->get_factory();

    vec residual = W->get_trial_load() - W->get_sushi();
    if(disp_ctrl) residual += W->get_reference_load() * W->get_trial_load_factor();
    for(const auto I : D->get_constrained_dof()) residual(I) = 0.;

    return residual;
}

/**
 * Assemble the global residual vector due to nonlinear constraints implemented via the multiplier method.
 */
vec Integrator::get_auxiliary_residual() const {
    auto& W = get_domain()->get_factory();

    return W->get_auxiliary_load() - W->get_auxiliary_resistance();
}

sp_mat Integrator::get_reference_load() { return database.lock()->get_factory()->get_reference_load(); }

const vec& Integrator::get_trial_displacement() const { return database.lock()->get_factory()->get_trial_displacement(); }

void Integrator::update_load() const { database.lock()->update_load(); }

void Integrator::update_constraint() const { database.lock()->update_constraint(); }

void Integrator::update_trial_load_factor(const double lambda) const { update_trial_load_factor(vec{lambda}); }

void Integrator::update_trial_load_factor(const vec& lambda) const {
    auto& W = get_domain()->get_factory();
    W->update_trial_load_factor_by(lambda);
}

void Integrator::update_from_ninja() {
    auto& W = get_domain()->get_factory();
    W->update_trial_displacement_by(W->get_ninja());
}

void Integrator::update_trial_time(const double T) {
    auto& W = get_domain()->get_factory();
    W->update_trial_time(T);
    update_parameter(W->get_incre_time());
}

void Integrator::update_incre_time(const double T) {
    auto& W = get_domain()->get_factory();
    W->update_incre_time(T);
    update_parameter(W->get_incre_time());
}

int Integrator::update_trial_status(const bool detect_trivial) {
    const auto D = get_domain();
    auto& W = D->get_factory();

    return detect_trivial && suanpan::approx_equal(norm(W->get_incre_displacement()), 0.) ? SUANPAN_SUCCESS : D->update_trial_status();
}

/**
 * When a new displacement increment is computed, it is added to global displacement vector.
 * At this moment, nodal and elemental quantities are all computed from the previous displacement
 * vector, directly committing the new results causes out-of-sync issue.
 * Some algorithms use predictor-corrector type scheme, which means the converged quantities are
 * different from the committed quantities.
 * This method is in charge of syncing quantities between global and local quantities by updating
 * nodal/elemental quantities using the committed quantities.
 */
int Integrator::sync_status(const bool only_correct) {
    auto handle_force = [&] {
        if(SUANPAN_SUCCESS != process_modifier()) return SUANPAN_FAIL;

        assemble_resistance();

        return SUANPAN_SUCCESS;
    };

    // only perform corrector if defined
    if(only_correct) {
        if(!has_corrector()) return SUANPAN_SUCCESS;

        if(SUANPAN_SUCCESS != correct_trial_status()) return SUANPAN_FAIL;

        return handle_force();
    }

    // perform corrector/predictor depending on the algorithm
    if(SUANPAN_SUCCESS != (has_corrector() ? correct_trial_status() : update_trial_status(true))) return SUANPAN_FAIL;

    return handle_force();
}

/**
 * Some algorithms solve a system which differs from the original one.
 * The size of the problem changes thus the computed increment contains additional internal
 * quantities. This method updates internal quantities stored in those integrators.
 */
int Integrator::update_internal(const mat&) { return SUANPAN_SUCCESS; }

mat Integrator::solve(const mat& B) {
    mat X;
    if(solve(X, B) != SUANPAN_SUCCESS) X.reset();
    return X;
}

mat Integrator::solve(const sp_mat& B) {
    mat X;
    if(solve(X, B) != SUANPAN_SUCCESS) X.reset();
    return X;
}

mat Integrator::solve(mat&& B) {
    mat X;
    if(solve(X, std::move(B)) != SUANPAN_SUCCESS) X.reset();
    return X;
}

mat Integrator::solve(sp_mat&& B) {
    mat X;
    if(solve(X, std::move(B)) != SUANPAN_SUCCESS) X.reset();
    return X;
}

int Integrator::solve(mat& X, const mat& B) { return database.lock()->get_factory()->get_stiffness()->solve(X, B); }

int Integrator::solve(mat& X, const sp_mat& B) { return database.lock()->get_factory()->get_stiffness()->solve(X, B); }

int Integrator::solve(mat& X, mat&& B) { return database.lock()->get_factory()->get_stiffness()->solve(X, std::move(B)); }

int Integrator::solve(mat& X, sp_mat&& B) { return database.lock()->get_factory()->get_stiffness()->solve(X, std::move(B)); }

/**
 * Avoid machine error accumulation.
 * The penalty method can apply homogeneous constraints approximately.
 * The corresponding DoF shall be set to zero after solving the system.
 */
void Integrator::erase_machine_error(vec& ninja) const {
    const auto D = get_domain();
    auto& W = D->get_factory();

    D->erase_machine_error(ninja);
    W->modify_ninja() = ninja.head(W->get_size());
}

void Integrator::stage_and_commit_status() {
    stage_status();
    commit_status();
}

void Integrator::stage_status() const { database.lock()->stage_status(); }

void Integrator::commit_status() { database.lock()->commit_status(); }

void Integrator::clear_status() {
    matrix_assembled_switch = false;
    database.lock()->clear_status();
}

void Integrator::reset_status() { database.lock()->reset_status(); }

/**
 * When time step changes, some parameters may need to be updated.
 */
void Integrator::update_parameter(double) {}

/**
 * When external loads are applied, they can be applied in forms of displacement/velocity/acceleration.
 * The time integration methods, by default, form effective stiffness matrices in displacement domain.
 * That is, in AX=B, A is the effective stiffness matrix and X is the displacement increment.
 * Thus, loads in velocity/acceleration must be converted to displacement.
 * This cannot be done arbitrarily due to compatibility issues.
 * This method takes velocity increment and converts it to TOTAL displacement.
 */
vec Integrator::from_incre_velocity(const vec&, const uvec& encoding) { return zeros(encoding.n_elem); }

/**
 * When external loads are applied, they can be applied in forms of displacement/velocity/acceleration.
 * The time integration methods, by default, form effective stiffness matrices in displacement domain.
 * That is, in AX=B, A is the effective stiffness matrix and X is the displacement increment.
 * Thus, loads in velocity/acceleration must be converted to displacement.
 * This cannot be done arbitrarily due to compatibility issues.
 * This method takes acceleration increment and converts it to TOTAL displacement.
 */
vec Integrator::from_incre_acceleration(const vec&, const uvec& encoding) { return zeros(encoding.n_elem); }

vec Integrator::from_total_velocity(const vec& total_velocity, const uvec& encoding) {
    auto& W = get_domain()->get_factory();

    if(AnalysisType::DYNAMICS != W->get_analysis_type()) return zeros(encoding.n_elem);

    return from_incre_velocity(total_velocity - W->get_current_velocity()(encoding), encoding);
}

vec Integrator::from_total_acceleration(const vec& total_acceleration, const uvec& encoding) {
    auto& W = get_domain()->get_factory();

    if(AnalysisType::DYNAMICS != W->get_analysis_type()) return zeros(encoding.n_elem);

    return from_incre_acceleration(total_acceleration - W->get_current_acceleration()(encoding), encoding);
}

/**
 * A simplified version similar to `from_incre_velocity(const vec&, const uvec&)`.
 * It assumes all DoFs share the same magnitude.
 */
vec Integrator::from_incre_velocity(const double magnitude, const uvec& encoding) { return from_incre_velocity(vec(encoding.n_elem, fill::value(magnitude)), encoding); }

/**
 * A simplified version similar to `from_incre_acceleration(const vec&, const uvec&)`.
 * It assumes all DoFs share the same magnitude.
 */
vec Integrator::from_incre_acceleration(const double magnitude, const uvec& encoding) { return from_incre_acceleration(vec(encoding.n_elem, fill::value(magnitude)), encoding); }

vec Integrator::from_total_velocity(const double magnitude, const uvec& encoding) { return from_total_velocity(vec(encoding.n_elem, fill::value(magnitude)), encoding); }

vec Integrator::from_total_acceleration(const double magnitude, const uvec& encoding) { return from_total_acceleration(vec(encoding.n_elem, fill::value(magnitude)), encoding); }

void ImplicitIntegrator::assemble_matrix() {
    const auto D = get_domain();

    suanpan::parallel_invoke(
        [&] { D->assemble_trial_stiffness(); },
        [&] { D->assemble_trial_geometry(); },
        [&] { D->assemble_trial_damping(); },
        [&] { D->assemble_trial_nonviscous(); },
        [&] { D->assemble_trial_mass(); }
    );
}

void ExplicitIntegrator::assemble_resistance() {
    const auto D = get_domain();
    auto& W = D->get_factory();

    assemble_resistance_vectors();

    W->set_sushi(W->get_trial_resistance() + W->get_trial_damping_force() + W->get_trial_nonviscous_force() + W->get_trial_inertial_force());
}

void ExplicitIntegrator::assemble_matrix() { get_domain()->assemble_trial_mass(); }

void ExplicitIntegrator::assemble_effective_matrix() {}

const vec& ExplicitIntegrator::get_trial_displacement() const { return get_domain()->get_factory()->get_trial_acceleration(); }

void ExplicitIntegrator::update_from_ninja() {
    const auto& W = get_domain()->get_factory();
    W->update_trial_acceleration_by(W->get_ninja());
}

int ExplicitIntegrator::solve(mat& X, const mat& B) { return get_domain()->get_factory()->get_mass()->solve(X, B); }

int ExplicitIntegrator::solve(mat& X, const sp_mat& B) { return get_domain()->get_factory()->get_mass()->solve(X, B); }

int ExplicitIntegrator::solve(mat& X, mat&& B) { return get_domain()->get_factory()->get_mass()->solve(X, std::move(B)); }

int ExplicitIntegrator::solve(mat& X, sp_mat&& B) { return get_domain()->get_factory()->get_mass()->solve(X, std::move(B)); }

vec ExplicitIntegrator::from_incre_velocity(const vec&, const uvec&) { throw std::invalid_argument("support velocity cannot be used with explicit integrator"); }

vec ExplicitIntegrator::from_incre_acceleration(const vec& incre_acceleration, const uvec& encoding) { return get_domain()->get_factory()->get_current_acceleration()(encoding) + incre_acceleration; }

vec ExplicitIntegrator::from_total_acceleration(const vec& total_acceleration, const uvec&) { return total_acceleration; }
