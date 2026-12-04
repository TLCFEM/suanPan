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

#include "HSBrick.h"

#include <Toolbox/tensor.h>

double HSBrick::pressure(const vec& stress) { return -tensor::mean<3>(stress); } // p of Eq. (9)

double HSBrick::shear_stress(const vec& stress) { return std::sqrt(1.5) * tensor::stress::norm(tensor::dev(stress)); }

vec HSBrick::shear_normal(const vec& stress, const double q) {
    if(q <= datum::eps) return vec(6, fill::zeros);

    return 1.5 / q * tensor::dev(stress) % tensor::stress::norm_weight;
}

double HSBrick::barotropy(const double p) const { return std::pow(std::max(p / p_ref, 1E-2), exponent); } // Eq. (20)

double HSBrick::update_bricks(const vec& strain, vec& brick, double& gamma_m) const { // Box 1
    if(total_degradation <= datum::eps) return g_0_ref;

    auto omega = 0.;

    for(auto index{0u}; index < brick_count; ++index) {
        const auto offset = 6u * index;
        auto brick_i = brick.subvec(offset, offset + 5u);
        const vec strain_distance = strain - brick_i;
        if(const auto gamma = std::sqrt(1.5) * tensor::strain::norm(tensor::dev(strain_distance)); gamma > std::max(string_length(index), datum::eps)) {
            brick_i += (1. - string_length(index) / gamma) * strain_distance;
            omega += delta_omega(index);
        }
    }

    const auto g_t_ref = std::max((1. - omega) * g_0_ref, g_ur);
    gamma_m = std::min(gamma_m, g_t_ref / g_ur);

    return g_t_ref;
}

HSBrick::HSBrick(const unsigned TAG, const double E_50_REF, const double E_UR_REF, const double POISSON, const double EXPONENT, const double P_REF, const double COHESION, const double PHI, const double PSI, const double GAMMA_0_7, const double G_0_REF, const double R_F, const double ALPHA, const double H_PP, const double PC_0, const unsigned BRICK_COUNT, const double DENSITY)
    : DataHSBrick{.e_50_ref = std::fabs(E_50_REF), .e_ur_ref = std::fabs(E_UR_REF), .poisson = std::fabs(POISSON), .exponent = EXPONENT, .p_ref = std::fabs(P_REF), .cohesion = std::fabs(COHESION), .phi = PHI * datum::pi / 180., .psi = PSI * datum::pi / 180., .gamma_0_7 = std::fabs(GAMMA_0_7), .g_0_ref = std::fabs(G_0_REF), .r_f = std::min(1., std::fabs(R_F)), .alpha = std::max(1E-6, std::fabs(ALPHA)), .h_pp = std::fabs(H_PP), .pc_0 = PC_0 > 0. ? PC_0 : std::fabs(P_REF), .brick_count = std::max(1u, BRICK_COUNT)}
    , Material3D(TAG, DENSITY) {
    const auto degradation_step = total_degradation / static_cast<double>(brick_count);
    delta_omega.set_size(brick_count);
    delta_omega.fill(degradation_step);

    string_length.set_size(brick_count);
    const auto strain_scale = gamma_0_7 / hardin;
    auto stiffness_ratio = 1.;
    for(auto index{0u}; index < brick_count; ++index) {
        stiffness_ratio -= degradation_step;
        string_length(index) = strain_scale * (std::sqrt(1. / std::max(stiffness_ratio + .5 * degradation_step, 1E-12)) - 1.);
    }
}

int HSBrick::initialize(const shared_ptr<DomainBase>&) {
    trial_stiffness = current_stiffness = initial_stiffness = tensor::isotropic_stiffness(e_0_ref, poisson);

    initialize_history(3u + 6u * brick_count);
    if(initial_history(pc_index) <= 0.) initial_history(pc_index) = pc_0;
    if(initial_history(gamma_m_index) <= 0.) initial_history(gamma_m_index) = g_0_ref / g_ur;

    trial_history = current_history = initial_history;

    return SUANPAN_SUCCESS;
}

unique_ptr<Material> HSBrick::unique_copy() { return std::make_unique<HSBrick>(*this); }

double HSBrick::get(const Parameter P) const { return MaterialProperty(e_0_ref, poisson)(P); }

int HSBrick::update_trial_status(const vec& t_strain) {
    incre_strain = (trial_strain = t_strain) - current_strain;

    if(norm(incre_strain) <= datum::eps) return SUANPAN_SUCCESS;

    trial_history = current_history;
    vec brick(&trial_history(brick_index), 6u * brick_count, false, true);
    const auto current_gamma_p = current_history(gamma_p_index);
    const auto current_pc = current_history(pc_index);
    auto gamma_m = current_history(gamma_m_index);

    // one-step brick update, Eq. (21) and Box 1
    const auto g_t_ref = update_bricks(trial_strain, brick, gamma_m);

    // the elastic predictor is linear in the strain increment; barotropy is frozen at the current state
    const auto d_elastic = tensor::isotropic_stiffness((2. + 2. * poisson) * g_t_ref * barotropy(pressure(current_stress)), poisson); // Eqs. (17) and (20)
    trial_stress = current_stress + d_elastic * incre_strain;

    const auto h_i = std::pow(std::max(gamma_m, 1.), 1. + .5 * e_ur_ref / e_50_ref); // Eq. (24)

    const auto trial_p = pressure(trial_stress);
    const auto trial_q = shear_stress(trial_stress);

    // barotropy is frozen at the trial state, as in the semi-implicit scheme of the model
    // Eqs. (17), (18), (20) and (26)
    const auto trial_e_50 = e_50_ref * barotropy(trial_p);
    const auto trial_e_ur = e_ur_ref * barotropy(trial_p);

    const vec volumetric = tensor::unit_tensor2 / 3.;
    const mat norm_weight = diagmat(tensor::stress::norm_weight);
    const mat dev_projector = tensor::unit_deviatoric_tensor4v2();

    constexpr auto sin_limit = .99;

    // the mobilised dilatancy is frozen at the trial state, Eq. (5)
    const auto sin_phi_raw = trial_q > datum::eps ? 3. * trial_q / (6. * (std::max(trial_p, 0.) + apex) + trial_q) : 0.; // Eq. (6)
    const auto sin_phi_mob = std::clamp(sin_phi_raw, 0., sin_phi);
    const auto dilatancy_factor = sin_phi_mob >= sin_phi_cs ? 1. : .25;
    const auto sin_psi_raw = dilatancy_factor * (sin_phi_mob - sin_phi_cs) / (1. - sin_phi_mob * sin_phi_cs); // Eq. (5)
    const auto sin_psi_m = std::clamp(sin_psi_raw, -sin_limit, sin_limit);

    // derivatives of the frozen parameters with respect to the trial strain,
    // needed for the consistent tangent, Eqs. (1), (5) and (20)
    const rowvec pressure_gradient = -volumetric.t() * d_elastic;
    const rowvec shear_gradient = (trial_q > datum::eps ? shear_normal(trial_stress, trial_q) : vec(6, fill::zeros)).t() * d_elastic;
    rowvec e_50_gradient(6, fill::zeros), e_ur_gradient(6, fill::zeros), dilatancy_gradient(6, fill::zeros);
    if(trial_p > 1E-2 * p_ref) {
        e_50_gradient = trial_e_50 * exponent / trial_p * pressure_gradient;
        e_ur_gradient = trial_e_ur * exponent / trial_p * pressure_gradient;
    }
    if(trial_q > datum::eps && trial_p > 0. && sin_phi_raw > 0. && sin_phi_raw < sin_phi && sin_psi_raw > -sin_limit && sin_psi_raw < sin_limit) {
        const auto denominator = 6. * (trial_p + apex) + trial_q;
        const auto denominator_sq = denominator * denominator;
        const auto dsin_phi_dp = -18. * trial_q / denominator_sq;
        const auto dsin_phi_dq = 18. * (trial_p + apex) / denominator_sq;
        const auto dsin_psi_dsin_phi = (1. - sin_phi_cs * sin_phi_cs) / std::pow(1. - sin_phi_mob * sin_phi_cs, 2.);
        dilatancy_gradient = dilatancy_factor * dsin_psi_dsin_phi * (dsin_phi_dp * pressure_gradient + dsin_phi_dq * shear_gradient);
    }

    const auto shear_yield = [&](const vec& sigma, const double gamma_p_value) {
        const auto p = pressure(sigma);
        const auto q = shear_stress(sigma);
        const auto q_a = m_failure * std::max(p + apex, 1E-12 * p_ref) / r_f; // Eqs. (2) and (3)
        const auto denominator = std::max(q_a - q, 1E-10 * (q_a + p_ref));
        return q_a * q / trial_e_50 / denominator - 2. * q / trial_e_ur - gamma_p_value; // Eq. (1)
    };

    const auto cap_yield = [&](const vec& sigma, const double pc_value) {
        const auto p = std::max(pressure(sigma), 0.);
        const auto q = shear_stress(sigma);
        return q * q / alpha_sq + p * p - pc_value * pc_value; // Eq. (9) with r(theta) = 1
    };

    auto active_shear = shear_yield(trial_stress, current_gamma_p) > local_tolerance;
    auto active_cap = trial_p > 0. && cap_yield(trial_stress, current_pc) > local_tolerance * p_ref * p_ref;

    if(!active_shear && !active_cap) {
        trial_stiffness = d_elastic;
        trial_history(gamma_m_index) = gamma_m;
        return SUANPAN_SUCCESS;
    }

    const auto cap_modulus = 2. * h_i * h_pp * std::pow(std::max(current_pc / p_ref, 1E-8), exponent); // Eqs. (14)-(16) and (23)

    auto active_counter = 0u;

    while(true) {
        if(++active_counter > max_active_iteration) return SUANPAN_FAIL;

        constexpr auto shear_row = 8u;
        const auto cap_row = active_shear ? 9u : 8u;
        const auto system_size = 8u + (active_shear ? 1u : 0u) + (active_cap ? 1u : 0u);

        auto stress = trial_stress;
        auto gamma_p = current_gamma_p;
        auto pc = current_pc;
        auto lambda_shear = 0.;
        auto lambda_cap = 0.;

        vec residual_scale(system_size, fill::value(p_ref));
        vec variable_scale(system_size, fill::value(p_ref));
        residual_scale(6) = 1.;
        variable_scale(6) = 1.;
        if(active_shear) {
            residual_scale(shear_row) = 1.;
            variable_scale(shear_row) = 1.;
        }
        if(active_cap) {
            residual_scale(cap_row) = p_ref * p_ref;
            variable_scale(cap_row) = 1.;
        }

        vec residual(system_size), incre(system_size);
        mat jacobian(system_size, system_size);

        const auto assemble = [&] {
            const auto p = pressure(stress);
            const auto p_positive = std::max(p, 0.);
            const auto q = shear_stress(stress);
            const auto shear_tolerance = 1E-12 * p_ref;
            const auto q_normal = q > shear_tolerance ? shear_normal(stress, q) : vec(6, fill::zeros);

            const vec b_shear = q_normal + sin_psi_m * volumetric;                         // Eq. (4)
            const vec b_cap = 2. * q / alpha_sq * q_normal - 2. * p_positive * volumetric; // Eq. (14)

            residual.zeros();
            jacobian.zeros();

            residual.head(6) = stress - trial_stress + d_elastic * (lambda_shear * b_shear + lambda_cap * b_cap);
            residual(6) = gamma_p - current_gamma_p - (active_shear ? h_i * lambda_shear : 0.); // Eq. (22)
            residual(7) = pc - current_pc - (active_cap ? cap_modulus * p_positive * lambda_cap : 0.);

            mat normal_gradient(6, 6, fill::zeros);
            mat q_normal_gradient(6, 6, fill::zeros);
            if(q > shear_tolerance) {
                normal_gradient = 1.5 / q * norm_weight * dev_projector - q_normal * q_normal.t() / q;
                q_normal_gradient = 1.5 * norm_weight * dev_projector - q_normal * q_normal.t();
            }
            else q_normal_gradient = 1.5 * norm_weight * dev_projector;

            mat b_cap_gradient = 2. / alpha_sq * (q_normal * q_normal.t() + q_normal_gradient);
            if(p > 0.) b_cap_gradient += 2. * volumetric * volumetric.t();

            jacobian.submat(0, 0, 5, 5) = eye(6, 6);
            if(active_shear) jacobian.submat(0, 0, 5, 5) += lambda_shear * d_elastic * normal_gradient;
            if(active_cap) jacobian.submat(0, 0, 5, 5) += lambda_cap * d_elastic * b_cap_gradient;
            if(active_shear) jacobian.col(shear_row).rows(0, 5) = d_elastic * b_shear;
            if(active_cap) jacobian.col(cap_row).rows(0, 5) = d_elastic * b_cap;

            jacobian(6, 6) = 1.;
            if(active_shear) jacobian(6, shear_row) = -h_i;

            jacobian(7, 7) = 1.;
            if(active_cap) {
                jacobian(7, cap_row) = -cap_modulus * p_positive;
                if(p > 0.) jacobian.row(7).cols(0, 5) = cap_modulus * lambda_cap * volumetric.t();
            }

            if(active_shear) {
                const auto q_a = m_failure * std::max(p + apex, 1E-12 * p_ref) / r_f; // Eqs. (2) and (3)
                const auto denominator = std::max(q_a - q, 1E-10 * (q_a + p_ref));
                const auto yield_derivative_q = q_a / (trial_e_50 * denominator) + q_a * q / (trial_e_50 * denominator * denominator) - 2. / trial_e_ur;
                const auto yield_derivative_p = -m_failure / r_f * q * q / (trial_e_50 * denominator * denominator);
                residual(shear_row) = q_a * q / (trial_e_50 * denominator) - 2. * q / trial_e_ur - gamma_p;
                jacobian.row(shear_row).cols(0, 5) = yield_derivative_q * q_normal.t() - yield_derivative_p * volumetric.t();
                jacobian(shear_row, 6) = -1.;
            }

            if(active_cap) {
                residual(cap_row) = q * q / alpha_sq + p_positive * p_positive - pc * pc;
                jacobian.row(cap_row).cols(0, 5) = 2. * q / alpha_sq * q_normal.t() - 2. * p_positive * volumetric.t();
                jacobian(cap_row, 7) = -2. * pc;
            }
        };

        auto counter = 0u;
        while(true) {
            if(++counter > max_iteration) return SUANPAN_FAIL;

            assemble();

            if(norm(residual / residual_scale) < local_tolerance) break;

            if(!solve(incre, diagmat(1. / residual_scale) * jacobian * diagmat(variable_scale), -residual / residual_scale, solve_opts::equilibrate)) return SUANPAN_FAIL;

            stress += variable_scale.head(6) % incre.head(6);
            gamma_p += variable_scale(6) * incre(6);
            pc += variable_scale(7) * incre(7);
            if(active_shear) lambda_shear += variable_scale(shear_row) * incre(shear_row);
            if(active_cap) lambda_cap += variable_scale(cap_row) * incre(cap_row);

            if(norm(incre) < local_tolerance) break;
        }

        assemble();

        if(active_shear && lambda_shear < -local_tolerance) {
            active_shear = false;
            continue;
        }
        if(active_cap && lambda_cap < -local_tolerance) {
            active_cap = false;
            continue;
        }

        const auto final_p = pressure(stress);
        if(!active_shear && shear_yield(stress, gamma_p) > local_tolerance) {
            active_shear = true;
            continue;
        }
        if(!active_cap && final_p > 0. && cap_yield(stress, pc) > local_tolerance * p_ref * p_ref) {
            active_cap = true;
            continue;
        }

        trial_stress = stress;
        trial_history(gamma_p_index) = gamma_p;
        trial_history(pc_index) = pc;

        mat tangent_rhs(system_size, 6, fill::zeros);
        tangent_rhs.rows(0, 5) = d_elastic;

        if(active_shear) {
            const auto q_final = shear_stress(stress);
            const auto q_a_final = m_failure * std::max(final_p + apex, 1E-12 * p_ref) / r_f;
            const auto denominator_final = std::max(q_a_final - q_final, 1E-10 * (q_a_final + p_ref));

            tangent_rhs.rows(0, 5) -= d_elastic * (lambda_shear * volumetric * dilatancy_gradient);
            tangent_rhs.row(shear_row) = -(-q_a_final * q_final / (trial_e_50 * trial_e_50 * denominator_final) * e_50_gradient + 2. * q_final / (trial_e_ur * trial_e_ur) * e_ur_gradient);
        }

        mat tangent;
        if(!solve(tangent, jacobian, tangent_rhs, solve_opts::equilibrate)) return SUANPAN_FAIL;

        trial_stiffness = tangent.rows(0, 5);
        trial_history(gamma_m_index) = gamma_m;

        return SUANPAN_SUCCESS;
    }
}

void HSBrick::print() { suanpan_info("A HS-Brick model for soils.\n"); }
