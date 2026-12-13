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

#include "PM4Sand.h"

#include <Toolbox/tensor.h>

namespace {
    // convert a Voigt stress tensor to a 3x3 matrix, shear components are tensor components
    mat to_matrix(const vec& stress) {
        mat matrix(3, 3, fill::zeros);
        matrix(0, 0) = stress(0);
        matrix(1, 1) = stress(1);
        matrix(2, 2) = stress(2);
        matrix(0, 1) = matrix(1, 0) = stress(3);
        matrix(1, 2) = matrix(2, 1) = stress(4);
        matrix(0, 2) = matrix(2, 0) = stress(5);
        return matrix;
    }

    // m for triaxial compression from the critical state friction angle in degree
    double triaxial_m(const double phi) { return 6. * std::sin(phi * datum::pi / 180.) / (3. - std::sin(phi * datum::pi / 180.)); }

    double stress_norm(const vec& stress) { return suanpan::tensor::stress::norm(stress); }

    double contract(const vec& a, const vec& b) { return suanpan::tensor::stress::double_contraction(a, b); }

    // smooth substitutes for the non-differentiable primitives used by the model
    double smooth_max(const double a, const double b, const double eps) { return .5 * (a + b + std::sqrt((a - b) * (a - b) + eps * eps)); }

    double positive(const double x, const double eps) { return smooth_max(x, 0., eps); }

    double smooth_min(const double a, const double b, const double eps) { return .5 * (a + b - std::sqrt((a - b) * (a - b) + eps * eps)); }

    // 0 for x < 0 and x for x > 0, blended over |x| < eps
    double negative_part(const double x, const double eps) { return .5 * (x - std::sqrt(x * x + eps * eps)); }
} // namespace

const mat PM4Sand::unit_dev_tensor = suanpan::tensor::unit_deviatoric_tensor4();

PM4Sand::PM4Sand(const unsigned tag, const double g0, const double nu, const double dr, const double hpo, const double pa, const double emax, const double emin, const double nb, const double nd, const double ado, const double zmax, const double cz, const double phi, const double m, const double ho, const double rho)
    : DataPM4Sand{
          .shear_modulus = std::fabs(g0),
          .poissons_ratio = std::min(.49, std::fabs(nu)),
          .relative_density = std::clamp(std::fabs(dr), .01, .99),
          .contraction_rate = std::fabs(hpo),
          .atmospheric_pressure = std::fabs(pa),
          .void_ratio_max = std::fabs(emax),
          .void_ratio_min = std::fabs(emin),
          .n_b = std::fabs(nb),
          .n_d = std::fabs(nd),
          .dilatancy_coefficient = std::fabs(ado),
          .fabric_limit = std::fabs(zmax),
          .fabric_rate = std::fabs(cz),
          .critical_friction_angle = std::fabs(phi),
          .yield_ratio = std::fabs(m),
          .plastic_modulus_ratio = std::fabs(ho),
      }
    , Material3D(tag, rho) {}

double PM4Sand::compute_g(const double cos_three_theta) const {
    // Lode angle dependence, Loukidis and Salgado (2009), n_s = 1
    const auto m_tc = triaxial_m(critical_friction_angle);
    const auto c = std::max(.64, .91 - .15 * m_tc);
    return 2. * c / ((1. + c) - (1. - c) * cos_three_theta);
}

int PM4Sand::initialize(const shared_ptr<DomainBase>&) {
    // reference elastic stiffness evaluated at the atmospheric pressure
    const auto reference_shear = shear_modulus * atmospheric_pressure;
    trial_stiffness = current_stiffness = initial_stiffness = suanpan::tensor::isotropic_stiffness(reference_shear * (2. + 2. * poissons_ratio), poissons_ratio);

    initialize_history(history_size);
    initial_history.zeros();
    trial_history.zeros();
    current_history.zeros();

    return SUANPAN_SUCCESS;
}

unique_ptr<Material> PM4Sand::unique_copy() { return std::make_unique<PM4Sand>(*this); }

double PM4Sand::get(const Parameter param) const { return MaterialProperty(shear_modulus * atmospheric_pressure * (2. + 2. * poissons_ratio), poissons_ratio)(param); }

int PM4Sand::update_trial_status(const vec& t_strain) {
    incre_strain = (trial_strain = t_strain) - current_strain;

    if(arma::norm(incre_strain) <= datum::eps) return SUANPAN_SUCCESS;

    // ------------------------------------------------------------------ setup
    const auto p_atm = atmospheric_pressure;
    const auto m_param = yield_ratio;
    const auto m_cs = triaxial_m(critical_friction_angle);

    const auto e0 = void_ratio_max - relative_density * (void_ratio_max - void_ratio_min);

    const auto current_p = suanpan::tensor::mean<3>(current_stress);
    const auto current_s = suanpan::tensor::dev(current_stress);

    const auto initialized = current_history(offset_initialized) > .5;

    // PM4Sand is formulated for p >= p_min; the same bound is used for every
    // pressure-dependent term so that the response stays smooth as p -> 0
    const auto p_low = std::max(1E-8, .005 * p_atm);

    const auto p_ratio0 = std::abs(current_p) < p_low ? -p_low : current_p;
    const vec alpha_init = current_s / p_ratio0;

    const vec current_alpha = initialized ? vec(current_history.memptr() + offset_alpha, 6, false, true) : alpha_init;
    const vec current_fabric = initialized ? vec(current_history.memptr() + offset_fabric, 6, false, true) : vec(6, fill::zeros);
    const vec current_alpha_in = initialized ? vec(current_history.memptr() + offset_alpha_in, 6, false, true) : alpha_init;

    const auto current_fabric_cum = initialized ? current_history(offset_fabric_cum) : 0.;
    const auto current_fabric_peak = initialized ? current_history(offset_fabric_peak) : 0.;

    const auto h0 = std::max(.3, plastic_modulus_ratio);
    const auto c_gamma1 = h0 / 200.;

    // the very first call starts every history term from the current stress ratio
    const auto initialize_history = [&](vec& history) {
        if(initialized) return;
        history.subvec(offset_alpha, offset_alpha + 5) = alpha_init;
        history.subvec(offset_alpha_in, offset_alpha_in + 5) = alpha_init;
        history(offset_initialized) = 1.;
    };

    // elastic shear modulus, shared by the residual and the tangents
    const auto shear_modulus_at = [&](const double p_abs, const double m_cur, const double m_b) {
        const auto capped = smooth_min(m_cur / std::max(1E-8, m_b), 1., .1);
        const auto stress_ratio_factor = std::pow(positive(1. - .5 * capped, .01), 4.);
        const auto degradation = 1. / std::sqrt(1. + 3. * current_fabric_cum / (current_fabric_cum + fabric_limit));
        return std::max(1E-6 * p_atm, shear_modulus * p_atm * std::sqrt(p_abs / p_atm) * stress_ratio_factor * degradation);
    };

    // void ratio, state index and surface slopes, shared by the residual and the history update
    const auto compute_void_ratio = [&](const vec& eps) {
        const auto raw = e0 + (1. + e0) * suanpan::tensor::trace<3>(current_strain + eps);
        const auto mid = .5 * (void_ratio_min + void_ratio_max), half = .5 * (void_ratio_max - void_ratio_min);
        return mid + half * std::tanh((raw - mid) / half);
    };

    const auto compute_xi = [&](const double p_abs, const vec& eps) {
        const auto rel_density = (void_ratio_max - compute_void_ratio(eps)) / (void_ratio_max - void_ratio_min);
        return rel_density - r_bolt / smooth_max(q_bolt - std::log(100. * p_abs / p_atm), .1, .1);
    };

    // the dense/loose branches are blended instead of switched
    const auto compute_m_b = [&](const double g, const double xi) { return g * m_cs * std::exp(.25 * n_b * xi + .75 * n_b * positive(xi, .05)); };
    const auto compute_m_d = [&](const double g, const double xi) { return g * m_cs * std::exp(n_d * xi + 3. * n_d * negative_part(xi, .05)); };

    const auto compute_lode_cosine = [&](const vec& normal) {
        const auto matrix = to_matrix(normal);
        return std::clamp(std::sqrt(6.) * arma::trace(matrix * matrix * matrix), -1., 1.);
    };

    // ------------------------------------------------------------------ local residual
    // unknowns: p, s (6), alpha (6), gamma
    const auto residual = [&](const vec& state, const vec& eps) {
        vec res(14, fill::zeros);

        const auto p = state(0);
        const vec s = state.subvec(1, 6);
        const vec alpha = state.subvec(7, 12);
        const auto gamma = state(13);

        const auto incre_ev = suanpan::tensor::trace<3>(eps);
        const vec incre_ed = unit_dev_tensor * eps;

        // the pressure and the stress ratio are evaluated at the regularised pressure
        const auto p_abs = smooth_max(-p, p_low, p_low);
        const vec r = s / p_abs;
        const auto m_cur = std::sqrt(1.5 * contract(r, r));

        const auto xi = compute_xi(p_abs, eps);

        // yield normal
        vec eta = s + p * alpha;
        auto norm_eta = stress_norm(eta);
        if(norm_eta < 1E-10) {
            eta = s;
            norm_eta = std::max(1E-10, stress_norm(eta));
        }
        const vec n = eta / norm_eta;
        const auto alpha_n = contract(n, alpha);

        const auto cos_three_theta = compute_lode_cosine(n);
        const auto g = compute_g(cos_three_theta);

        const auto m_b = compute_m_b(g, xi);
        const auto m_d = compute_m_d(g, xi);

        const vec alpha_b = (2. / 3.) * (m_b - m_param) * n;

        const auto bounding_distance = (2. / 3.) * (m_b - m_param) - alpha_n;  // (alpha_b - alpha) : n
        const auto dilatancy_distance = (2. / 3.) * (m_d - m_param) - alpha_n; // (alpha_d - alpha) : n

        const auto shear = shear_modulus_at(p_abs, m_cur, m_b);
        const auto bulk = pr * shear;

        // dilation / contraction, blended across the phase transformation
        const auto alpha_in_n = contract(n, alpha - current_alpha_in);
        const auto fabric_n = contract(n, current_fabric);

        const auto h_p = contraction_rate * std::exp(.9 * xi);
        const auto c_dz = smooth_max(1. - current_fabric_peak / std::max(1E-8, fabric_limit), .1, .1);
        const auto a_dc = dilatancy_coefficient / (h_p * c_dz);

        constexpr auto eps_ratio = 1E-3;

        const auto c_in = .1 * positive(fabric_n, eps_ratio);
        const auto driving = positive(alpha_in_n + c_in, eps_ratio);
        const auto contraction = smooth_min(a_dc * driving * driving, 1.5 * dilatancy_coefficient * positive(dilatancy_distance, eps_ratio), eps_ratio);
        const auto dilation = dilatancy_coefficient * dilatancy_distance;
        const auto weight = .5 * (1. - std::tanh(dilatancy_distance / eps_ratio));
        const auto dilatancy = weight * dilation + (1. - weight) * contraction; // positive compression

        const auto d_code = -dilatancy; // tension positive volumetric plastic strain

        // plastic modulus, bounded and smooth: the bounding distance competes with
        // the distance from the initial back-stress, so there is no pole and
        // Kp vanishes continuously on the bounding surface
        const auto din = positive(alpha_in_n, eps_ratio);
        const auto bd = positive(bounding_distance, eps_ratio);
        const auto denom = c_gamma1 + din + bd;
        const vec hardening = shear * h0 * (alpha_b - alpha) / (p_abs * denom);

        // residuals
        res(0) = p - current_p + bulk * (gamma * d_code - incre_ev);
        res.subvec(1, 6) = s - current_s + 2. * shear * (gamma * n - incre_ed);
        res.subvec(7, 12) = alpha - current_alpha - gamma * hardening;
        res(13) = norm_eta + m_param * p;

        return res;
    };

    // ------------------------------------------------------------------ numerical Jacobians
    const auto compute_jacobian = [&](const vec& state, mat& jac, const uword size) {
        jac.zeros(size, size);
        vec plus = state, minus = state;
        for(uword j = 0; j < size; ++j) {
            // the plastic multiplier is much more sensitive than the stress components
            const auto h = (13u == j ? 1E-9 : 1E-8) * std::max(1., std::abs(state(j)));
            plus(j) += h;
            minus(j) -= h;
            jac.col(j) = (residual(plus, incre_strain).head(size) - residual(minus, incre_strain).head(size)) / (2. * h);
            plus(j) = minus(j) = state(j);
        }
    };

    const auto compute_strain_jacobian = [&](const vec& state, mat& jac, const uword size) {
        jac.zeros(size, 6);
        vec plus = incre_strain, minus = incre_strain;
        for(uword j = 0; j < 6; ++j) {
            const auto h = 1E-7 * std::max(1., std::abs(incre_strain(j)));
            plus(j) += h;
            minus(j) -= h;
            jac.col(j) = (residual(state, plus).head(size) - residual(state, minus).head(size)) / (2. * h);
            plus(j) = minus(j) = incre_strain(j);
        }
    };

    // ------------------------------------------------------------------ elastic predictor
    vec state(14, fill::zeros);
    state(0) = current_p;
    state.subvec(1, 6) = current_s;
    state.subvec(7, 12) = current_alpha;

    vec increment;
    mat jac;

    const auto solve_sub = [&](const uword size) {
        compute_jacobian(state, jac, size);
        const vec res = residual(state, incre_strain).head(size);
        if(!jac.is_finite() || !res.is_finite()) return false;
        return solve(increment, jac, res, solve_opts::equilibrate);
    };

    auto counter = 0u;
    while(true) {
        if(++counter > max_iteration) {
            suanpan_error("The elastic predictor cannot converge within {} iterations.\n", max_iteration);
            return SUANPAN_FAIL;
        }
        if(!solve_sub(7)) return SUANPAN_FAIL;
        state.head(7) -= increment.head(7);
        if(suanpan::inf_norm(increment.head(7)) < 1E-10 * (p_atm + std::abs(state(0)) + stress_norm(state.subvec(1, 6)))) break;
    }

    const vec eta_trial = state.subvec(1, 6) + state(0) * state.subvec(7, 12);
    const auto yield_trial = stress_norm(eta_trial) + m_param * state(0);

    // consistent tangent from the converged local system
    const auto tangent_from = [&](const uword size) {
        mat jac_state, jac_strain;
        compute_jacobian(state, jac_state, size);
        compute_strain_jacobian(state, jac_strain, size);
        if(!jac_state.is_finite() || !jac_strain.is_finite()) return false;
        mat sensitivity;
        if(!solve(sensitivity, jac_state, jac_strain, solve_opts::equilibrate)) return false;
        if(!sensitivity.is_finite()) return false;
        trial_stiffness.zeros(6, 6);
        trial_stiffness.row(0) = -(sensitivity.row(0) + sensitivity.row(1));
        trial_stiffness.row(1) = -(sensitivity.row(0) + sensitivity.row(2));
        trial_stiffness.row(2) = -(sensitivity.row(0) + sensitivity.row(3));
        trial_stiffness.row(3) = -sensitivity.row(4);
        trial_stiffness.row(4) = -sensitivity.row(5);
        trial_stiffness.row(5) = -sensitivity.row(6);
        return true;
    };

    if(yield_trial <= 1E-10 * p_atm) {
        trial_stress = state.subvec(1, 6) + state(0) * suanpan::tensor::unit_tensor2;
        if(!tangent_from(7)) return SUANPAN_FAIL;
        trial_history = current_history;
        initialize_history(trial_history);
        return SUANPAN_SUCCESS;
    }

    // ------------------------------------------------------------------ plastic corrector
    // start from the plastic strain that would close the yield gap elastically
    {
        const auto p_trial_abs = smooth_max(-state(0), p_low, p_low);
        const vec r_trial = state.subvec(1, 6) / p_trial_abs;
        const auto trial_shear = shear_modulus_at(p_trial_abs, std::sqrt(1.5 * contract(r_trial, r_trial)), m_cs);
        state(13) = std::max(0., yield_trial / (2. * trial_shear));
    }

    counter = 0u;
    while(true) {
        if(++counter > max_iteration) {
            const auto res = residual(state, incre_strain);
            suanpan_error("The plastic corrector cannot converge within {} iterations. p = {:.5E}, |s| = {:.5E}, gamma = {:.5E}, |rp| = {:.3E}, |rs| = {:.3E}, |ra| = {:.3E}, |ry| = {:.3E}.\n", max_iteration, state(0), stress_norm(state.subvec(1, 6)), state(13), std::abs(res(0)), stress_norm(res.subvec(1, 6)), stress_norm(res.subvec(7, 12)), std::abs(res(13)));
            return SUANPAN_FAIL;
        }
        if(!solve_sub(14)) return SUANPAN_FAIL;

        // Armijo backtracking keeps the Newton step from overshooting the back-stress
        auto relax = 1.;
        const auto reference = suanpan::inf_norm(residual(state, incre_strain));
        if(!std::isfinite(reference)) return SUANPAN_FAIL;
        vec candidate = state - increment;
        auto candidate_norm = suanpan::inf_norm(residual(candidate, incre_strain));
        while((!std::isfinite(candidate_norm) || candidate_norm > (1. - 1E-4 * relax) * reference) && relax > 1E-4) {
            relax *= .5;
            candidate = state - relax * increment;
            candidate_norm = suanpan::inf_norm(residual(candidate, incre_strain));
        }
        if(!std::isfinite(candidate_norm)) return SUANPAN_FAIL;
        state = candidate;

        if(relax * suanpan::inf_norm(increment) < 1E-10 * (p_atm + std::abs(state(0)) + stress_norm(state.subvec(1, 6)))) break;
    }

    trial_stress = state.subvec(1, 6) + state(0) * suanpan::tensor::unit_tensor2;

    // ------------------------------------------------------------------ consistent tangent
    if(!tangent_from(14)) return SUANPAN_FAIL;

    // ------------------------------------------------------------------ history update
    trial_history = current_history;
    initialize_history(trial_history);

    const vec alpha_new = state.subvec(7, 12);
    vec fabric = trial_history.subvec(offset_fabric, offset_fabric + 5);
    auto fabric_cum = trial_history(offset_fabric_cum);
    auto fabric_peak = trial_history(offset_fabric_peak);

    const auto gamma = state(13);
    const auto p_abs_final = smooth_max(-state(0), p_low, p_low);

    vec eta = state.subvec(1, 6) + state(0) * alpha_new;
    auto norm_eta = stress_norm(eta);
    if(norm_eta < 1E-10) {
        eta = state.subvec(1, 6);
        norm_eta = std::max(1E-10, stress_norm(eta));
    }
    const vec n_final = eta / norm_eta;

    const auto alpha_in_n = contract(n_final, alpha_new - trial_history.subvec(offset_alpha_in, offset_alpha_in + 5));

    // fabric evolution only during dilation
    {
        const auto xi = compute_xi(p_abs_final, incre_strain);
        const auto g = compute_g(compute_lode_cosine(n_final));
        const auto m_d = compute_m_d(g, xi);
        const auto dilatancy_distance = (2. / 3.) * (m_d - m_param) - contract(n_final, alpha_new);

        if(dilatancy_distance < 0. && gamma > 0.) {
            const auto plastic_volumetric = gamma * dilatancy_coefficient * (-dilatancy_distance);
            const vec dz = fabric_rate * plastic_volumetric * (fabric_limit * n_final - fabric) / (fabric_limit * fabric_limit) / (1. + fabric_cum / fabric_limit);
            fabric += dz;
            fabric_cum += stress_norm(dz);
            fabric_peak = std::max(fabric_peak, stress_norm(fabric));
        }
    }

    // reversal detection
    if(alpha_in_n < 0.) trial_history.subvec(offset_alpha_in, offset_alpha_in + 5) = alpha_new;

    trial_history.subvec(offset_alpha, offset_alpha + 5) = alpha_new;
    trial_history.subvec(offset_fabric, offset_fabric + 5) = fabric;
    trial_history(offset_fabric_cum) = fabric_cum;
    trial_history(offset_fabric_peak) = fabric_peak;

    return SUANPAN_SUCCESS;
}

void PM4Sand::print() { suanpan_info("A PM4Sand sand model.\n"); }
