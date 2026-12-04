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
/**
 * @class HSBrick
 * @brief The HSBrick class.
 *
 * A three-dimensional Hardening Soil model with the BRICK type small strain
 * stiffness extension. The implementation follows the formulation of
 *
 *     Cudny, M. and Truty, A. (2020). Refinement of the Hardening Soil model
 *     within the small strain range. Acta Geotechnica 15, 2031--2051.
 *     https://doi.org/10.1007/s11440-020-00945-5
 *
 * The stress integration uses a closest point projection in the
 * six-dimensional stress space. The shear and cap mechanisms are treated as
 * an active set and the local Newton iteration is complemented by the
 * consistent algorithmic tangent. The barotropy and the mobilised dilatancy
 * are frozen at the trial state. All stresses and strains are stored in the
 * suanPan tension-positive convention; the geotechnical compression-positive
 * quantities are used only internally.
 *
 * @author tlc
 * @date 03/12/2026
 * @version 1.0.0
 * @file HSBrick.h
 * @addtogroup Material-3D
 * @{
 */

#ifndef HSBRICK_H
#define HSBRICK_H

#include <Material/Material3D/Material3D.h>

struct DataHSBrick {
    const double e_50_ref;      // reference secant stiffness at 50% strength
    const double e_ur_ref;      // reference unloading--reloading stiffness
    const double poisson;       // unloading--reloading Poisson's ratio
    const double exponent;      // stiffness barotropy exponent
    const double p_ref;         // reference pressure
    const double cohesion;      // effective cohesion
    const double phi;           // effective friction angle, radian
    const double psi;           // dilatancy angle, radian
    const double gamma_0_7;     // shear strain at 0.7G0
    const double g_0_ref;       // reference small strain shear modulus
    const double r_f;           // failure ratio
    const double alpha;         // cap shape parameter
    const double h_pp;          // cap hardening modulus
    const double pc_0;          // initial preconsolidation pressure
    const unsigned brick_count; // number of bricks
};

class HSBrick final : protected DataHSBrick, public Material3D {
    static constexpr unsigned max_iteration = 50u;
    static constexpr unsigned max_active_iteration = 12u;
    static constexpr double hardin = 3. / 7.; // constant of the Hardin--Drnevich curve
    static constexpr double local_tolerance = 1E-10;

    const double sin_phi = std::sin(phi);
    const double cos_phi = std::cos(phi);
    const double cot_phi = cos_phi / sin_phi;
    const double m_failure = 6. * sin_phi / (3. - sin_phi); // Eq. (2)
    const double sin_psi = std::sin(psi);
    const double sin_phi_cs = (sin_phi - sin_psi) / (1. - sin_phi * sin_psi); // Eq. (7)
    const double apex = cohesion * cot_phi;

    const double e_0_ref = (2. + 2. * poisson) * g_0_ref; // Eq. (17)
    const double g_ur = e_ur_ref / (2. + 2. * poisson);   // Eq. (17)

    // piecewise constant approximation of the Hardin--Drnevich degradation
    const double total_degradation = std::max(0., 1. - g_ur / g_0_ref); // Eq. (21)

    const double alpha_sq = alpha * alpha;

    vec string_length;
    vec delta_omega;

    static constexpr uword gamma_p_index = 0, pc_index = 1, gamma_m_index = 2, brick_index = 3;

    [[nodiscard]] static double pressure(const vec&);
    [[nodiscard]] static double shear_stress(const vec&);
    [[nodiscard]] static vec shear_normal(const vec&, double);

    [[nodiscard]] double barotropy(double) const;

    double update_bricks(const vec& strain, vec& brick, double& gamma_m) const;

public:
    HSBrick(
        unsigned,      // tag
        double,        // E50_ref
        double,        // Eur_ref
        double,        // Poisson's ratio
        double,        // m
        double,        // p_ref
        double,        // cohesion
        double,        // friction angle, degree
        double,        // dilatancy angle, degree
        double,        // gamma_0.7
        double,        // G0_ref
        double,        // R_f
        double,        // alpha, cap shape parameter
        double,        // H_pp, cap hardening modulus
        double = 0.,   // initial preconsolidation pressure, default p_ref
        unsigned = 10, // number of bricks
        double = 0.    // density
    );

    int initialize(const shared_ptr<DomainBase>&) override;

    unique_ptr<Material> unique_copy() override;

    [[nodiscard]] double get(Parameter) const override;

    int update_trial_status(const vec&) override;

    void print() override;
};

#endif

//! @}
