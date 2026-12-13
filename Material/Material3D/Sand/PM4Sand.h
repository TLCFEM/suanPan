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
 * @class PM4Sand
 * @brief The PM4Sand class.
 *
 * A three-dimensional implementation of the PM4Sand plasticity model for
 * sands (Boulanger & Ziotopoulou) following the report
 * "PM4Sand3D" (Kippen et al., CGM-26-01).
 *
 * The integration is fully implicit: the stress tensor, the back-stress
 * ratio tensor and the plastic multiplier are solved together with a local
 * Newton iteration. The consistent tangent is obtained from the converged
 * local Jacobian.
 *
 * The formulation is written with smooth surrogates for the non-differentiable
 * primitives of the original model (positive parts, minima and the dense/loose
 * branches), and every pressure-dependent term is evaluated at the regularised
 * pressure p >= p_min = p_atm / 200. This keeps the residual differentiable,
 * which is what the Newton solve requires.
 *
 * @file PM4Sand.h
 * @addtogroup Material-3D
 * @{
 */

#ifndef PM4SAND_H
#define PM4SAND_H

#include <Material/Material3D/Material3D.h>

struct DataPM4Sand {
    const double shear_modulus{500.};          // g_o, shear modulus coefficient
    const double poissons_ratio{.3};           // nu
    const double relative_density{.5};         // d_r
    const double contraction_rate{.5};         // h_po
    const double atmospheric_pressure{101.3};  // p_atm
    const double void_ratio_max{.8};           // e_max
    const double void_ratio_min{.5};           // e_min
    const double n_b{.5};                      // bounding surface exponent
    const double n_d{.1};                      // dilatancy surface exponent
    const double dilatancy_coefficient{1.05};  // a_do
    const double fabric_limit{1.};             // z_max
    const double fabric_rate{100.};            // c_z
    const double critical_friction_angle{32.}; // phi_cv, degree
    const double yield_ratio{.01};             // m
    const double plastic_modulus_ratio{.5};    // h_o
    const double q_bolt{10.};                  // q, Bolton
    const double r_bolt{1.5};                  // r, Bolton
};

class PM4Sand final : protected DataPM4Sand, public Material3D {
    static constexpr unsigned max_iteration = 100u;

    static constexpr unsigned offset_alpha = 0;
    static constexpr unsigned offset_fabric = 6;
    static constexpr unsigned offset_alpha_in = 12;
    static constexpr unsigned offset_fabric_cum = 18;
    static constexpr unsigned offset_fabric_peak = 19;
    static constexpr unsigned offset_initialized = 20;
    static constexpr unsigned history_size = 21;

    static const mat unit_dev_tensor;

    const double pr = (2. + 2. * poissons_ratio) / (3. - 6. * poissons_ratio);

    [[nodiscard]] double compute_g(double) const;

public:
    PM4Sand(
        unsigned,   // tag
        double,     // shear modulus coefficient
        double,     // poisson's ratio
        double,     // relative density
        double,     // contraction rate
        double,     // atmospheric pressure
        double,     // maximum void ratio
        double,     // minimum void ratio
        double,     // bounding exponent
        double,     // dilatancy exponent
        double,     // dilatancy coefficient
        double,     // fabric limit
        double,     // fabric rate
        double,     // critical friction angle
        double,     // yield ratio
        double,     // plastic modulus ratio
        double = 0. // density
    );

    int initialize(const shared_ptr<DomainBase>&) override;

    unique_ptr<Material> unique_copy() override;

    [[nodiscard]] double get(Parameter) const override;

    int update_trial_status(const vec&) override;

    void print() override;
};

//! @}

#endif
