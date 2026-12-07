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

#include "AxisymmetricElastic.h"

#include <Toolbox/tensor.h>

namespace tensor = suanpan::tensor;

AxisymmetricElastic::AxisymmetricElastic(const unsigned T, const double E, const double P, const double R)
    : Material2D(T, PlaneType::A, R)
    , elastic_modulus(E)
    , poissons_ratio(P) {}

int AxisymmetricElastic::initialize(const shared_ptr<DomainBase>&) {
    trial_stiffness = current_stiffness = initial_stiffness = tensor::isotropic_stiffness(elastic_modulus, poissons_ratio)(span(0, 3), span(0, 3));

    return SUANPAN_SUCCESS;
}

double AxisymmetricElastic::get(const Parameter P) const { return MaterialProperty(elastic_modulus, poissons_ratio)(P); }

unique_ptr<Material> AxisymmetricElastic::unique_copy() { return std::make_unique<AxisymmetricElastic>(*this); }

int AxisymmetricElastic::update_trial_status(const vec& t_strain) {
    trial_stress = trial_stiffness * (trial_strain = t_strain);
    return SUANPAN_SUCCESS;
}

int AxisymmetricElastic::clear_status() {
    current_strain.zeros();
    current_stress.zeros();
    return reset_status();
}

int AxisymmetricElastic::commit_status() {
    current_strain = trial_strain;
    current_stress = trial_stress;
    return SUANPAN_SUCCESS;
}

int AxisymmetricElastic::reset_status() {
    trial_strain = current_strain;
    trial_stress = current_stress;
    return SUANPAN_SUCCESS;
}

std::vector<vec> AxisymmetricElastic::record(OutputType) const { return {}; }

void AxisymmetricElastic::print() {
    suanpan_info("Strain:", current_strain);
    suanpan_info("Stress:", current_stress);
}
