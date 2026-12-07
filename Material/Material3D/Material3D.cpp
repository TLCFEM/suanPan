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

#include "Material3D.h"

#include <Recorder/OutputType.h>
#include <Toolbox/tensor.h>

Material3D::Material3D(const unsigned T, const double R)
    : Material(T, MaterialType::D3, R) {}

int Material3D::clear_status() {
    current_strain.zeros();
    current_stress.zeros();
    current_history = initial_history;
    current_stiffness = initial_stiffness;
    return reset_status();
}

int Material3D::commit_status() {
    current_strain = trial_strain;
    current_stress = trial_stress;
    current_history = trial_history;
    current_stiffness = trial_stiffness;
    return SUANPAN_SUCCESS;
}

int Material3D::reset_status() {
    trial_strain = current_strain;
    trial_stress = current_stress;
    trial_history = current_history;
    trial_stiffness = current_stiffness;
    return SUANPAN_SUCCESS;
}

std::vector<vec> Material3D::record(const OutputType P) const {
    if(P == OutputType::SP) {
        vec principal_stress;
        eig_sym(principal_stress, suanpan::tensor::stress::to_tensor(current_stress));
        return {principal_stress};
    }
    if(P == OutputType::EP) {
        vec principal_strain;
        eig_sym(principal_strain, suanpan::tensor::strain::to_tensor(current_strain));
        return {principal_strain};
    }
    if(P == OutputType::EEP) {
        vec principal_strain;
        eig_sym(principal_strain, suanpan::tensor::strain::to_tensor(solve(initial_stiffness, current_stress)));
        return {principal_strain};
    }
    if(P == OutputType::PEP) {
        vec principal_strain;
        eig_sym(principal_strain, suanpan::tensor::strain::to_tensor(current_strain - solve(initial_stiffness, current_stress)));
        return {principal_strain};
    }

    if(P == OutputType::EEQ) return {vec{sqrt(2. / 3.) * suanpan::tensor::strain::norm(current_strain)}};
    if(P == OutputType::EEEQ) return {vec{sqrt(2. / 3.) * suanpan::tensor::strain::norm(solve(initial_stiffness, current_stress))}};
    if(P == OutputType::PEEQ) return {vec{sqrt(2. / 3.) * suanpan::tensor::strain::norm(current_strain - solve(initial_stiffness, current_stress))}};
    if(P == OutputType::HYDRO) return {vec{suanpan::tensor::mean<3>(current_stress)}};
    if(P == OutputType::MISES) return {vec{sqrt(1.5) * suanpan::tensor::stress::norm(suanpan::tensor::dev(current_stress))}};

    return Material::record(P);
}

NonlocalMaterial3D::NonlocalMaterial3D(const unsigned T, const double R)
    : Material(T, MaterialType::D3, R) {}

int NonlocalMaterial3D::clear_status() {
    current_strain.zeros();
    current_stress.zeros();
    current_history = initial_history;
    current_stiffness = initial_stiffness;
    return reset_status();
}

int NonlocalMaterial3D::commit_status() {
    current_strain = trial_strain;
    current_stress = trial_stress;
    current_history = trial_history;
    current_stiffness = trial_stiffness;
    return SUANPAN_SUCCESS;
}

int NonlocalMaterial3D::reset_status() {
    trial_strain = current_strain;
    trial_stress = current_stress;
    trial_history = current_history;
    trial_stiffness = current_stiffness;
    return SUANPAN_SUCCESS;
}

std::vector<vec> NonlocalMaterial3D::record(const OutputType P) const {
    if(P == OutputType::SP) {
        vec principal_stress;
        eig_sym(principal_stress, suanpan::tensor::stress::to_tensor(current_stress.head(6)));
        return {principal_stress};
    }
    if(P == OutputType::EP) {
        vec principal_strain;
        eig_sym(principal_strain, suanpan::tensor::strain::to_tensor(current_strain.head(6)));
        return {principal_strain};
    }
    if(P == OutputType::EEP) {
        vec principal_strain;
        eig_sym(principal_strain, suanpan::tensor::strain::to_tensor(solve(initial_stiffness.submat(0, 0, 5, 5), current_stress.head(6))));
        return {principal_strain};
    }
    if(P == OutputType::PEP) {
        vec principal_strain;
        eig_sym(principal_strain, suanpan::tensor::strain::to_tensor(current_strain.head(6) - solve(initial_stiffness.submat(0, 0, 5, 5), current_stress.head(6))));
        return {principal_strain};
    }

    if(P == OutputType::EEQ) return {vec{sqrt(2. / 3.) * suanpan::tensor::strain::norm(current_strain.head(6))}};
    if(P == OutputType::EEEQ) return {vec{sqrt(2. / 3.) * suanpan::tensor::strain::norm(solve(initial_stiffness.submat(0, 0, 5, 5), current_stress.head(6)))}};
    if(P == OutputType::PEEQ) return {vec{sqrt(2. / 3.) * suanpan::tensor::strain::norm(current_strain.head(6) - solve(initial_stiffness.submat(0, 0, 5, 5), current_stress.head(6)))}};
    if(P == OutputType::HYDRO) return {vec{suanpan::tensor::mean<3>(current_stress.head(6))}};
    if(P == OutputType::MISES) return {vec{sqrt(1.5) * suanpan::tensor::stress::norm(suanpan::tensor::dev(vec{current_stress.head(6)}))}};

    if(P == OutputType::S) return {current_stress.head(6)};
    if(P == OutputType::E) return {current_strain.head(6)};
    if(P == OutputType::EE) return {solve(initial_stiffness.submat(0, 0, 5, 5), current_stress.head(6))};
    if(P == OutputType::PE) return {current_strain.head(6) - solve(initial_stiffness.submat(0, 0, 5, 5), current_stress.head(6))};
    if(P == OutputType::HIST) return {current_history};

    return {};
}
