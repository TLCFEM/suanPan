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
 * @class UniformDisplacement
 * @brief A UniformDisplacement class.
 *
 * The UniformDisplacement class enforces that all targeted nodes share the same
 * displacement on the given DoF. It is the multi-node counterpart of a set of
 * pairwise MPC objects.
 *
 * @author tlc
 * @date 10/12/2026
 * @version 0.1.0
 * @file UniformDisplacement.h
 * @addtogroup Constraint
 * @{
 */

#pragma once

#include "Constraint.h"

class UniformDisplacement : public Constraint {
public:
    UniformDisplacement(unsigned, uvec&&, Node::DOF);

    int initialize(const shared_ptr<DomainBase>&) override;

    int process(const shared_ptr<DomainBase>&) override;

    void update_status(const vec&) override;
    void commit_status() override;
    void clear_status() override;
    void reset_status() override;
};

/**
 * @class GroupUniformDisplacement
 * @brief A GroupUniformDisplacement class.
 *
 * The GroupUniformDisplacement class is the node group counterpart of
 * UniformDisplacement. Node group tags are flattened into node tags during
 * initialization.
 *
 * @author tlc
 * @date 16/12/2026
 * @version 0.1.0
 * @file UniformDisplacement.h
 */
class GroupUniformDisplacement final : protected GroupModifier, public UniformDisplacement {
public:
    GroupUniformDisplacement(unsigned, uvec&&, Node::DOF);

    int initialize(const shared_ptr<DomainBase>&) override;
};

//! @}
