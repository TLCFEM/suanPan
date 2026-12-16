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
 * @class OriginOriented
 * @brief An OriginOriented material class.
 * @author tlc
 * @date 13/10/2019
 * @version 0.1.0
 * @file OriginOriented.h
 * @addtogroup Material-1D
 * @{
 */

#pragma once

#include <Material/Material1D/Hysteresis/SimpleHysteresis.h>

class OriginOriented : public SimpleHysteresis {
    [[nodiscard]] pod2 compute_compression_initial_reverse() const override;
    [[nodiscard]] pod2 compute_tension_initial_reverse() const override;
    [[nodiscard]] double compute_compression_residual(double, double) const override;
    [[nodiscard]] double compute_tension_residual(double, double) const override;

public:
    OriginOriented(int, double);
};

template<typename Derived>
using OriginOrientedClone = MaterialCloneable<Derived, OriginOriented>;

//! @}
