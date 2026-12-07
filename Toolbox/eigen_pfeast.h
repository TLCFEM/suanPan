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
 * @fn pfeast
 * @brief Provide a wrapper for PFEAST.
 *
 * @author tlc
 * @date 21/11/2026
 * @version 0.1.0
 * @file eigen_pfeast.h
 * @addtogroup Utility
 * @{
 */

#ifndef EIGEN_PFEAST_H
#define EIGEN_PFEAST_H

#include <Domain/Factory.hpp>

namespace suanpan {
namespace eigen {

int feast_solve(const std::shared_ptr<Factory<double>>&, unsigned, double, double);

} // namespace eigen
} // namespace suanpan

#endif

//! @}