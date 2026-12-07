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
 * @file misc.h
 * @brief Miscellaneous result saving helpers.
 *
 * @author tlc
 * @date 01/09/2023
 * @version 0.1.0
 * @addtogroup Utility
 * @{
 */

#ifndef MISC_H
#define MISC_H

#include <suanPan.h>

namespace suanpan {
namespace io {
void save_result(const mat&);
void save_gnuplot();

} // namespace io
} // namespace suanpan

#endif

//! @}
