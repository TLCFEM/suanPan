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
 * @fn argument
 * @brief Parsing arguments.
 *
 * @author tlc
 * @date 21/07/2017
 * @version 0.1.0
 * @file argument.h
 * @addtogroup Utility
 * @{
 */

#ifndef ARGUMENT_H
#define ARGUMENT_H

#include <Step/Bead.h>

namespace suanpan {
namespace cli {
void argument_parser(int, char**);

void print_version();

void cli_mode(const shared_ptr<Bead>&);

extern void test_mode();
} // namespace cli
} // namespace suanpan

#endif

//! @}
