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
 * @file ElementParser.h
 * @brief Parses element, mass, modifier and orientation commands.
 *
 * @author tlc
 * @date 15/05/2022
 * @version 0.1.0
 * @addtogroup Element
 * @{
 */

#ifndef ELEMENTPARSER_H
#define ELEMENTPARSER_H

#include <memory>

class DomainBase;

namespace suanpan {
namespace parser {
int create_new_element(const std::shared_ptr<DomainBase>&, std::istringstream&);

int create_new_mass(const std::shared_ptr<DomainBase>&, std::istringstream&);
int create_new_modifier(const std::shared_ptr<DomainBase>&, std::istringstream&);
int create_new_orientation(const std::shared_ptr<DomainBase>&, std::istringstream&);
} // namespace parser
} // namespace suanpan

#endif

//! @}
