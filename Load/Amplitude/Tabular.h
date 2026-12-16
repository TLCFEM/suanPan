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
 * @class Tabular
 * @brief A Tabular class that can generate Amplitude pattern.
 *
 * @author tlc
 * @date 15/07/2017
 * @version 0.1.0
 * @file Tabular.h
 * @addtogroup Amplitude
 * @{
 */

#pragma once

#include <Load/Amplitude/Amplitude.h>

class Tabular : public Amplitude::Clone<Tabular> {
    const std::string file_name;

protected:
    vec time, magnitude;

public:
    template<typename Derived> using Clone = Cloneable<Derived, Tabular>;

    Tabular(unsigned, vec&&, vec&&);
    Tabular(unsigned, std::string&&);

    void initialize(const shared_ptr<DomainBase>&) override;

    double get_amplitude(double) override;

    void print() override;
};

//! @}
