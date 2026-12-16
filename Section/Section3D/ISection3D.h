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
 * @class ISection3D
 * @brief An ISection3D class.
 * @author tlc
 * @date 13/03/2019
 * @version 0.1.0
 * @file ISection3D.h
 * @addtogroup Section-3D
 * @ingroup Section
 * @{
 */

#pragma once

#include <Section/Section3D/Section3D.h>

class ISection3D : public Section3D::Clone<ISection3D> {
    const double top_flange_width, top_flange_thickness;
    const double bottom_flange_width, bottom_flange_thickness;
    const double web_height, web_thickness;

    const unsigned int_pt_num;

public:
    template<typename Derived> using Clone = Section::Cloneable<Derived, ISection3D>;

    ISection3D(
        unsigned,        // tag
        double,          // width
        double,          // height
        double,          // width
        double,          // height
        double,          // width
        double,          // height
        unsigned,        // material tag
        unsigned = 6,    // number of integration points
        vec&& = {0., 0.} // eccentricity
    );
    ISection3D(
        unsigned,        // tag
        vec&&,           // dimension
        unsigned,        // material tag
        unsigned = 6,    // number of integration points
        vec&& = {0., 0.} // eccentricity
    );

    int initialize(const shared_ptr<DomainBase>&) override;

    void print() override;
};

//! @}
