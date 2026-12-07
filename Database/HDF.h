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
 * @class HDF
 * @brief An HDF5-based database writer.
 *
 * @author tlc
 * @date 15/05/2022
 * @version 0.1.0
 * @file HDF.h
 * @addtogroup Database
 * @{
 */

#ifndef HDF_H
#define HDF_H

#ifdef SUANPAN_HDF5

#include <Database/Database.h>
#include <Toolbox/HDF5Wrapper.h>

class HDF final : public Database {
    suanpan::hdf5::File file;

public:
    explicit HDF(const char*);
    ~HDF() override = default;

    int save() override;
};

#endif

#endif

//! @}
