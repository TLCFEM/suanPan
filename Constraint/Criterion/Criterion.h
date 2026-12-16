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
 * @class Criterion
 * @brief A Criterion class.
 *
 * The Criterion class.
 *
 * @author tlc
 * @date 26/09/2017
 * @version 0.1.0
 * @file Criterion.h
 * @addtogroup Criterion
 * @{
 */

#pragma once

#include <Domain/Tag.h>

class DomainBase;

class Criterion : public CopyableTag {
    unsigned start_step{static_cast<unsigned>(-1)}, end_step{static_cast<unsigned>(-1)};

public:
    template<typename Derived, typename Base> class Cloneable : public Base {
    public:
        using Base::Base;

        unique_ptr<Criterion> unique_copy() override { return std::make_unique<Derived>(static_cast<const Derived&>(*this)); }
    };

    template<typename Derived> using Clone = Cloneable<Derived, Criterion>;

    using CopyableTag::CopyableTag;

    void set_start_step(unsigned);
    void set_end_step(unsigned);

    [[nodiscard]] bool if_apply(const shared_ptr<DomainBase>&) const;

    virtual unique_ptr<Criterion> unique_copy() = 0;

    virtual int initialize(const shared_ptr<DomainBase>&);

    virtual int process(const shared_ptr<DomainBase>&) = 0;
};

//! @}
