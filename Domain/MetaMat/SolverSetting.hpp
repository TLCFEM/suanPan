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
 * @class SolverSetting
 * @brief Solver options shared by sparse and dense matrix solvers.
 *
 * @author tlc
 * @date 13/08/2022
 * @version 0.1.0
 * @file SolverSetting.hpp
 * @addtogroup MetaMat
 * @{
 */

#ifndef SOLVERSETTING_HPP
#define SOLVERSETTING_HPP

#include <Toolbox/utility.h>

enum class Precision : std::uint8_t {
    MIXED,
    FULL
};

template<sp_d data_t> struct SolverSetting {
    // A versatile default for general FEM systems: the matrix may be asymmetric and ill-conditioned.
    // Flexible GMRES handles non-symmetric operators and varying preconditioners. ILUT keeps the fill
    // level bounded while its row-relative dropping criterion copes with badly scaled systems.
    // LIS's `-scale` option is deliberately not used: LIS builds the preconditioner before applying
    // that scaling, so combining it with ILU/ILUT produces an inconsistent preconditioner. The pivot
    // tolerance prevents breakdown on nearly singular rows.
    inline static constexpr auto default_lis_option = "-i fgmres -p ilut -iluc_drop 1e-3 -iluc_rate 3 -ilu_pivot_tol 1e-12";

    std::string option{};
    data_t tolerance = std::is_same_v<data_t, float> ? 1E-7f : 1E-14;
    std::uint8_t iterative_refinement = 5;
    Precision precision = Precision::FULL;

    auto set_option(std::istringstream& command) { option = suanpan::get_remaining(command); }
    auto set_lis_option(std::istringstream& command) {
        static constexpr auto max_length = 1024;

        const auto sub_command = suanpan::get_remaining(command);

        if(std::ranges::none_of(sub_command, [](const char c) { return !std::isspace(c); })) {
            option = default_lis_option;
            return;
        }

        option = sub_command;

        if(option.length() < max_length) return;

        const auto pos = option.find_last_of(" \t\n\r", max_length);
        option.resize(pos == std::string::npos ? max_length : pos);
    }
};

#endif

//! @}
