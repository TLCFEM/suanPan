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

#ifndef SUANPAN_ELEMENT_INTEGRATION_POINT_H
#define SUANPAN_ELEMENT_INTEGRATION_POINT_H

#include <suanPan.h>

enum class OutputType;

namespace suanpan::element {
    // Visit every model even on failure. Elements accumulate status codes across points.
    [[nodiscard]] int commit(const auto& points, const auto... models) {
        auto code = 0;
        for(const auto& point : points) code += ((point.*models)->commit_status() + ...);
        return code;
    }

    [[nodiscard]] int clear(const auto& points, const auto... models) {
        auto code = 0;
        for(const auto& point : points) code += ((point.*models)->clear_status() + ...);
        return code;
    }

    [[nodiscard]] int reset(const auto& points, const auto... models) {
        auto code = 0;
        for(const auto& point : points) code += ((point.*models)->reset_status() + ...);
        return code;
    }

    [[nodiscard]] std::vector<vec> record(const auto& points, const auto model, const OutputType output) {
        std::vector<vec> data;
        for(const auto& point : points) suanpan::append_to(data, (point.*model)->record(output));
        return data;
    }
} // namespace suanpan::element

#endif
