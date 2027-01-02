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

#ifndef SUANPAN_SECTION_INTEGRATION_POINT_H
#define SUANPAN_SECTION_INTEGRATION_POINT_H

#include <Material/Material.h>

namespace suanpan::element {
    // A material sample through the thickness of a plate or shell.
    struct SectionIntegrationPoint final {
        const double eccentricity, factor;
        unique_ptr<Material> material;

        SectionIntegrationPoint(const double offset, const double weight, unique_ptr<Material>&& model)
            : eccentricity(offset)
            , factor(weight)
            , material(std::move(model)) {}

        SectionIntegrationPoint(const SectionIntegrationPoint& other)
            : SectionIntegrationPoint(other.eccentricity, other.factor, other.material ? other.material->unique_copy() : nullptr) {}

        SectionIntegrationPoint(SectionIntegrationPoint&&) noexcept = default;
        SectionIntegrationPoint& operator=(const SectionIntegrationPoint&) = delete;
        SectionIntegrationPoint& operator=(SectionIntegrationPoint&&) = delete;
        ~SectionIntegrationPoint() = default;
    };

    [[nodiscard]] int commit_sections(const auto& points) {
        auto code = 0;
        for(const auto& point : points)
            for(const auto& sample : point.sec_int_pt) code += sample.material->commit_status();
        return code;
    }

    [[nodiscard]] int clear_sections(const auto& points) {
        auto code = 0;
        for(const auto& point : points)
            for(const auto& sample : point.sec_int_pt) code += sample.material->clear_status();
        return code;
    }

    [[nodiscard]] int reset_sections(const auto& points) {
        auto code = 0;
        for(const auto& point : points)
            for(const auto& sample : point.sec_int_pt) code += sample.material->reset_status();
        return code;
    }

    [[nodiscard]] std::vector<vec> record_sections(const auto& points, const OutputType output) {
        std::vector<vec> data;
        for(const auto& point : points)
            for(const auto& sample : point.sec_int_pt) suanpan::append_to(data, sample.material->record(output));
        return data;
    }
} // namespace suanpan::element

#endif
