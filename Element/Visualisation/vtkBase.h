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
 * @class vtkBase
 * @brief The vtkBase class.
 *
 * @author tlc
 * @date 28/07/2018
 * @version 0.1.3
 * @file vtkBase.h
 * @addtogroup Visualisation
 * @{
 */

#pragma once

#ifdef SUANPAN_VTK
#include <vtkCell.h>
#include <vtkPoints.h>
#include <vtkPolygon.h>
#include <vtkSmartPointer.h>
#endif

enum class OutputType;

class vtkBase {
#ifdef SUANPAN_VTK
    [[nodiscard]] virtual vtkSmartPointer<vtkCell> GetCell() const { return nullptr; }

protected:
    /**
     * Optional permutation that maps the VTK point index to the element node
     * index. It is required by cells whose point order differs from the
     * element node order, for example the polygon representation of
     * serendipity elements.
     */
    [[nodiscard]] virtual uvec GetCellPointOrder() const { return {}; }

public:
    vtkBase() = default;
    virtual ~vtkBase() = default;

    [[nodiscard]] vtkSmartPointer<vtkCell> Setup(const uvec& encoding) const {
        auto cell = GetCell();
        if(!cell) return nullptr;

        const auto num_point = static_cast<uword>(cell->GetNumberOfPoints());
        const auto order = GetCellPointOrder();

        if((order.n_elem != 0 && order.n_elem != num_point) || num_point != encoding.n_elem) return nullptr;

        for(uword I{0}; I < num_point; ++I) {
            const auto node = order.n_elem == 0 ? I : order(I);
            if(node >= encoding.n_elem) return nullptr;
            cell->GetPointIds()->SetId(static_cast<vtkIdType>(I), static_cast<vtkIdType>(encoding(node)));
        }

        return cell;
    }

    /**
     * Get elemental data for VTK output.
     * Produce a 6-by-n matrix, where n is the number of nodes of the element.
     * Each column represents the data of the corresponding node.
     * Extrapolation may be needed for certain element types.
     *
     * @return A 6-by-n matrix, where n is the number of nodes of the element.
     */
    virtual mat GetData(OutputType) { return {}; }

    virtual mat GetDeformation(double) { return {}; }
#endif
};

#ifdef SUANPAN_VTK
namespace suanpan::vtk {
    /**
     * Create an empty polygon cell with a fixed number of points.
     *
     * vtkPolygon does not know its number of points until it is told so. The
     * number must be set before vtkBase::Setup assigns the point ids.
     */
    inline vtkSmartPointer<vtkPolygon> make_polygon(const unsigned num_point) {
        auto cell = vtkSmartPointer<vtkPolygon>::New();
        cell->GetPoints()->SetNumberOfPoints(num_point);
        cell->GetPointIds()->SetNumberOfIds(num_point);
        return cell;
    }
} // namespace suanpan::vtk
#endif

//! @}
