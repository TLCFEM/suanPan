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
 * @file vtkCommon.h
 * @brief Shared helpers for VTK interpolation and extrapolation.
 *
 * @author tlc
 * @date 25/12/2026
 * @version 0.1.0
 * @addtogroup Visualisation
 * @{
 */

#pragma once

#ifdef SUANPAN_VTK

#include <Toolbox/shape.h>
#include <suanPan.h>
#include <vtkPolygon.h>
#include <vtkSmartPointer.h>

namespace suanpan::vtk {
    /**
     * Create an empty polygon cell with a fixed number of points.
     *
     * vtkPolygon does not know its number of points until it is told so.  The
     * number must be set before vtkBase::Setup assigns the point ids.
     */
    inline vtkSmartPointer<vtkPolygon> make_polygon(const unsigned num_point) {
        auto cell = vtkSmartPointer<vtkPolygon>::New();
        cell->GetPoints()->SetNumberOfPoints(num_point);
        cell->GetPointIds()->SetNumberOfIds(num_point);
        return cell;
    }

    /**
     * Local coordinates of the standard four- to eight-node quadrilateral.
     * The ordering follows suanpan::shape::quad.
     */
    inline mat quad_node_coordinate(const unsigned num_node) {
        mat coordinate(num_node, 2);

        coordinate.row(0) = {-1., -1.};
        coordinate.row(1) = {1., -1.};
        coordinate.row(2) = {1., 1.};
        coordinate.row(3) = {-1., 1.};

        if(num_node > 4) coordinate.row(4) = {0., -1.};
        if(num_node > 5) coordinate.row(5) = {1., 0.};
        if(num_node > 6) coordinate.row(6) = {0., 1.};
        if(num_node > 7) coordinate.row(7) = {-1., 0.};

        return coordinate;
    }

    /**
     * Bilinear or biquadratic basis evaluated at the given local coordinates,
     * one point per row.
     */
    inline mat quad_basis(const mat& coor, const unsigned order) {
        mat A(coor.n_rows, 2 == order ? 9u : 4u);

        for(uword I{0}; I < coor.n_rows; ++I) {
            const vec C = coor.row(I).t();
            A.row(I) = 2 == order ? suanpan::interpolation::quadratic(C) : suanpan::interpolation::linear(C);
        }

        return A;
    }

    /**
     * Trilinear basis evaluated at the given local coordinates, one point per
     * row.  The 3D overload of suanpan::interpolation::linear provides the
     * eight polynomial terms, so no separate hexahedral basis is kept here.
     */
    inline mat hex_basis(const mat& coor) {
        mat A(coor.n_rows, 8u);

        for(uword I{0}; I < coor.n_rows; ++I) {
            const vec C = coor.row(I).t();
            A.row(I) = suanpan::interpolation::linear(C);
        }

        return A;
    }

    /**
     * Local coordinates of the standard eight-node hexahedron, following the
     * node order of suanPan's hexahedral elements.
     */
    inline mat hex_node_coordinate() {
        mat coordinate(8, 3);

        coordinate.row(0) = {-1., -1., -1.};
        coordinate.row(1) = {1., -1., -1.};
        coordinate.row(2) = {1., 1., -1.};
        coordinate.row(3) = {-1., 1., -1.};
        coordinate.row(4) = {-1., -1., 1.};
        coordinate.row(5) = {1., -1., 1.};
        coordinate.row(6) = {1., 1., 1.};
        coordinate.row(7) = {-1., 1., 1.};

        return coordinate;
    }

    /**
     * Local coordinates of the standard twenty-node serendipity hexahedron.
     * The order matches suanpan::shape::cube and VTK_QUADRATIC_HEXAHEDRON:
     * eight corners, twelve horizontal and vertical edge midpoints.
     */
    inline mat hex20_node_coordinate() {
        mat coordinate(20, 3);

        coordinate.row(0) = {-1., -1., -1.};
        coordinate.row(1) = {1., -1., -1.};
        coordinate.row(2) = {1., 1., -1.};
        coordinate.row(3) = {-1., 1., -1.};
        coordinate.row(4) = {-1., -1., 1.};
        coordinate.row(5) = {1., -1., 1.};
        coordinate.row(6) = {1., 1., 1.};
        coordinate.row(7) = {-1., 1., 1.};
        coordinate.row(8) = {0., -1., -1.};
        coordinate.row(9) = {1., 0., -1.};
        coordinate.row(10) = {0., 1., -1.};
        coordinate.row(11) = {-1., 0., -1.};
        coordinate.row(12) = {0., -1., 1.};
        coordinate.row(13) = {1., 0., 1.};
        coordinate.row(14) = {0., 1., 1.};
        coordinate.row(15) = {-1., 0., 1.};
        coordinate.row(16) = {-1., -1., 0.};
        coordinate.row(17) = {1., -1., 0.};
        coordinate.row(18) = {1., 1., 0.};
        coordinate.row(19) = {-1., 1., 0.};

        return coordinate;
    }

    /**
     * Twenty-node serendipity basis evaluated at the given local coordinates,
     * one point per row.
     */
    inline mat hex20_basis(const mat& coor) {
        mat A(coor.n_rows, 20u);

        for(uword I{0}; I < coor.n_rows; ++I) {
            const vec C = coor.row(I).t();
            A.row(I) = suanpan::shape::cube(C, 0, 20);
        }

        return A;
    }

    /**
     * Parent coordinates of the standard three-node triangle.
     */
    inline mat triangle_node_coordinate(const unsigned num_node) {
        mat coordinate(num_node, 2);

        coordinate.row(0) = {0., 0.};
        coordinate.row(1) = {1., 0.};
        coordinate.row(2) = {0., 1.};

        if(num_node > 3) coordinate.row(3) = {.5, 0.};
        if(num_node > 4) coordinate.row(4) = {.5, .5};
        if(num_node > 5) coordinate.row(5) = {0., .5};

        return coordinate;
    }

    /**
     * Six-term triangle polynomial basis in the parent coordinates
     * {1, x, y, xy, x^2, y^2}, one point per row.
     */
    inline mat triangle_basis(const mat& local) {
        mat A(local.n_rows, 6u);

        for(uword I{0}; I < local.n_rows; ++I) {
            const vec C = local.row(I).t();
            A.row(I) = suanpan::shape::triangle(C, 0);
        }

        return A;
    }

    /**
     * Map global two-dimensional points to the parent coordinates of a
     * triangle.  The first three rows of the node coordinates define the
     * linear triangle, so midside nodes of a six-node element are mapped with
     * the same isoparametric approximation that the element uses for its
     * geometry.
     */
    inline mat triangle_local_coordinate(const mat& coor, const mat& node_coor) {
        if(0 == coor.n_rows || 2 != coor.n_cols || node_coor.n_rows < 3 || 2 != node_coor.n_cols) return {};

        mat transform(3, 3);
        transform.col(0).ones();
        transform.cols(1, 2) = node_coor.rows(0, 2);

        mat inverse;
        if(!inv(inverse, transform)) return {};

        mat local(coor.n_rows, 2);
        for(uword I{0}; I < coor.n_rows; ++I) {
            const vec parent = inverse * vec{1., coor(I, 0), coor(I, 1)};
            local(I, 0) = parent(1);
            local(I, 1) = parent(2);
        }

        return local;
    }

    /**
     * Select the columns of a Vandermonde matrix that are linearly independent.
     *
     * Reduced and selective integration rules provide fewer points than the
     * full rule. Only the basis functions that can actually be determined by
     * the available points are kept, which avoids solving a rank deficient
     * system.
     */
    inline uvec select_basis(const mat& A) {
        std::vector<uword> keep;

        if(0 == A.n_rows || 0 == A.n_cols) return {};

        mat M;
        uword current_rank{0};

        for(uword J{0}; J < A.n_cols; ++J) {
            const mat candidate = 0 == M.n_elem ? mat(A.col(J)) : join_rows(M, mat(A.col(J)));
            const auto candidate_rank = rank(candidate);
            if(candidate_rank <= current_rank) continue;
            M = candidate;
            current_rank = candidate_rank;
            keep.emplace_back(J);
        }

        return uvec(keep);
    }

    /**
     * Least-squares extrapolation of integration point data to a set of target
     * points.
     *
     * @param A_ip basis evaluated at the integration points, one point per row.
     * @param A_node basis evaluated at the target points, one point per row.
     * @param int_data integration point data, one point per column.
     * @return a matrix with one column per target point, or an empty matrix
     *         when the system cannot be solved.
     */
    inline mat extrapolate(const mat& A_ip, const mat& A_node, const mat& int_data) {
        if(0 == A_ip.n_rows || A_ip.n_rows != int_data.n_cols || 0 == A_node.n_rows || A_ip.n_cols != A_node.n_cols) return {};

        const auto keep = select_basis(A_ip);
        if(0 == keep.n_elem) return {};

        const mat A = A_ip.cols(keep);
        const mat B = int_data.t();

        mat X;
        if(A.n_rows == A.n_cols) {
            if(!solve(X, A, B)) X.reset();
        }
        else X = pinv(A) * B;
        if(X.n_rows != A.n_cols || X.n_cols != B.n_cols) return {};

        return (A_node.cols(keep) * X).t();
    }

    /**
     * Extrapolate integration point data to the nodes of a two-dimensional
     * quadrilateral.
     *
     * @param int_coor integration point coordinates, one point per row.
     * @param int_data integration point data, one point per column.
     * @param num_node number of nodes of the target element.
     * @param order interpolation order, one for bilinear and two for
     *              biquadratic.
     * @return a 6-by-num_node matrix in which each column corresponds to a
     *         node, or an empty matrix when the system cannot be solved.
     */
    inline mat extrapolate_quad(const mat& int_coor, const mat& int_data, const unsigned num_node, const unsigned order) {
        if(0 == int_coor.n_rows || 2 != int_coor.n_cols || int_coor.n_rows != int_data.n_cols || 0 == num_node) return {};

        return extrapolate(quad_basis(int_coor, order), quad_basis(quad_node_coordinate(num_node), order), int_data);
    }

    /**
     * Extrapolate integration point data to the eight nodes of a hexahedron.
     */
    inline mat extrapolate_hex(const mat& int_coor, const mat& int_data) {
        if(0 == int_coor.n_rows || 3 != int_coor.n_cols || int_coor.n_rows != int_data.n_cols) return {};

        return extrapolate(hex_basis(int_coor), hex_basis(hex_node_coordinate()), int_data);
    }

    /**
     * Extrapolate integration point data to the twenty nodes of a serendipity
     * hexahedron.  The targets are the nodes themselves, so their basis is the
     * identity matrix of the nodal shape functions.
     */
    inline mat extrapolate_hex20(const mat& int_coor, const mat& int_data) {
        if(0 == int_coor.n_rows || 3 != int_coor.n_cols || int_coor.n_rows != int_data.n_cols) return {};

        const mat A_ip = hex20_basis(int_coor);

        // A reduced two-by-two-by-two rule carries eight independent samples,
        // which cannot determine the twenty serendipity modes. The trilinear
        // field is the richest one such a rule represents, so evaluate it at
        // all twenty nodes instead of a rank-deficient serendipity fit.
        if(rank(A_ip) < 20) return extrapolate(hex_basis(int_coor), hex_basis(hex20_node_coordinate()), int_data);

        return extrapolate(A_ip, mat(eye(20, 20)), int_data);
    }

    /**
     * Extrapolate integration point data to the nodes of a triangle.  The
     * integration point coordinates and the node coordinates are both given in
     * the global two-dimensional system used by the element.
     */
    inline mat extrapolate_triangle(const mat& int_coor, const mat& int_data, const mat& node_coor) {
        if(0 == int_coor.n_rows || 2 != int_coor.n_cols || int_coor.n_rows != int_data.n_cols || node_coor.n_rows < 3 || 2 != node_coor.n_cols) return {};

        const mat int_local = triangle_local_coordinate(int_coor, node_coor);
        const mat node_local = triangle_local_coordinate(node_coor, node_coor);
        if(int_local.is_empty() || node_local.is_empty()) return {};

        return extrapolate(triangle_basis(int_local), triangle_basis(node_local), int_data);
    }
} // namespace suanpan::vtk

#endif

//! @}
