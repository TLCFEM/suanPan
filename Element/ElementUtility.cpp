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
 * @fn ElementUtility
 * @brief Common helper functions shared by element implementations.
 *
 * @author tlc
 * @date 30/12/2026
 * @version 0.1.0
 * @file ElementUtility.cpp
 * @addtogroup Utility
 * @ingroup Element
 * @{
 */

#include "ElementUtility.h"

#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

// Engineering strain order: xx, yy, xy.
sp_mat suanpan::element::form_plane_b_matrix(const mat& gradient) {
    sp_mat strain(3, 2 * gradient.n_cols);
    for(uword i = 0; i < gradient.n_cols; ++i) {
        const auto x = 2 * i, y = x + 1;
        strain(0, x) = strain(2, y) = gradient(0, i);
        strain(2, x) = strain(1, y) = gradient(1, i);
    }
    return strain;
}

// Engineering strain order: xx, yy, zz, xy, yz, zx.
sp_mat suanpan::element::form_solid_b_matrix(const mat& gradient) {
    sp_mat strain(6, 3 * gradient.n_cols);
    for(uword i = 0; i < gradient.n_cols; ++i) {
        const auto x = 3 * i, y = x + 1, z = x + 2;
        strain(0, x) = strain(3, y) = strain(5, z) = gradient(0, i);
        strain(3, x) = strain(1, y) = strain(4, z) = gradient(1, i);
        strain(5, x) = strain(4, y) = strain(2, z) = gradient(2, i);
    }
    return strain;
}

// MITC4 interpolates the covariant transverse shear from edge midpoints.
// This retains the bilinear deflection mode without locking thin plates.
mat suanpan::element::quad_shear_stiffness(const mat& coor) {
    const auto edge_shear = [&](const vec& point, const unsigned direction) {
        const auto n = shape::quad<Order::FUN>(point);
        const rowvec dn = shape::quad<Order::DER>(point).row(direction);
        const rowvec tangent = dn * coor;
        rowvec shear(12);
        for(unsigned I{0}; I < 4; ++I) {
            shear(3 * I) = dn(I);
            shear(3 * I + 1) = tangent(1) * n(I);
            shear(3 * I + 2) = -tangent(0) * n(I);
        }
        return shear;
    };

    const auto bottom = edge_shear({0., -1.}, 0);
    const auto top = edge_shear({0., 1.}, 0);
    const auto left = edge_shear({-1., 0.}, 1);
    const auto right = edge_shear({1., 0.}, 1);

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);
    mat stiffness(12, 12, fill::zeros), shear(2, 12);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        const vec point = plan.coor(I).t();
        const mat jacob = shape::quad<Order::DER>(point) * coor;
        shear.row(0) = .5 * ((1. - point(1)) * bottom + (1. + point(1)) * top);
        shear.row(1) = .5 * ((1. - point(0)) * left + (1. + point(0)) * right);
        const mat strain = solve(jacob, shear);
        stiffness += plan.weight(I) * det(jacob) * strain.t() * strain;
    }
    return stiffness;
}

const mat& suanpan::element::quad_isoparametric_mapping() {
    static const mat mapping = [] {
        mat t_mapping(4, 4);
        t_mapping.fill(.25);
        t_mapping(1, 0) = t_mapping(1, 3) = t_mapping(2, 0) = t_mapping(2, 1) = t_mapping(3, 1) = t_mapping(3, 3) = -.25;
        return t_mapping;
    }();

    return mapping;
}

mat suanpan::element::form_strain_transformation(const mat& jacobian) {
    mat trans_mat(3, 3);

    trans_mat(0, 0) = jacobian(0, 0) * jacobian(0, 0);
    trans_mat(1, 0) = jacobian(0, 1) * jacobian(0, 1);
    trans_mat(2, 0) = jacobian(0, 0) * jacobian(0, 1);

    trans_mat(0, 1) = jacobian(1, 0) * jacobian(1, 0);
    trans_mat(1, 1) = jacobian(1, 1) * jacobian(1, 1);
    trans_mat(2, 1) = jacobian(1, 0) * jacobian(1, 1);

    trans_mat(0, 2) = 2. * jacobian(0, 0) * jacobian(1, 0);
    trans_mat(1, 2) = 2. * jacobian(1, 0) * jacobian(1, 1);
    trans_mat(2, 2) = jacobian(0, 0) * jacobian(1, 1) + jacobian(0, 1) * jacobian(1, 0);

    return trans_mat;
}

mat suanpan::element::form_drilling_shape_function(const vec& coor, const vec& lxy) {
    mat poly(2, 12, fill::zeros);

    auto &X = coor(0), &Y = coor(1);

    auto &LX1 = lxy(0), &LX2 = lxy(1), &LX3 = lxy(2), &LX4 = lxy(3);
    auto &LY1 = lxy(4), &LY2 = lxy(5), &LY3 = lxy(6), &LY4 = lxy(7);

    const auto XX = X * X - 1., YY = Y * Y - 1., YP = 1. + Y, YM = 1. - Y, XP = 1. + X, XM = 1. - X;

    poly(0, 2) = LX1 * XX * YM - LX4 * YY * XM;
    poly(0, 5) = LX2 * YY * XP - LX1 * XX * YM;
    poly(0, 8) = LX3 * XX * YP - LX2 * YY * XP;
    poly(0, 11) = LX4 * YY * XM - LX3 * XX * YP;
    poly(1, 2) = LY1 * XX * YM - LY4 * YY * XM;
    poly(1, 5) = LY2 * YY * XP - LY1 * XX * YM;
    poly(1, 8) = LY3 * XX * YP - LY2 * YY * XP;
    poly(1, 11) = LY4 * YY * XM - LY3 * XX * YP;

    return poly /= 16.;
}

mat suanpan::element::form_drilling_shape_derivative(const vec& coor, const vec& lxy) {
    mat poly(2, 8);

    auto &X = coor(0), &Y = coor(1);

    auto &LX1 = lxy(0), &LX2 = lxy(1), &LX3 = lxy(2), &LX4 = lxy(3);
    auto &LY1 = lxy(4), &LY2 = lxy(5), &LY3 = lxy(6), &LY4 = lxy(7);

    const auto X2 = 2. * X, Y2 = 2. * Y, XP = X + 1., XM = X - 1., YP = Y + 1., YM = Y - 1.;

    poly(0, 0) = +YM * (LX4 * YP - LX1 * X2);
    poly(0, 1) = +YM * (LX2 * YP + LX1 * X2);
    poly(0, 2) = -YP * (LX2 * YM - LX3 * X2);
    poly(0, 3) = -YP * (LX4 * YM + LX3 * X2);
    poly(0, 4) = +YM * (LY4 * YP - LY1 * X2);
    poly(0, 5) = +YM * (LY2 * YP + LY1 * X2);
    poly(0, 6) = -YP * (LY2 * YM - LY3 * X2);
    poly(0, 7) = -YP * (LY4 * YM + LY3 * X2);
    poly(1, 0) = -XM * (LX1 * XP - LX4 * Y2);
    poly(1, 1) = +XP * (LX1 * XM + LX2 * Y2);
    poly(1, 2) = +XP * (LX3 * XM - LX2 * Y2);
    poly(1, 3) = -XM * (LX3 * XP + LX4 * Y2);
    poly(1, 4) = -XM * (LY1 * XP - LY4 * Y2);
    poly(1, 5) = +XP * (LY1 * XM + LY2 * Y2);
    poly(1, 6) = +XP * (LY3 * XM - LY2 * Y2);
    poly(1, 7) = -XM * (LY3 * XP + LY4 * Y2);

    return poly /= 16.;
}

mat suanpan::element::form_drilling_b_matrix(const mat& pn_pxy, const mat& pnt_pxy) {
    mat poly(3, 12, fill::zeros);

    for(unsigned J = 0, K = 0, L = 1, M = 2, N = 4; J < 4u; ++J, K += 3, L += 3, M += 3, ++N) {
        poly(0, K) = poly(2, L) = pn_pxy(0, J);
        poly(2, K) = poly(1, L) = pn_pxy(1, J);
        poly(0, M) = pnt_pxy(0, J);
        poly(1, M) = pnt_pxy(1, N);
        poly(2, M) = pnt_pxy(0, N) + pnt_pxy(1, J);
    }

    return poly;
}

vec suanpan::element::form_stress_mode(const double X, const double Y) { return vec{0., X, Y, X * Y}; }

mat suanpan::element::form_triangle_coordinate_matrix(const mat& C) {
    const auto &X1 = C(0, 0), &X2 = C(1, 0), &X3 = C(2, 0), &Y1 = C(0, 1), &Y2 = C(1, 1), &Y3 = C(2, 1);

    mat coor(6, 6);

    coor.col(0).fill(1.);
    coor(0, 1) = X1;
    coor(1, 1) = X2;
    coor(2, 1) = X3;
    coor(3, 1) = .5 * (X1 + X2);
    coor(4, 1) = .5 * (X2 + X3);
    coor(5, 1) = .5 * (X3 + X1);
    coor(0, 2) = Y1;
    coor(1, 2) = Y2;
    coor(2, 2) = Y3;
    coor(3, 2) = .5 * (Y1 + Y2);
    coor(4, 2) = .5 * (Y2 + Y3);
    coor(5, 2) = .5 * (Y3 + Y1);
    coor.col(3) = coor.col(1) % coor.col(2);
    coor.col(4) = square(coor.col(1));
    coor.col(5) = square(coor.col(2));

    return coor;
}

std::pair<mat::fixed<6, 9>, mat::fixed<6, 9>> suanpan::element::form_triangle_membrane_interpolation(const mat& C) {
    const auto &X1 = C(0, 0), &X2 = C(1, 0), &X3 = C(2, 0), &Y1 = C(0, 1), &Y2 = C(1, 1), &Y3 = C(2, 1);

    mat::fixed<6, 9> BMX(fill::zeros), BMY(fill::zeros);

    BMX(0, 0) = BMX(1, 3) = BMX(2, 6) = 1.;
    BMX(3, 0) = BMX(3, 3) = BMX(4, 3) = BMX(4, 6) = BMX(5, 6) = BMX(5, 0) = .5;
    BMX(3, 2) = -(BMX(3, 5) = .125 * (Y2 - Y1));
    BMX(4, 5) = -(BMX(4, 8) = .125 * (Y3 - Y2));
    BMX(5, 8) = -(BMX(5, 2) = .125 * (Y1 - Y3));

    BMY(0, 1) = BMY(1, 4) = BMY(2, 7) = 1.;
    BMY(3, 1) = BMY(3, 4) = BMY(4, 4) = BMY(4, 7) = BMY(5, 7) = BMY(5, 1) = .5;
    BMY(3, 5) = -(BMY(3, 2) = .125 * (X2 - X1));
    BMY(4, 8) = -(BMY(4, 5) = .125 * (X3 - X2));
    BMY(5, 2) = -(BMY(5, 8) = .125 * (X1 - X3));

    return {BMX, BMY};
}

std::pair<mat::fixed<6, 9>, mat::fixed<6, 9>> suanpan::element::form_triangle_plate_interpolation(const mat& C) {
    const auto &X1 = C(0, 0), &X2 = C(1, 0), &X3 = C(2, 0), &Y1 = C(0, 1), &Y2 = C(1, 1), &Y3 = C(2, 1);

    const auto DX4 = X2 - X1, DX5 = X3 - X2, DX6 = X1 - X3;
    const auto DY4 = Y2 - Y1, DY5 = Y3 - Y2, DY6 = Y1 - Y3;

    const auto L4 = std::hypot(DX4, DY4);
    const auto L5 = std::hypot(DX5, DY5);
    const auto L6 = std::hypot(DX6, DY6);

    const auto C4 = DY4 / L4, C5 = DY5 / L5, C6 = DY6 / L6;
    const auto S4 = -DX4 / L4, S5 = -DX5 / L5, S6 = -DX6 / L6;

    mat::fixed<6, 9> BX(fill::zeros), BY(fill::zeros);

    BX(0, 2) = BX(1, 5) = BX(2, 8) = 1.;

    BX(3, 0) = -(BX(3, 3) = 1.5 * S4 / L4);
    BX(3, 4) = BX(3, 1) = -.75 * C4 * S4;
    BX(3, 5) = BX(3, 2) = .5 * C4 * C4 - .25 * S4 * S4;

    BX(4, 3) = -(BX(4, 6) = 1.5 * S5 / L5);
    BX(4, 4) = BX(4, 7) = -.75 * C5 * S5;
    BX(4, 5) = BX(4, 8) = .5 * C5 * C5 - .25 * S5 * S5;

    BX(5, 6) = -(BX(5, 0) = 1.5 * S6 / L6);
    BX(5, 1) = BX(5, 7) = -.75 * C6 * S6;
    BX(5, 2) = BX(5, 8) = .5 * C6 * C6 - .25 * S6 * S6;

    BY(0, 1) = BY(1, 4) = BY(2, 7) = -1.;

    BY(3, 3) = -(BY(3, 0) = 1.5 * C4 / L4);
    BY(3, 1) = BY(3, 4) = .25 * C4 * C4 - .5 * S4 * S4;
    BY(3, 2) = BY(3, 5) = .75 * C4 * S4;

    BY(4, 6) = -(BY(4, 3) = 1.5 * C5 / L5);
    BY(4, 4) = BY(4, 7) = .25 * C5 * C5 - .5 * S5 * S5;
    BY(4, 5) = BY(4, 8) = .75 * C5 * S5;

    BY(5, 0) = -(BY(5, 6) = 1.5 * C6 / L6);
    BY(5, 1) = BY(5, 7) = .25 * C6 * C6 - .5 * S6 * S6;
    BY(5, 2) = BY(5, 8) = .75 * C6 * S6;

    return {BX, BY};
}

std::pair<mat::fixed<8, 12>, mat::fixed<8, 12>> suanpan::element::form_quad_plate_interpolation(const mat& C) {
    const auto &X1 = C(0, 0), &X2 = C(1, 0), &X3 = C(2, 0), &X4 = C(3, 0);
    const auto &Y1 = C(0, 1), &Y2 = C(1, 1), &Y3 = C(2, 1), &Y4 = C(3, 1);

    const auto DX5 = X2 - X1, DX6 = X3 - X2, DX7 = X4 - X3, DX8 = X1 - X4;
    const auto DY5 = Y2 - Y1, DY6 = Y3 - Y2, DY7 = Y4 - Y3, DY8 = Y1 - Y4;

    const auto L5 = std::hypot(DX5, DY5);
    const auto L6 = std::hypot(DX6, DY6);
    const auto L7 = std::hypot(DX7, DY7);
    const auto L8 = std::hypot(DX8, DY8);

    const auto C5 = DY5 / L5, C6 = DY6 / L6, C7 = DY7 / L7, C8 = DY8 / L8;
    const auto S5 = -DX5 / L5, S6 = -DX6 / L6, S7 = -DX7 / L7, S8 = -DX8 / L8;

    mat::fixed<8, 12> BX(fill::zeros), BY(fill::zeros);

    BX(0, 2) = BX(1, 5) = BX(2, 8) = BX(3, 11) = 1.;

    BX(4, 0) = -(BX(4, 3) = 1.5 * S5 / L5);
    BX(4, 4) = BX(4, 1) = -.75 * C5 * S5;
    BX(4, 5) = BX(4, 2) = .5 * C5 * C5 - .25 * S5 * S5;

    BX(5, 3) = -(BX(5, 6) = 1.5 * S6 / L6);
    BX(5, 7) = BX(5, 4) = -.75 * C6 * S6;
    BX(5, 8) = BX(5, 5) = .5 * C6 * C6 - .25 * S6 * S6;

    BX(6, 6) = -(BX(6, 9) = 1.5 * S7 / L7);
    BX(6, 10) = BX(6, 7) = -.75 * C7 * S7;
    BX(6, 11) = BX(6, 8) = .5 * C7 * C7 - .25 * S7 * S7;

    BX(7, 9) = -(BX(7, 0) = 1.5 * S8 / L8);
    BX(7, 1) = BX(7, 10) = -.75 * C8 * S8;
    BX(7, 2) = BX(7, 11) = .5 * C8 * C8 - .25 * S8 * S8;

    BY(0, 1) = BY(1, 4) = BY(2, 7) = BY(3, 10) = -1.;

    BY(4, 3) = -(BY(4, 0) = 1.5 * C5 / L5);
    BY(4, 4) = BY(4, 1) = .25 * C5 * C5 - .5 * S5 * S5;
    BY(4, 5) = BY(4, 2) = .75 * C5 * S5;

    BY(5, 6) = -(BY(5, 3) = 1.5 * C6 / L6);
    BY(5, 7) = BY(5, 4) = .25 * C6 * C6 - .5 * S6 * S6;
    BY(5, 8) = BY(5, 5) = .75 * C6 * S6;

    BY(6, 9) = -(BY(6, 6) = 1.5 * C7 / L7);
    BY(6, 10) = BY(6, 7) = .25 * C7 * C7 - .5 * S7 * S7;
    BY(6, 11) = BY(6, 8) = .75 * C7 * S7;

    BY(7, 0) = -(BY(7, 9) = 1.5 * C8 / L8);
    BY(7, 1) = BY(7, 10) = .25 * C8 * C8 - .5 * S8 * S8;
    BY(7, 2) = BY(7, 11) = .75 * C8 * S8;

    return {BX, BY};
}

namespace {
    template<typename T> void accumulate_quad_stiffness_impl(mat& K, const mat& D, const T& N, const double F) {
        const auto D11 = F * D(0, 0);
        const auto D12 = F * D(0, 1);
        const auto D13 = F * D(0, 2);
        const auto D21 = F * D(1, 0);
        const auto D22 = F * D(1, 1);
        const auto D23 = F * D(1, 2);
        const auto D31 = F * D(2, 0);
        const auto D32 = F * D(2, 1);
        const auto D33 = F * D(2, 2);

        const auto& NX1 = N(0, 0);
        const auto& NY1 = N(1, 1);
        const auto& NX2 = N(0, 2);
        const auto& NY2 = N(1, 3);
        const auto& NX3 = N(0, 4);
        const auto& NY3 = N(1, 5);
        const auto& NX4 = N(0, 6);
        const auto& NY4 = N(1, 7);

        const auto D11NX1 = D11 * NX1;
        const auto D11NX2 = D11 * NX2;
        const auto D11NX3 = D11 * NX3;
        const auto D11NX4 = D11 * NX4;

        const auto D12NX1 = D12 * NX1;
        const auto D12NX2 = D12 * NX2;
        const auto D12NX3 = D12 * NX3;
        const auto D12NX4 = D12 * NX4;

        const auto D13NX1 = D13 * NX1;
        const auto D13NX2 = D13 * NX2;
        const auto D13NX3 = D13 * NX3;
        const auto D13NX4 = D13 * NX4;

        const auto D21NY1 = D21 * NY1;
        const auto D21NY2 = D21 * NY2;
        const auto D21NY3 = D21 * NY3;
        const auto D21NY4 = D21 * NY4;

        const auto D22NY1 = D22 * NY1;
        const auto D22NY2 = D22 * NY2;
        const auto D22NY3 = D22 * NY3;
        const auto D22NY4 = D22 * NY4;

        const auto D23NY1 = D23 * NY1;
        const auto D23NY2 = D23 * NY2;
        const auto D23NY3 = D23 * NY3;
        const auto D23NY4 = D23 * NY4;

        const auto D31NX1 = D31 * NX1;
        const auto D31NX2 = D31 * NX2;
        const auto D31NX3 = D31 * NX3;
        const auto D31NX4 = D31 * NX4;
        const auto D31NY1 = D31 * NY1;
        const auto D31NY2 = D31 * NY2;
        const auto D31NY3 = D31 * NY3;
        const auto D31NY4 = D31 * NY4;

        const auto D32NX1 = D32 * NX1;
        const auto D32NX2 = D32 * NX2;
        const auto D32NX3 = D32 * NX3;
        const auto D32NX4 = D32 * NX4;
        const auto D32NY1 = D32 * NY1;
        const auto D32NY2 = D32 * NY2;
        const auto D32NY3 = D32 * NY3;
        const auto D32NY4 = D32 * NY4;

        const auto D33NX1 = D33 * NX1;
        const auto D33NX2 = D33 * NX2;
        const auto D33NX3 = D33 * NX3;
        const auto D33NX4 = D33 * NX4;
        const auto D33NY1 = D33 * NY1;
        const auto D33NY2 = D33 * NY2;
        const auto D33NY3 = D33 * NY3;
        const auto D33NY4 = D33 * NY4;

        const auto D11NX1D31NY1 = D11NX1 + D31NY1;
        const auto D13NX1D33NY1 = D13NX1 + D33NY1;
        const auto D12NX1D32NY1 = D12NX1 + D32NY1;
        const auto D31NX1D21NY1 = D31NX1 + D21NY1;
        const auto D33NX1D23NY1 = D33NX1 + D23NY1;
        const auto D32NX1D22NY1 = D32NX1 + D22NY1;
        const auto D11NX2D31NY2 = D11NX2 + D31NY2;
        const auto D13NX2D33NY2 = D13NX2 + D33NY2;
        const auto D12NX2D32NY2 = D12NX2 + D32NY2;
        const auto D31NX2D21NY2 = D31NX2 + D21NY2;
        const auto D33NX2D23NY2 = D33NX2 + D23NY2;
        const auto D32NX2D22NY2 = D32NX2 + D22NY2;
        const auto D11NX3D31NY3 = D11NX3 + D31NY3;
        const auto D13NX3D33NY3 = D13NX3 + D33NY3;
        const auto D12NX3D32NY3 = D12NX3 + D32NY3;
        const auto D31NX3D21NY3 = D31NX3 + D21NY3;
        const auto D33NX3D23NY3 = D33NX3 + D23NY3;
        const auto D32NX3D22NY3 = D32NX3 + D22NY3;
        const auto D11NX4D31NY4 = D11NX4 + D31NY4;
        const auto D13NX4D33NY4 = D13NX4 + D33NY4;
        const auto D12NX4D32NY4 = D12NX4 + D32NY4;
        const auto D31NX4D21NY4 = D31NX4 + D21NY4;
        const auto D33NX4D23NY4 = D33NX4 + D23NY4;
        const auto D32NX4D22NY4 = D32NX4 + D22NY4;

        K(0, 0) += NX1 * D11NX1D31NY1 + NY1 * D13NX1D33NY1;
        K(0, 1) += NX1 * D13NX1D33NY1 + NY1 * D12NX1D32NY1;
        K(0, 2) += NX2 * D11NX1D31NY1 + NY2 * D13NX1D33NY1;
        K(0, 3) += NX2 * D13NX1D33NY1 + NY2 * D12NX1D32NY1;
        K(0, 4) += NX3 * D11NX1D31NY1 + NY3 * D13NX1D33NY1;
        K(0, 5) += NX3 * D13NX1D33NY1 + NY3 * D12NX1D32NY1;
        K(0, 6) += NX4 * D11NX1D31NY1 + NY4 * D13NX1D33NY1;
        K(0, 7) += NX4 * D13NX1D33NY1 + NY4 * D12NX1D32NY1;
        K(1, 0) += NX1 * D31NX1D21NY1 + NY1 * D33NX1D23NY1;
        K(1, 1) += NX1 * D33NX1D23NY1 + NY1 * D32NX1D22NY1;
        K(1, 2) += NX2 * D31NX1D21NY1 + NY2 * D33NX1D23NY1;
        K(1, 3) += NX2 * D33NX1D23NY1 + NY2 * D32NX1D22NY1;
        K(1, 4) += NX3 * D31NX1D21NY1 + NY3 * D33NX1D23NY1;
        K(1, 5) += NX3 * D33NX1D23NY1 + NY3 * D32NX1D22NY1;
        K(1, 6) += NX4 * D31NX1D21NY1 + NY4 * D33NX1D23NY1;
        K(1, 7) += NX4 * D33NX1D23NY1 + NY4 * D32NX1D22NY1;
        K(2, 0) += NX1 * D11NX2D31NY2 + NY1 * D13NX2D33NY2;
        K(2, 1) += NX1 * D13NX2D33NY2 + NY1 * D12NX2D32NY2;
        K(2, 2) += NX2 * D11NX2D31NY2 + NY2 * D13NX2D33NY2;
        K(2, 3) += NX2 * D13NX2D33NY2 + NY2 * D12NX2D32NY2;
        K(2, 4) += NX3 * D11NX2D31NY2 + NY3 * D13NX2D33NY2;
        K(2, 5) += NX3 * D13NX2D33NY2 + NY3 * D12NX2D32NY2;
        K(2, 6) += NX4 * D11NX2D31NY2 + NY4 * D13NX2D33NY2;
        K(2, 7) += NX4 * D13NX2D33NY2 + NY4 * D12NX2D32NY2;
        K(3, 0) += NX1 * D31NX2D21NY2 + NY1 * D33NX2D23NY2;
        K(3, 1) += NX1 * D33NX2D23NY2 + NY1 * D32NX2D22NY2;
        K(3, 2) += NX2 * D31NX2D21NY2 + NY2 * D33NX2D23NY2;
        K(3, 3) += NX2 * D33NX2D23NY2 + NY2 * D32NX2D22NY2;
        K(3, 4) += NX3 * D31NX2D21NY2 + NY3 * D33NX2D23NY2;
        K(3, 5) += NX3 * D33NX2D23NY2 + NY3 * D32NX2D22NY2;
        K(3, 6) += NX4 * D31NX2D21NY2 + NY4 * D33NX2D23NY2;
        K(3, 7) += NX4 * D33NX2D23NY2 + NY4 * D32NX2D22NY2;
        K(4, 0) += NX1 * D11NX3D31NY3 + NY1 * D13NX3D33NY3;
        K(4, 1) += NX1 * D13NX3D33NY3 + NY1 * D12NX3D32NY3;
        K(4, 2) += NX2 * D11NX3D31NY3 + NY2 * D13NX3D33NY3;
        K(4, 3) += NX2 * D13NX3D33NY3 + NY2 * D12NX3D32NY3;
        K(4, 4) += NX3 * D11NX3D31NY3 + NY3 * D13NX3D33NY3;
        K(4, 5) += NX3 * D13NX3D33NY3 + NY3 * D12NX3D32NY3;
        K(4, 6) += NX4 * D11NX3D31NY3 + NY4 * D13NX3D33NY3;
        K(4, 7) += NX4 * D13NX3D33NY3 + NY4 * D12NX3D32NY3;
        K(5, 0) += NX1 * D31NX3D21NY3 + NY1 * D33NX3D23NY3;
        K(5, 1) += NX1 * D33NX3D23NY3 + NY1 * D32NX3D22NY3;
        K(5, 2) += NX2 * D31NX3D21NY3 + NY2 * D33NX3D23NY3;
        K(5, 3) += NX2 * D33NX3D23NY3 + NY2 * D32NX3D22NY3;
        K(5, 4) += NX3 * D31NX3D21NY3 + NY3 * D33NX3D23NY3;
        K(5, 5) += NX3 * D33NX3D23NY3 + NY3 * D32NX3D22NY3;
        K(5, 6) += NX4 * D31NX3D21NY3 + NY4 * D33NX3D23NY3;
        K(5, 7) += NX4 * D33NX3D23NY3 + NY4 * D32NX3D22NY3;
        K(6, 0) += NX1 * D11NX4D31NY4 + NY1 * D13NX4D33NY4;
        K(6, 1) += NX1 * D13NX4D33NY4 + NY1 * D12NX4D32NY4;
        K(6, 2) += NX2 * D11NX4D31NY4 + NY2 * D13NX4D33NY4;
        K(6, 3) += NX2 * D13NX4D33NY4 + NY2 * D12NX4D32NY4;
        K(6, 4) += NX3 * D11NX4D31NY4 + NY3 * D13NX4D33NY4;
        K(6, 5) += NX3 * D13NX4D33NY4 + NY3 * D12NX4D32NY4;
        K(6, 6) += NX4 * D11NX4D31NY4 + NY4 * D13NX4D33NY4;
        K(6, 7) += NX4 * D13NX4D33NY4 + NY4 * D12NX4D32NY4;
        K(7, 0) += NX1 * D31NX4D21NY4 + NY1 * D33NX4D23NY4;
        K(7, 1) += NX1 * D33NX4D23NY4 + NY1 * D32NX4D22NY4;
        K(7, 2) += NX2 * D31NX4D21NY4 + NY2 * D33NX4D23NY4;
        K(7, 3) += NX2 * D33NX4D23NY4 + NY2 * D32NX4D22NY4;
        K(7, 4) += NX3 * D31NX4D21NY4 + NY3 * D33NX4D23NY4;
        K(7, 5) += NX3 * D33NX4D23NY4 + NY3 * D32NX4D22NY4;
        K(7, 6) += NX4 * D31NX4D21NY4 + NY4 * D33NX4D23NY4;
        K(7, 7) += NX4 * D33NX4D23NY4 + NY4 * D32NX4D22NY4;
    }
} // namespace

void suanpan::element::accumulate_quad_stiffness(mat& K, const mat& D, const mat& N, const double F) { accumulate_quad_stiffness_impl(K, D, N, F); }

void suanpan::element::accumulate_quad_stiffness(mat& K, const mat& D, const sp_mat& N, const double F) { accumulate_quad_stiffness_impl(K, D, N, F); }

//! @}
