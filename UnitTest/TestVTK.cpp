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

#include "CatchHeader.h"

#ifdef SUANPAN_VTK

#include <Domain/Domain.h>
#include <Element/Beam/B21.h>
#include <Element/Beam/B31.h>
#include <Element/Beam/B31OS.h>
#include <Element/Beam/MVLEM.h>
#include <Element/Cube/C3D20.h>
#include <Element/Cube/C3D4.h>
#include <Element/Cube/C3D8.h>
#include <Element/Cube/CIN3D8.h>
#include <Element/Membrane/Axisymmetric/CAX3.h>
#include <Element/Membrane/Axisymmetric/CAX4.h>
#include <Element/Membrane/Axisymmetric/CAX8.h>
#include <Element/Membrane/CSM/CSMQ.h>
#include <Element/Membrane/CSM/CSMQ4.h>
#include <Element/Membrane/CSM/CSMQ8.h>
#include <Element/Membrane/CSM/CSMT3.h>
#include <Element/Membrane/CSM/CSMT6.h>
#include <Element/Membrane/Drilling/Allman.h>
#include <Element/Membrane/Infinite/CINP4.h>
#include <Element/Membrane/Mixed/PS.h>
#include <Element/Membrane/Plane/CP3.h>
#include <Element/Membrane/Plane/CP4.h>
#include <Element/Membrane/Plane/CP5.h>
#include <Element/Membrane/Plane/CP6.h>
#include <Element/Membrane/Plane/CP7.h>
#include <Element/Membrane/Plane/CP8.h>
#include <Element/Plate/DKT3.h>
#include <Element/Plate/DKT4.h>
#include <Element/Plate/Mindlin.h>
#include <Element/Shell/DKTS3.h>
#include <Element/Shell/S4.h>
#include <Element/Shell/SGCMS.h>
#include <Element/Truss/T2D2.h>
#include <Element/Truss/T3D2.h>
#include <Element/Utility/B3DOSL.h>
#include <Element/Visualisation/vtkCommon.h>
#include <Material/Material.h>
#include <Material/Material1D/Elastic/Elastic1D.h>
#include <Material/Material2D/Elastic/AxisymmetricElastic.h>
#include <Material/Material2D/Elastic/Elastic2D.h>
#include <Material/Material3D/Elastic/IsotropicElastic3D.h>
#include <Material/MaterialOS/ElasticOS.h>
#include <Section/Section.h>
#include <Section/SectionOS/Cell3DOS.h>
#include <Section/SectionOS/Fibre3DOS.h>
#include <Toolbox/IntegrationPlan.h>
#include <cmath>
#include <vtkCell.h>

namespace {
    mat quad_coordinate(const unsigned num_node) {
        const double coordinate[8][2] = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {.5, 0.}, {1., .5}, {.5, 1.}, {0., .5}};

        mat result(num_node, 2);
        for(uword I{0}; I < num_node; ++I) {
            result(I, 0) = coordinate[I][0];
            result(I, 1) = coordinate[I][1];
        }

        return result;
    }

    mat hex_coordinate() {
        const double coordinate[8][3] = {{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}, {0., 0., 1.}, {1., 0., 1.}, {1., 1., 1.}, {0., 1., 1.}};

        mat result(8, 3);
        for(uword I{0}; I < 8; ++I)
            for(uword J{0}; J < 3; ++J) result(I, J) = coordinate[I][J];

        return result;
    }

    /**
     * Unit-cube coordinates of the twenty-node serendipity hexahedron, using
     * the same node order as C3D20 and VTK_QUADRATIC_HEXAHEDRON.
     */
    mat hex20_coordinate() {
        const double coordinate[20][3] = {
            {0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}, {0., 0., 1.}, {1., 0., 1.}, {1., 1., 1.}, {0., 1., 1.}, {.5, 0., 0.}, {1., .5, 0.}, {.5, 1., 0.}, {0., .5, 0.}, {.5, 0., 1.}, {1., .5, 1.}, {.5, 1., 1.}, {0., .5, 1.}, {0., 0., .5}, {1., 0., .5}, {1., 1., .5}, {0., 1., .5}
        };

        mat result(20, 3);
        for(uword I{0}; I < 20; ++I)
            for(uword J{0}; J < 3; ++J) result(I, J) = coordinate[I][J];

        return result;
    }

    /**
     * Build a minimal domain with one material and a set of nodes.
     */
    struct VTKFixture {
        shared_ptr<Domain> domain;
        mat coordinate;
        unsigned dof;

        explicit VTKFixture(mat&& C, const unsigned D = 2, const bool solid = false, const PlaneType plane = PlaneType::S)
            : domain(std::make_shared<Domain>(1))
            , coordinate(std::move(C))
            , dof(D) {
            shared_ptr<Material> material = solid ? shared_ptr<Material>(std::make_shared<IsotropicElastic3D>(1, 1000., .25, 0.)) : PlaneType::A == plane ? shared_ptr<Material>(std::make_shared<AxisymmetricElastic>(1, 1000., .25, 0.)) :
                                                                                                                                                            shared_ptr<Material>(std::make_shared<Elastic2D>(1, 1000., .25, 0., plane));

            REQUIRE(domain->insert(material));
            REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
            material->set_initialized(true);

            for(uword I{0}; I < coordinate.n_rows; ++I) REQUIRE(domain->insert(std::make_shared<Node>(static_cast<unsigned>(I + 1), vec(coordinate.row(I).t()))));
        }

        template<typename E, typename... Args> shared_ptr<E> create(const unsigned tag, const uvec& nodes, Args&&... args) {
            auto element = std::make_shared<E>(tag, uvec(nodes), std::forward<Args>(args)...);
            REQUIRE(domain->insert(element));
            REQUIRE(SUANPAN_SUCCESS == element->initialize_base(domain));
            REQUIRE(SUANPAN_SUCCESS == element->initialize(domain));
            return element;
        }

        /**
         * Prescribe a linear displacement field at all nodes.
         */
        void apply_linear_field(const double ex, const double ey) {
            for(uword I{0}; I < coordinate.n_rows; ++I) {
                auto node = domain->get<Node>(static_cast<unsigned>(I + 1));
                REQUIRE(node);
                node->initialize(domain);
                if(2 == dof) node->update_trial_displacement(vec{ex * coordinate(I, 0), ey * coordinate(I, 1)});
                else if(3 == dof) node->update_trial_displacement(vec{ex * coordinate(I, 0), ey * coordinate(I, 1), 0.});
                else node->update_trial_displacement(vec{ex * coordinate(I, 0), ey * coordinate(I, 1), 0., 0., 0., 0.});
                node->commit_status();
            }
        }
    };

    /**
     * Check the VTK cell type, the point count and the resulting connectivity.
     *
     * An encoding that is too short must not produce a cell; this guards the
     * index space of vtkBase::Setup.
     */
    void check_cell(const shared_ptr<Element>& element, const uvec& encoding, const int type, const uvec& expected) {
        const auto cell = element->Setup(encoding);
        REQUIRE(cell);
        REQUIRE(cell->GetCellType() == type);
        REQUIRE(static_cast<uword>(cell->GetNumberOfPoints()) == expected.n_elem);
        for(uword I{0}; I < expected.n_elem; ++I) REQUIRE(cell->GetPointId(static_cast<vtkIdType>(I)) == static_cast<vtkIdType>(expected(I)));

        REQUIRE(!element->Setup(encoding.head(encoding.n_elem - 1u)));
    }

    /**
     * Check the size and finiteness of every data field emitted for VTK.
     */
    void check_data(const shared_ptr<Element>& element, const unsigned dof, const unsigned num_node, const unsigned num_dim) {
        for(const auto type : {OutputType::U, OutputType::V, OutputType::A}) {
            const auto data = element->GetData(type);
            REQUIRE(data.n_rows == dof);
            REQUIRE(data.n_cols == num_node);
            REQUIRE(data.is_finite());
        }

        const auto stress = element->GetData(OutputType::S);
        REQUIRE(stress.n_rows == 6);
        REQUIRE(stress.n_cols == num_node);
        REQUIRE(stress.is_finite());

        const auto deformation = element->GetDeformation(0.);
        REQUIRE(deformation.n_rows == num_dim);
        REQUIRE(deformation.n_cols == num_node);
        REQUIRE(deformation.is_finite());
    }

    /**
     * Prescribe a linear field, run one element update and check all fields.
     */
    void run_and_check(const shared_ptr<Element>& element, VTKFixture& fixture, const unsigned dof, const unsigned num_node, const unsigned num_dim = 0) {
        fixture.apply_linear_field(1E-3, 0.);
        REQUIRE(SUANPAN_SUCCESS == element->update_status());
        REQUIRE(SUANPAN_SUCCESS == element->commit_status());
        check_data(element, dof, num_node, 0 == num_dim ? fixture.coordinate.n_cols : num_dim);
    }

    /**
     * Elements with an in-plane drilling rotation store it in the third local
     * slot, which must be remapped to the sixth VTK component instead of the
     * vertical translation.
     */
    void check_drilling_remap(const shared_ptr<Element>& element, VTKFixture& fixture, const unsigned num_node) {
        constexpr double theta = 1E-3;

        for(uword I{0}; I < fixture.coordinate.n_rows; ++I) {
            auto node = fixture.domain->get<Node>(static_cast<unsigned>(I + 1));
            REQUIRE(node);
            node->initialize(fixture.domain);
            node->update_trial_displacement(vec{0., 0., theta});
            node->commit_status();
        }

        REQUIRE(SUANPAN_SUCCESS == element->update_status());
        REQUIRE(SUANPAN_SUCCESS == element->commit_status());

        const auto data = element->GetData(OutputType::U);
        REQUIRE(data.n_rows == 6);
        REQUIRE(data.n_cols == num_node);

        for(uword I{0}; I < num_node; ++I) {
            REQUIRE(data(0, I) == Approx(0.).margin(1E-14));
            REQUIRE(data(1, I) == Approx(0.).margin(1E-14));
            REQUIRE(data(2, I) == Approx(0.).margin(1E-14));
            REQUIRE(data(5, I) == Approx(theta).margin(1E-14));
        }
    }
} // namespace

TEST_CASE("VTK Cells for Serendipity Elements", "[VTK]") {
    SECTION("CP5") {
        VTKFixture fixture(quad_coordinate(5));
        const auto element = fixture.create<CP5>(1, {1, 2, 3, 4, 5}, 1u);
        check_cell(element, {10, 11, 12, 13, 14}, VTK_POLYGON, {10, 14, 11, 12, 13});
    }

    SECTION("CP7") {
        VTKFixture fixture(quad_coordinate(7));
        const auto element = fixture.create<CP7>(1, {1, 2, 3, 4, 5, 6, 7}, 1u);
        check_cell(element, {10, 11, 12, 13, 14, 15, 16}, VTK_POLYGON, {10, 14, 11, 15, 12, 16, 13});
    }

    SECTION("CSMQ5") {
        VTKFixture fixture(quad_coordinate(5), 3);
        const auto element = fixture.create<CSMQ5>(1, {1, 2, 3, 4, 5}, 1u);
        check_cell(element, {10, 11, 12, 13, 14}, VTK_POLYGON, {10, 14, 11, 12, 13});
    }

    SECTION("CSMQ6") {
        VTKFixture fixture(quad_coordinate(6), 3);
        const auto element = fixture.create<CSMQ6>(1, {1, 2, 3, 4, 5, 6}, 1u);
        check_cell(element, {10, 11, 12, 13, 14, 15}, VTK_POLYGON, {10, 14, 11, 15, 12, 13});
    }

    SECTION("CSMQ7") {
        VTKFixture fixture(quad_coordinate(7), 3);
        const auto element = fixture.create<CSMQ7>(1, {1, 2, 3, 4, 5, 6, 7}, 1u);
        check_cell(element, {10, 11, 12, 13, 14, 15, 16}, VTK_POLYGON, {10, 14, 11, 15, 12, 16, 13});
    }

    SECTION("Two- and three-dimensional reference cells") {
        {
            VTKFixture fixture(quad_coordinate(4));
            const auto element = fixture.create<CP4>(1, {1, 2, 3, 4}, 1u, 1., 1., false, false);
            check_cell(element, {10, 11, 12, 13}, VTK_QUAD, {10, 11, 12, 13});
        }
        {
            VTKFixture fixture(quad_coordinate(8));
            const auto element = fixture.create<CP8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u);
            check_cell(element, {10, 11, 12, 13, 14, 15, 16, 17}, VTK_QUADRATIC_QUAD, {10, 11, 12, 13, 14, 15, 16, 17});
        }
        {
            VTKFixture fixture(quad_coordinate(4), 3);
            const auto element = fixture.create<CSMQ4>(1, {1, 2, 3, 4}, 1u);
            check_cell(element, {10, 11, 12, 13}, VTK_QUAD, {10, 11, 12, 13});
        }
        {
            VTKFixture fixture(quad_coordinate(8), 3);
            const auto element = fixture.create<CSMQ8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u);
            check_cell(element, {10, 11, 12, 13, 14, 15, 16, 17}, VTK_QUADRATIC_QUAD, {10, 11, 12, 13, 14, 15, 16, 17});
        }
        {
            mat coordinate(3, 2);
            coordinate.row(0) = rowvec{0., 0.};
            coordinate.row(1) = rowvec{1., 0.};
            coordinate.row(2) = rowvec{0., 1.};
            VTKFixture fixture(std::move(coordinate));
            const auto element = fixture.create<CP3>(1, {1, 2, 3}, 1u);
            check_cell(element, {10, 11, 12}, VTK_TRIANGLE, {10, 11, 12});
        }
        {
            mat coordinate(6, 2);
            coordinate.row(0) = rowvec{0., 0.};
            coordinate.row(1) = rowvec{1., 0.};
            coordinate.row(2) = rowvec{0., 1.};
            coordinate.row(3) = rowvec{.5, 0.};
            coordinate.row(4) = rowvec{.5, .5};
            coordinate.row(5) = rowvec{0., .5};
            VTKFixture fixture(std::move(coordinate));
            const auto element = fixture.create<CP6>(1, {1, 2, 3, 4, 5, 6}, 1u);
            check_cell(element, {10, 11, 12, 13, 14, 15}, VTK_QUADRATIC_TRIANGLE, {10, 11, 12, 13, 14, 15});
        }
        {
            VTKFixture fixture(hex_coordinate(), 3, true);
            const auto element = fixture.create<C3D8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, 1., ' ', false);
            check_cell(element, {10, 11, 12, 13, 14, 15, 16, 17}, VTK_HEXAHEDRON, {10, 11, 12, 13, 14, 15, 16, 17});
        }
    }
}

TEST_CASE("VTK Data for Serendipity Elements", "[VTK]") {
    SECTION("CP5") {
        VTKFixture fixture(quad_coordinate(5));
        const auto element = fixture.create<CP5>(1, {1, 2, 3, 4, 5}, 1u);
        run_and_check(element, fixture, 2, 5);
    }

    SECTION("CP7") {
        VTKFixture fixture(quad_coordinate(7));
        const auto element = fixture.create<CP7>(1, {1, 2, 3, 4, 5, 6, 7}, 1u);
        run_and_check(element, fixture, 2, 7);
    }

    SECTION("CSMQ5") {
        VTKFixture fixture(quad_coordinate(5), 3);
        const auto element = fixture.create<CSMQ5>(1, {1, 2, 3, 4, 5}, 1u);
        run_and_check(element, fixture, 6, 5);
    }

    SECTION("CSMQ6") {
        VTKFixture fixture(quad_coordinate(6), 3);
        const auto element = fixture.create<CSMQ6>(1, {1, 2, 3, 4, 5, 6}, 1u);
        run_and_check(element, fixture, 6, 6);
    }

    SECTION("CSMQ7") {
        VTKFixture fixture(quad_coordinate(7), 3);
        const auto element = fixture.create<CSMQ7>(1, {1, 2, 3, 4, 5, 6, 7}, 1u);
        run_and_check(element, fixture, 6, 7);
    }
}

TEST_CASE("VTK Data Remaps Drilling Rotation", "[VTK]") {
    SECTION("CSMQ4") {
        VTKFixture fixture(quad_coordinate(4), 3);
        const auto element = fixture.create<CSMQ4>(1, {1, 2, 3, 4}, 1u);
        check_drilling_remap(element, fixture, 4);
    }

    SECTION("CSMQ5") {
        VTKFixture fixture(quad_coordinate(5), 3);
        const auto element = fixture.create<CSMQ5>(1, {1, 2, 3, 4, 5}, 1u);
        check_drilling_remap(element, fixture, 5);
    }

    SECTION("CSMQ8") {
        VTKFixture fixture(quad_coordinate(8), 3);
        const auto element = fixture.create<CSMQ8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u);
        check_drilling_remap(element, fixture, 8);
    }

    SECTION("CSMT3") {
        mat coordinate(3, 2);
        coordinate.row(0) = rowvec{0., 0.};
        coordinate.row(1) = rowvec{1., 0.};
        coordinate.row(2) = rowvec{0., 1.};
        VTKFixture fixture(std::move(coordinate), 3);
        const auto element = fixture.create<CSMT3>(1, {1, 2, 3}, 1u);
        check_drilling_remap(element, fixture, 3);
    }

    SECTION("CSMT6") {
        mat coordinate(6, 2);
        coordinate.row(0) = rowvec{0., 0.};
        coordinate.row(1) = rowvec{1., 0.};
        coordinate.row(2) = rowvec{0., 1.};
        coordinate.row(3) = rowvec{.5, 0.};
        coordinate.row(4) = rowvec{.5, .5};
        coordinate.row(5) = rowvec{0., .5};
        VTKFixture fixture(std::move(coordinate), 3);
        const auto element = fixture.create<CSMT6>(1, {1, 2, 3, 4, 5, 6}, 1u);
        check_drilling_remap(element, fixture, 6);
    }
}

TEST_CASE("VTK Data for Reduced and Selective Integration", "[VTK]") {
    SECTION("CP4 full integration") {
        VTKFixture fixture(quad_coordinate(4));
        const auto element = fixture.create<CP4>(1, {1, 2, 3, 4}, 1u, 1., 1., false, false);
        run_and_check(element, fixture, 2, 4);
    }

    SECTION("CP4 reduced integration") {
        VTKFixture fixture(quad_coordinate(4));
        const auto element = fixture.create<CP4>(1, {1, 2, 3, 4}, 1u, 1., 1., true, false);
        run_and_check(element, fixture, 2, 4);
    }

    SECTION("CP8 full integration") {
        VTKFixture fixture(quad_coordinate(8));
        const auto element = fixture.create<CP8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u);
        run_and_check(element, fixture, 2, 8);
    }

    SECTION("CP8 reduced integration") {
        VTKFixture fixture(quad_coordinate(8));
        const auto element = fixture.create<CP8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, 1., true, false);
        run_and_check(element, fixture, 2, 8);
    }

    SECTION("C3D8 full integration") {
        VTKFixture fixture(hex_coordinate(), 3, true);
        const auto element = fixture.create<C3D8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, 1., ' ', false);
        run_and_check(element, fixture, 3, 8);
    }

    SECTION("C3D8 selective integration") {
        VTKFixture fixture(hex_coordinate(), 3, true);
        const auto element = fixture.create<C3D8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, 1., 'I', false);
        run_and_check(element, fixture, 3, 8);
    }

    SECTION("C3D8 reduced integration") {
        VTKFixture fixture(hex_coordinate(), 3, true);
        const auto element = fixture.create<C3D8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, 1., 'R', false);
        run_and_check(element, fixture, 3, 8);
    }
}

TEST_CASE("VTK Quad Extrapolation", "[VTK]") {
    SECTION("Bilinear") {
        const auto a = 1. / std::sqrt(3.);

        mat ip(4, 2);
        ip.row(0) = rowvec{-a, -a};
        ip.row(1) = rowvec{a, -a};
        ip.row(2) = rowvec{a, a};
        ip.row(3) = rowvec{-a, a};

        const auto field = [](const double x, const double y, const unsigned index) { return static_cast<double>(index + 1) + (index + 1) * x - static_cast<double>(index) * y + (index + 2) * x * y; };

        mat data(6, 4);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        const auto result = suanpan::vtk::extrapolate_quad(ip, data, 8, 1);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 8);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::vtk::quad_node_coordinate(8);
        for(uword I{0}; I < nodes.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Serendipity node sets") {
        const auto a = 1. / std::sqrt(3.);

        mat ip(4, 2);
        ip.row(0) = rowvec{-a, -a};
        ip.row(1) = rowvec{a, -a};
        ip.row(2) = rowvec{a, a};
        ip.row(3) = rowvec{-a, a};

        const auto field = [](const double x, const double y, const unsigned index) { return static_cast<double>(index + 1) + (index + 1) * x - static_cast<double>(index) * y + (index + 2) * x * y; };

        mat data(6, 4);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        for(const auto num_node : {5u, 6u, 7u}) {
            const auto result = suanpan::vtk::extrapolate_quad(ip, data, num_node, 1);
            REQUIRE(result.n_rows == 6);
            REQUIRE(result.n_cols == num_node);
            REQUIRE(result.is_finite());

            const auto nodes = suanpan::vtk::quad_node_coordinate(num_node);
            for(uword I{0}; I < nodes.n_rows; ++I)
                for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), static_cast<unsigned>(J))).margin(1E-10));
        }
    }

    SECTION("Biquadratic") {
        const IntegrationPlan plan(2, 3, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 2);
        for(uword I{0}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
        }

        const auto field = [](const double x, const double y, const unsigned index) { return static_cast<double>(index + 1) + x + (index + 1) * y + x * x + 2. * x * y + y * y + static_cast<double>(index) * x * x * y + x * y * y + (index + 1) * x * x * y * y; };

        mat data(6, plan.n_rows);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        const auto result = suanpan::vtk::extrapolate_quad(ip, data, 8, 2);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 8);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::vtk::quad_node_coordinate(8);
        for(uword I{0}; I < nodes.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Reduced rule") {
        const IntegrationPlan plan(2, 1, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 2);
        for(uword I{0}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
        }

        mat data(6, plan.n_rows, fill::ones);

        const auto result = suanpan::vtk::extrapolate_quad(ip, data, 4, 2);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 4);
        REQUIRE(result.is_finite());
        REQUIRE(approx_equal(result, mat(6, 4, fill::ones), "absdiff", 1E-12));
    }

    SECTION("Trilinear") {
        mat ip(8, 3);
        const IntegrationPlan plan(3, 2, IntegrationPlan::Type::GAUSS);
        for(uword I{0}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const auto field = [](const double x, const double y, const double z, const unsigned index) {
            return 1. + x + 2. * y + 3. * z + x * y + y * z + z * x + (index + 1) * x * y * z;
        };

        mat data(6, ip.n_rows);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), ip(I, 2), static_cast<unsigned>(J));

        const auto result = suanpan::vtk::extrapolate_hex(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 8);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::vtk::hex_node_coordinate();
        for(uword I{0}; I < nodes.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), nodes(I, 2), static_cast<unsigned>(J))).margin(1E-10));
    }
}

TEST_CASE("VTK Cells for Element Families", "[VTK]") {
    SECTION("Line elements") {
        {
            const shared_ptr<Element> element = std::make_shared<B21>(1, uvec{1, 2}, 1u);
            check_cell(element, {10, 11}, VTK_LINE, {10, 11});
        }
        {
            const shared_ptr<Element> element = std::make_shared<B31>(1, uvec{1, 2}, 1u, 1u);
            check_cell(element, {10, 11}, VTK_LINE, {10, 11});
        }
        {
            const shared_ptr<Element> element = std::make_shared<T2D2>(1, uvec{1, 2}, 1u, 1.);
            check_cell(element, {10, 11}, VTK_LINE, {10, 11});
        }
        {
            const shared_ptr<Element> element = std::make_shared<T3D2>(1, uvec{1, 2}, 1u, 1.);
            check_cell(element, {10, 11}, VTK_LINE, {10, 11});
        }
    }

    SECTION("Plate and shell elements") {
        {
            const shared_ptr<Element> element = std::make_shared<DKT3>(1, uvec{1, 2, 3}, 1u, .1);
            check_cell(element, {10, 11, 12}, VTK_TRIANGLE, {10, 11, 12});
        }
        {
            const shared_ptr<Element> element = std::make_shared<DKT4>(1, uvec{1, 2, 3, 4}, 1u, .1);
            check_cell(element, {10, 11, 12, 13}, VTK_QUAD, {10, 11, 12, 13});
        }
        {
            const shared_ptr<Element> element = std::make_shared<Mindlin>(1, uvec{1, 2, 3, 4}, 1u, .1);
            check_cell(element, {10, 11, 12, 13}, VTK_QUAD, {10, 11, 12, 13});
        }
        {
            const shared_ptr<Element> element = std::make_shared<S4>(1, uvec{1, 2, 3, 4}, 1u, .1);
            check_cell(element, {10, 11, 12, 13}, VTK_QUAD, {10, 11, 12, 13});
        }
        {
            const shared_ptr<Element> element = std::make_shared<DKTS3>(1, uvec{1, 2, 3}, 1u, .1);
            check_cell(element, {10, 11, 12}, VTK_TRIANGLE, {10, 11, 12});
        }
        {
            const shared_ptr<Element> element = std::make_shared<SGCMS>(1, uvec{1, 2, 3, 4}, 1u, .1);
            check_cell(element, {10, 11, 12, 13}, VTK_QUAD, {10, 11, 12, 13});
        }
        {
            const shared_ptr<Element> element = std::make_shared<Allman>(1, uvec{1, 2, 3}, 1u, .1);
            check_cell(element, {10, 11, 12}, VTK_TRIANGLE, {10, 11, 12});
        }
    }

    SECTION("Solid elements") {
        {
            const shared_ptr<Element> element = std::make_shared<C3D4>(1, uvec{1, 2, 3, 4}, 1u);
            check_cell(element, {10, 11, 12, 13}, VTK_TETRA, {10, 11, 12, 13});
        }
        {
            const auto encoding = arma::regspace<uvec>(10, 29);
            const shared_ptr<Element> element = std::make_shared<C3D20>(1, arma::regspace<uvec>(1, 20), 1u);
            check_cell(element, encoding, VTK_QUADRATIC_HEXAHEDRON, encoding);
        }
    }
}

TEST_CASE("VTK Triangle Extrapolation", "[VTK]") {
    SECTION("Quadratic recovery from six interior points") {
        mat node(3, 2);
        node.row(0) = rowvec{0., 0.};
        node.row(1) = rowvec{2., 0.};
        node.row(2) = rowvec{0., 3.};

        const mat reference{{.1, .1}, {.6, .1}, {.1, .6}, {.2, .2}, {.35, .2}, {.2, .35}};

        mat ip(reference.n_rows, 2);
        for(uword I{0}; I < reference.n_rows; ++I) {
            ip(I, 0) = 2. * reference(I, 0);
            ip(I, 1) = 3. * reference(I, 1);
        }

        const auto field = [](const double x, const double y, const unsigned index) { return 1. + (index + 1) * x - static_cast<double>(index) * y + x * x + 2. * x * y - y * y; };

        mat data(6, ip.n_rows);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        const auto result = suanpan::vtk::extrapolate_triangle(ip, data, node);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 3);
        REQUIRE(result.is_finite());

        for(uword I{0}; I < node.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(node(I, 0), node(I, 1), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Constant recovery from a single centroid point") {
        mat node(3, 2);
        node.row(0) = rowvec{0., 0.};
        node.row(1) = rowvec{1., 0.};
        node.row(2) = rowvec{0., 1.};

        mat ip(1, 2);
        ip.row(0) = rowvec{1. / 3., 1. / 3.};

        const vec sample = arma::regspace(1., 6.);
        mat data(6, 1);
        data.col(0) = sample;

        const auto result = suanpan::vtk::extrapolate_triangle(ip, data, node);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 3);
        REQUIRE(result.is_finite());
        for(uword I{0}; I < node.n_rows; ++I) REQUIRE(approx_equal(result.col(I), sample, "absdiff", 1E-12));
    }
}

TEST_CASE("VTK Hex20 Extrapolation", "[VTK]") {
    SECTION("Trilinear recovery from a reduced rule") {
        const IntegrationPlan plan(3, 2, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 3);
        for(uword I{0}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const auto field = [](const double x, const double y, const double z, const unsigned index) {
            return 1. + (index + 1) * x - static_cast<double>(index) * y + 2. * z + x * y + y * z + z * x + (index + 1) * x * y * z;
        };

        mat data(6, ip.n_rows);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), ip(I, 2), static_cast<unsigned>(J));

        const auto result = suanpan::vtk::extrapolate_hex20(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 20);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::vtk::hex20_node_coordinate();
        for(uword I{0}; I < nodes.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), nodes(I, 2), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Trilinear recovery from the fourteen-point Irons rule") {
        const IntegrationPlan plan(3, 3, IntegrationPlan::Type::IRONS);

        mat ip(plan.n_rows, 3);
        for(uword I{0}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const auto field = [](const double x, const double y, const double z, const unsigned index) {
            return 1. + (index + 1) * x - static_cast<double>(index) * y + 2. * z + x * y + y * z + z * x + (index + 1) * x * y * z;
        };

        mat data(6, ip.n_rows);
        for(uword I{0}; I < ip.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), ip(I, 2), static_cast<unsigned>(J));

        const auto result = suanpan::vtk::extrapolate_hex20(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 20);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::vtk::hex20_node_coordinate();
        for(uword I{0}; I < nodes.n_rows; ++I)
            for(uword J{0}; J < 6; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), nodes(I, 2), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Serendipity recovery from a twenty-seven point rule") {
        const IntegrationPlan plan(3, 3, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 3);
        for(uword I{0}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const mat A_ip = suanpan::vtk::hex20_basis(ip);
        const vec coefficient = arma::regspace(1., 20.) / 20.;
        const vec nodal = suanpan::vtk::hex20_basis(suanpan::vtk::hex20_node_coordinate()) * coefficient;

        mat data(6, ip.n_rows);
        for(uword J{0}; J < 6; ++J) data.row(J) = (A_ip * (coefficient * (J + 1.))).t();

        const auto result = suanpan::vtk::extrapolate_hex20(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 20);
        REQUIRE(result.is_finite());

        for(uword J{0}; J < 6; ++J) REQUIRE(approx_equal(result.row(J).t(), nodal * (J + 1.), "absdiff", 1E-10));
    }
}

TEST_CASE("VTK Material Data for Completed Elements", "[VTK]") {
    const auto triangle = [] {
        mat coordinate(3, 2);
        coordinate.row(0) = rowvec{0., 0.};
        coordinate.row(1) = rowvec{1., 0.};
        coordinate.row(2) = rowvec{0., 1.};
        return coordinate;
    };

    const auto triangle6 = [] {
        mat coordinate(6, 2);
        coordinate.row(0) = rowvec{0., 0.};
        coordinate.row(1) = rowvec{1., 0.};
        coordinate.row(2) = rowvec{0., 1.};
        coordinate.row(3) = rowvec{.5, 0.};
        coordinate.row(4) = rowvec{.5, .5};
        coordinate.row(5) = rowvec{0., .5};
        return coordinate;
    };

    SECTION("CAX3") {
        VTKFixture fixture(triangle(), 2, false, PlaneType::A);
        const auto element = fixture.create<CAX3>(1, {1, 2, 3}, 1u);
        run_and_check(element, fixture, 2, 3);
    }

    SECTION("CAX4") {
        VTKFixture fixture(quad_coordinate(4), 2, false, PlaneType::A);
        const auto element = fixture.create<CAX4>(1, {1, 2, 3, 4}, 1u);
        run_and_check(element, fixture, 2, 4);
    }

    SECTION("CAX8 full integration") {
        VTKFixture fixture(quad_coordinate(8), 2, false, PlaneType::A);
        const auto element = fixture.create<CAX8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, false, false);
        run_and_check(element, fixture, 2, 8);
    }

    SECTION("CAX8 reduced integration") {
        VTKFixture fixture(quad_coordinate(8), 2, false, PlaneType::A);
        const auto element = fixture.create<CAX8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u, true, false);
        run_and_check(element, fixture, 2, 8);
    }

    SECTION("CP6") {
        VTKFixture fixture(triangle6());
        const auto element = fixture.create<CP6>(1, {1, 2, 3, 4, 5, 6}, 1u);
        run_and_check(element, fixture, 2, 6);
    }

    SECTION("PS") {
        VTKFixture fixture(quad_coordinate(4));
        const auto element = fixture.create<PS>(1, {1, 2, 3, 4}, 1u, 1.);
        run_and_check(element, fixture, 2, 4);
    }

    SECTION("Allman") {
        VTKFixture fixture(triangle(), 3);
        const auto element = fixture.create<Allman>(1, {1, 2, 3}, 1u, .1);
        run_and_check(element, fixture, 6, 3);
    }

    SECTION("CSMT3") {
        VTKFixture fixture(triangle(), 3);
        const auto element = fixture.create<CSMT3>(1, {1, 2, 3}, 1u);
        run_and_check(element, fixture, 6, 3);
    }

    SECTION("CSMT6") {
        VTKFixture fixture(triangle6(), 3);
        const auto element = fixture.create<CSMT6>(1, {1, 2, 3, 4, 5, 6}, 1u);
        run_and_check(element, fixture, 6, 6);
    }

    SECTION("CINP4") {
        VTKFixture fixture(quad_coordinate(4));
        const auto element = fixture.create<CINP4>(1, {1, 2, 3, 4}, 1u);
        run_and_check(element, fixture, 2, 4);
    }

    SECTION("CIN3D8") {
        VTKFixture fixture(hex_coordinate(), 3, true);
        const auto element = fixture.create<CIN3D8>(1, {1, 2, 3, 4, 5, 6, 7, 8}, 1u);
        run_and_check(element, fixture, 3, 8);
    }

    SECTION("C3D20 full integration") {
        VTKFixture fixture(hex20_coordinate(), 3, true);
        const auto element = fixture.create<C3D20>(1, arma::regspace<uvec>(1, 20), 1u, false, false);
        run_and_check(element, fixture, 3, 20);
    }

    SECTION("C3D20 reduced integration") {
        VTKFixture fixture(hex20_coordinate(), 3, true);
        const auto element = fixture.create<C3D20>(1, arma::regspace<uvec>(1, 20), 1u, true, false);
        run_and_check(element, fixture, 3, 20);
    }

    SECTION("DKT4") {
        VTKFixture fixture(quad_coordinate(4), 3);
        const auto element = fixture.create<DKT4>(1, {1, 2, 3, 4}, 1u, .1);
        run_and_check(element, fixture, 6, 4, 3);
    }

    SECTION("Mindlin") {
        VTKFixture fixture(quad_coordinate(4), 3);
        const auto element = fixture.create<Mindlin>(1, {1, 2, 3, 4}, 1u, .1);
        run_and_check(element, fixture, 6, 4, 3);
    }

    SECTION("S4") {
        VTKFixture fixture(quad_coordinate(4), 6);
        const auto element = fixture.create<S4>(1, {1, 2, 3, 4}, 1u, .1);
        run_and_check(element, fixture, 6, 4, 3);
    }

    SECTION("SGCMS") {
        VTKFixture fixture(quad_coordinate(4), 6);
        const auto element = fixture.create<SGCMS>(1, {1, 2, 3, 4}, 1u, .1);
        run_and_check(element, fixture, 6, 4, 3);
    }
}

TEST_CASE("VTK Material Data for Section Elements", "[VTK]") {
    SECTION("B31OS emits a recovered section force") {
        auto domain = std::make_shared<Domain>(1);

        auto material = std::make_shared<ElasticOS>(1, 100., .2);
        REQUIRE(domain->insert(material));
        REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
        material->set_initialized(true);

        const auto add_cell = [&](const unsigned tag, const double omega, const double py, const double pz, const double ea, const double eb) {
            auto section = std::make_shared<Cell3DOS>(tag, 10., omega, py, pz, 1u, ea, eb);
            REQUIRE(domain->insert(section));
            REQUIRE(SUANPAN_SUCCESS == section->initialize_base(domain));
            REQUIRE(SUANPAN_SUCCESS == section->initialize(domain));
            section->set_initialized(true);
        };
        add_cell(1, 1., 1., 1., 10., 10.);
        add_cell(2, -1., 1., 1., -10., -10.);

        auto fibre = std::make_shared<Fibre3DOS>(3, uvec{1, 2});
        REQUIRE(domain->insert(fibre));
        REQUIRE(SUANPAN_SUCCESS == fibre->initialize_base(domain));
        REQUIRE(SUANPAN_SUCCESS == fibre->initialize(domain));
        fibre->set_initialized(true);

        REQUIRE(domain->insert(std::make_shared<B3DOSL>(1, vec{0., 0., 1.})));
        REQUIRE(domain->insert(std::make_shared<Node>(1, vec{0., 0., 0.})));
        REQUIRE(domain->insert(std::make_shared<Node>(2, vec{1., 0., 0.})));

        auto element = std::make_shared<B31OS>(1, uvec{1, 2}, 3u, 1u, 6u);
        REQUIRE(domain->insert(element));
        REQUIRE(SUANPAN_SUCCESS == element->initialize_base(domain));

        for(auto I = 1u; I <= 2u; ++I) {
            auto node = domain->get<Node>(I);
            REQUIRE(node);
            node->initialize(domain);
            node->update_trial_displacement(1u == I ? vec{0., 0., 0., 0., 0., 0., 0.} : vec{1E-3, 0., 0., 0., 0., 0., 0.});
            node->commit_status();
        }

        REQUIRE(SUANPAN_SUCCESS == element->initialize(domain));
        REQUIRE(SUANPAN_SUCCESS == element->update_status());
        REQUIRE(SUANPAN_SUCCESS == element->commit_status());

        for(const auto type : {OutputType::U, OutputType::V, OutputType::A}) {
            const auto data = element->GetData(type);
            REQUIRE(data.n_rows == 6);
            REQUIRE(data.n_cols == 2);
            REQUIRE(data.is_finite());
        }

        const auto stress = element->GetData(OutputType::S);
        REQUIRE(stress.n_rows == 6);
        REQUIRE(stress.n_cols == 2);
        REQUIRE(stress.is_finite());

        const auto deformation = element->GetDeformation(0.);
        REQUIRE(deformation.n_rows == 3);
        REQUIRE(deformation.n_cols == 2);
        REQUIRE(deformation.is_finite());
    }

    SECTION("MVLEM averages the fibre stresses") {
        auto domain = std::make_shared<Domain>(1);

        const auto add_material = [&](const unsigned tag, const double E) {
            auto material = std::make_shared<Elastic1D>(tag, E);
            REQUIRE(domain->insert(material));
            REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
            material->set_initialized(true);
        };
        add_material(1, 30000.);
        add_material(2, 200000.);
        add_material(3, 2000000.);

        REQUIRE(domain->insert(std::make_shared<Node>(1, vec{0., 0.})));
        REQUIRE(domain->insert(std::make_shared<Node>(2, vec{1., 0.})));

        auto element = std::make_shared<MVLEM>(1, uvec{1, 2}, std::vector<double>{.4}, std::vector<double>{.2}, std::vector<double>{1.}, uvec{1}, uvec{2}, 3u, .2);
        REQUIRE(domain->insert(element));
        REQUIRE(SUANPAN_SUCCESS == element->initialize_base(domain));

        for(auto I = 1u; I <= 2u; ++I) {
            auto node = domain->get<Node>(I);
            REQUIRE(node);
            node->initialize(domain);
            node->update_trial_displacement(vec{0., 1E-3 * (I - 1), 0.});
            node->commit_status();
        }

        REQUIRE(SUANPAN_SUCCESS == element->initialize(domain));
        REQUIRE(SUANPAN_SUCCESS == element->update_status());
        REQUIRE(SUANPAN_SUCCESS == element->commit_status());

        for(const auto type : {OutputType::U, OutputType::V, OutputType::A}) {
            const auto data = element->GetData(type);
            REQUIRE(data.n_rows == 6);
            REQUIRE(data.n_cols == 2);
            REQUIRE(data.is_finite());
            // the axial DOFs occupy the first two components and the drilling
            // rotation the sixth one; no vertical translation is present
            REQUIRE(arma::accu(arma::abs(data.rows(uvec{2, 3, 4}))) == Approx(0.).margin(1E-14));
        }

        const auto stress = element->GetData(OutputType::S);
        REQUIRE(stress.n_rows == 6);
        REQUIRE(stress.n_cols == 2);
        REQUIRE(stress.is_finite());
        // the prescribed axial deformation produces a non-zero fibre stress
        REQUIRE(arma::accu(arma::abs(stress.col(0))) > 1E-14);

        const auto deformation = element->GetDeformation(0.);
        REQUIRE(deformation.n_rows == 2);
        REQUIRE(deformation.n_cols == 2);
        REQUIRE(deformation.is_finite());
    }
}

#endif
