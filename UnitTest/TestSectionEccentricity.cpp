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
 * @file TestSectionEccentricity.cpp
 * @brief Tests for the section eccentricity, its sign convention and the recentering of catalogue sections.
 *
 * @author tlc
 * @date 31/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "CatchHeader.h"

#include <Domain/Domain.h>
#include <Domain/Node.h>
#include <Element/Beam/B21.h>
#include <Element/Beam/B31.h>
#include <Element/Beam/B31OS.h>
#include <Element/Truss/T2D2.h>
#include <Element/Truss/T3D2.h>
#include <Element/Utility/B3DOSC.h>
#include <Element/Utility/B3DOSL.h>
#include <Material/Material1D/Elastic/BilinearElastic1D.h>
#include <Material/Material1D/Elastic/Elastic1D.h>
#include <Material/Material2D/Elastic/Elastic2D.h>
#include <Material/MaterialOS/ElasticOS.h>
#include <Recorder/OutputType.h>
#include <Section/Section.h>
#include <Section/SectionParser.h>
#include <Section/SectionShell/Homogeneous.h>
#include <iomanip>
#include <sstream>
#include <vector>

namespace {
    constexpr double elastic_modulus = 2E5;

    shared_ptr<Domain> make_domain(const double density = 0.) {
        auto domain = std::make_shared<Domain>(0);

        auto material = std::make_shared<Elastic1D>(1, elastic_modulus, density);
        REQUIRE(domain->insert(material));
        REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
        material->set_initialized(true);

        return domain;
    }

    shared_ptr<Domain> make_bilinear_domain() {
        auto domain = std::make_shared<Domain>(0);
        auto material = std::make_shared<BilinearElastic1D>(1, elastic_modulus, 250., .01, 0., 0.);
        REQUIRE(domain->insert(material));
        REQUIRE(SUANPAN_SUCCESS == material->initialize_base(domain));
        REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
        material->set_initialized(true);
        return domain;
    }

    shared_ptr<Domain> make_os_domain() {
        auto domain = std::make_shared<Domain>(0);

        auto material = std::make_shared<ElasticOS>(1, elastic_modulus, .3);
        REQUIRE(domain->insert(material));
        REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
        material->set_initialized(true);

        return domain;
    }

    shared_ptr<Section> make_section(const shared_ptr<DomainBase>& D, const unsigned tag, const std::string& command) {
        auto stream = std::istringstream(command);
        suanpan::parser::create_new_section(D, stream);

        const auto& section = D->get_section(tag);
        REQUIRE(section);
        REQUIRE(SUANPAN_SUCCESS == section->initialize_base(D));
        REQUIRE(SUANPAN_SUCCESS == section->initialize(D));

        return section;
    }

    //! Reference centroid of an I-shape measured from the web mid-height, positive towards the bottom flange.
    double reference_barycenter(const double top_width, const double top_thickness, const double bottom_width, const double bottom_thickness, const double web_height, const double web_thickness) {
        const auto top_flange_area = top_width * top_thickness;
        const auto bottom_flange_area = bottom_width * bottom_thickness;
        return -.5 * (top_flange_area * (top_thickness + web_height) - bottom_flange_area * (bottom_thickness + web_height)) / (top_flange_area + bottom_flange_area + web_height * web_thickness);
    }

    //! Magnitude of an off-diagonal term relative to the associated diagonal scale.
    double relative_coupling(const double off_diagonal, const double diagonal) { return std::abs(off_diagonal) / std::abs(diagonal); }

    //! Magnitude of the coupling term of a two dimensional section.
    double relative_coupling(const mat& K) { return relative_coupling(K(0, 1), K(1, 1)); }

    //! Magnitude of the bending resistance produced by a purely axial deformation.
    double relative_coupling(const vec& R) { return relative_coupling(R(1), R(0)); }

    //! Centroid of the integration points of a section whose reference axis is at the section origin.
    double integration_point_centroid(const mat& K) { return -K(0, 1) / K(0, 0); }

    std::string flatten(const vec& D) {
        std::ostringstream stream;
        stream << std::setprecision(17);
        for(arma::uword I{0}; I < D.n_elem; ++I) stream << ' ' << D(I);
        return stream.str();
    }
} // namespace

TEST_CASE("Section Eccentricity: I-Section Recentering", "[Section][Section.Eccentricity]") {
    SECTION("Doubly symmetric I-section recenters to the web mid-height") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "ISection2DC 1 100 8.5 100 8.5 183 5.6 1 6");

        REQUIRE(2 == section->get_eccentricity().n_elem);
        REQUIRE(Approx(0.).margin(1E-12) == section->get_eccentricity()(0));

        const auto K = section->get_initial_stiffness();

        REQUIRE(2 == K.n_rows);
        REQUIRE(K(0, 0) > 0.);
        REQUIRE(K(1, 1) > 0.);
        REQUIRE(relative_coupling(K) < 1E-10);

        // a pure axial deformation must not produce a bending resistance
        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(vec{1E-3, 0.}));
        REQUIRE(relative_coupling(section->get_trial_resistance()) < 1E-10);
    }

    SECTION("Singly symmetric I-section recenters to the centroid") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "ISection2DC 1 200 25 100 25 150 25 1 6");

        // A_top = 5000, A_bottom = 2500, h = 150: yc = -(5000 - 2500) * 175 / (2 * 11250)
        REQUIRE(Approx(-19.444444444444443).epsilon(1E-12) == section->get_eccentricity()(0));

        const auto K = section->get_initial_stiffness();

        REQUIRE(relative_coupling(K) < 1E-10);

        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(vec{1E-3, 0.}));
        REQUIRE(relative_coupling(section->get_trial_resistance()) < 1E-10);
    }

    SECTION("Flanges of unequal thickness") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "ISection2DC 1 200 25 100 10 150 25 1 6");

        // A_top = 5000 with t = 25, A_bottom = 1000 with t = 10, h = 150
        REQUIRE(Approx(-36.666666666666664).epsilon(1E-12) == section->get_eccentricity()(0));
        REQUIRE(relative_coupling(section->get_initial_stiffness()) < 1E-10);
    }

    SECTION("Doubly symmetric section recenters to zero for any integration point number") {
        for(const auto int_pt : {2u, 6u, 20u}) {
            const auto domain = make_domain();
            const auto section = make_section(domain, int_pt, "ISection2DC " + std::to_string(int_pt) + " 100 8.5 100 8.5 183 5.6 1 " + std::to_string(int_pt));

            REQUIRE(Approx(0.).margin(1E-12) == section->get_eccentricity()(0));
            REQUIRE(relative_coupling(section->get_initial_stiffness()) < 1E-10);
        }
    }

    SECTION("Barycenter agrees with the integration point centroid") {
        // top width, top thickness, bottom width, bottom thickness, web height, web thickness
        const std::vector<vec> dims{
            {100., 8.5, 100., 8.5, 183., 5.6},
            {200., 25., 100., 25., 150., 25.},
            {100., 25., 200., 25., 150., 25.},
            {200., 25., 100., 10., 150., 25.},
            {100., 10., 200., 25., 150., 25.},
            {300., 40., 120., 12., 90., 8.},
        };

        for(const auto& dim : dims) {
            INFO(flatten(dim));

            const auto domain = make_domain();

            // the parser recenters the section to the centroid
            const auto recentered = make_section(domain, 1, "ISection2DC 1" + flatten(dim) + " 1 6");
            // the same section with the reference axis at the web mid-height
            const auto reference = make_section(domain, 2, "ISection2D 2" + flatten(dim) + " 1 6");

            REQUIRE(Approx(recentered->get_area()) == reference->get_area());

            // K(0, 1) = -E * A * centroid, so the stiffness of the reference axis recovers the centroid of the integration points
            const auto centroid = integration_point_centroid(reference->get_initial_stiffness());

            INFO("centroid " << centroid);

            REQUIRE(std::abs(reference_barycenter(dim(0), dim(1), dim(2), dim(3), dim(4), dim(5)) - centroid) < 1E-9);
            REQUIRE(std::abs(recentered->get_eccentricity()(0) - centroid) < 1E-9);

            REQUIRE(relative_coupling(recentered->get_initial_stiffness()) < 1E-10);

            // the 3D section shares the same vertical layout
            const auto reference3d = make_section(domain, 3, "ISection3D 3" + flatten(dim) + " 1 6");
            const auto K3 = reference3d->get_initial_stiffness();

            REQUIRE(std::abs(integration_point_centroid(K3) - centroid) < 1E-9);
            REQUIRE(relative_coupling(K3(0, 2), K3(2, 2)) < 1E-10);

            const auto recentered3d = make_section(domain, 4, "ISection3DC 4" + flatten(dim) + " 1 6");

            REQUIRE(std::abs(recentered3d->get_eccentricity()(0) - centroid) < 1E-9);
            REQUIRE(relative_coupling(recentered3d->get_initial_stiffness()) < 1E-10);
        }
    }

    SECTION("Recentered section is identical to an explicitly offset section") {
        const auto domain = make_domain();
        const auto recentered = make_section(domain, 1, "ISection2DC 1 200 25 100 25 150 25 1 6");
        const auto offset = make_section(domain, 2, "ISection2D 2 200 25 100 25 150 25 1 6 -19.444444444444443");

        REQUIRE(arma::approx_equal(recentered->get_eccentricity(), offset->get_eccentricity(), "absdiff", 1E-12));
        REQUIRE(arma::approx_equal(recentered->get_initial_stiffness(), offset->get_initial_stiffness(), "reldiff", 1E-12));
        REQUIRE(Approx(recentered->get_area()) == offset->get_area());
    }

    SECTION("Eccentricity follows the parallel axis theorem") {
        const auto domain = make_domain();
        const auto centred = make_section(domain, 1, "ISection2DC 1 200 25 100 25 150 25 1 6");
        const auto reference = make_section(domain, 2, "ISection2D 2 200 25 100 25 150 25 1 6");

        const auto yc = centred->get_eccentricity()(0);
        const auto area = centred->get_area();

        REQUIRE(Approx(0.).margin(1E-12) == reference->get_eccentricity()(0));
        REQUIRE(Approx(area) == reference->get_area());

        const auto K0 = reference->get_initial_stiffness();
        const auto Kc = centred->get_initial_stiffness();

        // the coupling term is E * A * (e - yc), with e = 0 here
        REQUIRE(Approx(-elastic_modulus * area * yc).epsilon(1E-12) == K0(0, 1));
        // the bending stiffness grows by E * A * yc^2 when the reference axis is moved back to the web mid-height
        REQUIRE(Approx(elastic_modulus * area * yc * yc).epsilon(1E-12) == K0(1, 1) - Kc(1, 1));
    }

    SECTION("Without recentering the reference axis stays at the web mid-height") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "ISection2D 1 200 25 100 25 150 25 1 6");

        REQUIRE(Approx(0.).margin(1E-12) == section->get_eccentricity()(0));

        // A = 11250, yc = -19.4444: K(0, 1) = -E * A * yc
        REQUIRE(Approx(4.375E10).epsilon(1E-12) == section->get_initial_stiffness()(0, 1));

        // an axial deformation of 1E-3 hence produces a bending resistance of 4.375E7
        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(vec{1E-3, 0.}));
        REQUIRE(Approx(4.375E7).epsilon(1E-12) == section->get_trial_resistance()(1));
    }

    SECTION("T-section is the degenerate I-section") {
        const auto domain = make_domain();
        const auto tee = make_section(domain, 1, "TSection2DC 1 200 25 100 25 1 6");
        const auto degenerate = make_section(domain, 2, "ISection2DC 2 200 25 0 0 100 25 1 6");

        // A_flange = 5000, A_web = 2500, h = 100
        REQUIRE(Approx(-41.666666666666664).epsilon(1E-12) == tee->get_eccentricity()(0));

        REQUIRE(Approx(tee->get_area()) == degenerate->get_area());
        REQUIRE(arma::approx_equal(tee->get_eccentricity(), degenerate->get_eccentricity(), "absdiff", 1E-12));
        REQUIRE(arma::approx_equal(tee->get_initial_stiffness(), degenerate->get_initial_stiffness(), "absdiff", 1E-6));
        REQUIRE(relative_coupling(tee->get_initial_stiffness()) < 1E-10);

        // the four element branch must also agree with the centroid of the T-section integration points
        const auto reference = make_section(domain, 3, "TSection2D 3 200 25 100 25 1 6");

        REQUIRE(Approx(tee->get_eccentricity()(0)).epsilon(1E-12) == integration_point_centroid(reference->get_initial_stiffness()));

        const auto tee3d = make_section(domain, 4, "TSection3DC 4 200 25 100 25 1 6");
        const auto degenerate3d = make_section(domain, 5, "ISection3DC 5 200 25 0 0 100 25 1 6");

        REQUIRE(arma::approx_equal(tee3d->get_eccentricity(), degenerate3d->get_eccentricity(), "absdiff", 1E-12));
        REQUIRE(arma::approx_equal(tee3d->get_initial_stiffness(), degenerate3d->get_initial_stiffness(), "absdiff", 1E-6));
        REQUIRE(relative_coupling(tee3d->get_initial_stiffness()) < 1E-10);

        const auto reference3d = make_section(domain, 6, "TSection3D 6 200 25 100 25 1 6");

        REQUIRE(Approx(tee3d->get_eccentricity()(0)).epsilon(1E-12) == integration_point_centroid(reference3d->get_initial_stiffness()));
    }

    SECTION("3D I-section recenters about the major axis only") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "ISection3DC 1 200 25 100 25 150 25 1 6");

        const auto eccentricity = section->get_eccentricity();

        REQUIRE(2 == eccentricity.n_elem);
        REQUIRE(Approx(reference_barycenter(200., 25., 100., 25., 150., 25.)).epsilon(1E-12) == eccentricity(0));
        REQUIRE(Approx(0.).margin(1E-12) == eccentricity(1));

        const auto K = section->get_initial_stiffness();

        REQUIRE(3 == K.n_rows);
        REQUIRE(relative_coupling(K(0, 1), K(1, 1)) < 1E-10);
        REQUIRE(relative_coupling(K(0, 2), K(2, 2)) < 1E-10);
        REQUIRE(relative_coupling(K(1, 2), std::sqrt(K(1, 1) * K(2, 2))) < 1E-10);

        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(vec{1E-3, 0., 0.}));

        const auto R = section->get_trial_resistance();

        REQUIRE(relative_coupling(R(1), R(0)) < 1E-10);
        REQUIRE(relative_coupling(R(2), R(0)) < 1E-10);
    }

    SECTION("3D I-section keeps an explicit lateral offset") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "ISection3D 1 200 25 100 25 150 25 1 6 -19.444444444444443 7.");

        const auto eccentricity = section->get_eccentricity();

        REQUIRE(Approx(-19.444444444444443).epsilon(1E-12) == eccentricity(0));
        REQUIRE(Approx(7.).epsilon(1E-12) == eccentricity(1));

        const auto K = section->get_initial_stiffness();

        REQUIRE(relative_coupling(K(0, 1), K(1, 1)) < 1E-10);
        // A = 11250, the lateral arm is coor_z - eccentricity(1)
        REQUIRE(Approx(-elastic_modulus * 11250. * 7.).epsilon(1E-12) == K(0, 2));
    }
}

TEST_CASE("Section Eccentricity: Catalogue Sections", "[Section][Section.Eccentricity]") {
    SECTION("US2DC recenters catalogue I-shapes") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "US2DC W14X90 1 1");

        REQUIRE(Approx(0.).margin(1E-12) == section->get_eccentricity()(0));
        // A = 2 * 14.5 * 0.71 + 12.58 * 0.44
        REQUIRE(Approx(26.1252).epsilon(1E-12) == section->get_area());
        REQUIRE(relative_coupling(section->get_initial_stiffness()) < 1E-10);
    }

    SECTION("US3DC recenters catalogue I-shapes") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "US3DC W14X90 1 1");

        REQUIRE(arma::approx_equal(vec{0., 0.}, section->get_eccentricity(), "absdiff", 1E-12));

        const auto K = section->get_initial_stiffness();

        REQUIRE(relative_coupling(K(0, 1), K(1, 1)) < 1E-10);
        REQUIRE(relative_coupling(K(0, 2), K(2, 2)) < 1E-10);
    }

    SECTION("US2DC recenters T-shapes, including the scale factor") {
        const auto domain = make_domain();
        const auto unit = make_section(domain, 1, "US2DC WT12X31 1 1");
        const auto doubled = make_section(domain, 2, "US2DC WT12X31 2 1 2");

        // WT12X31: 7.04 x 0.59 flange, 11.31 x 0.43 web
        REQUIRE(Approx(-2.740844414377447).epsilon(1E-12) == unit->get_eccentricity()(0));
        REQUIRE(Approx(2. * -2.740844414377447).epsilon(1E-12) == doubled->get_eccentricity()(0));

        REQUIRE(relative_coupling(unit->get_initial_stiffness()) < 1E-10);
        REQUIRE(relative_coupling(doubled->get_initial_stiffness()) < 1E-10);
        REQUIRE(Approx(4.) == doubled->get_area() / unit->get_area());
    }

    SECTION("US2DAC recenters T-shapes with adjusted dimensions") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "US2DAC WT12X31 1 1");

        // adjusted WT12X31: 6.9904 x 0.6008 flange, 11.2471 x 0.4343 web
        REQUIRE(Approx(-2.7387021294930984).epsilon(1E-12) == section->get_eccentricity()(0));
        REQUIRE(relative_coupling(section->get_initial_stiffness()) < 1E-10);
    }

    SECTION("US3DC recenters T-shapes about the major axis only") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "US3DC WT12X31 1 1");

        const auto eccentricity = section->get_eccentricity();

        REQUIRE(Approx(-2.740844414377447).epsilon(1E-12) == eccentricity(0));
        REQUIRE(Approx(0.).margin(1E-12) == eccentricity(1));

        const auto K = section->get_initial_stiffness();

        REQUIRE(relative_coupling(K(0, 1), K(1, 1)) < 1E-10);
        REQUIRE(relative_coupling(K(0, 2), K(2, 2)) < 1E-10);
    }

    SECTION("Explicit offsets use the same scaled T-shape as recentering") {
        const auto domain = make_domain();
        const auto centred = make_section(domain, 1, "US2DC WT12X31 1 1 2");
        const auto planar = make_section(domain, 2, "US2D WT12X31 2 1 2 6 3");
        const auto spatial = make_section(domain, 3, "US3D WT12X31 3 1 2 6 3 -4");
        const auto ea = elastic_modulus * centred->get_area();
        for(const auto& section : {planar, spatial}) {
            REQUIRE(Approx(centred->get_area()) == section->get_area());
            REQUIRE(Approx(ea * (3. - centred->get_eccentricity()(0))) == section->get_initial_stiffness()(0, 1));
        }
        REQUIRE(Approx(4. * ea) == spatial->get_initial_stiffness()(0, 2));
    }

    SECTION("US2D keeps an explicit offset") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 2, "US2D W14X90 2 1 1 6 12.");

        REQUIRE(Approx(12.).epsilon(1E-12) == section->get_eccentricity()(0));
        // A = 26.1252, K(0, 1) = E * A * 12
        REQUIRE(Approx(elastic_modulus * 26.1252 * 12.).epsilon(1E-12) == section->get_initial_stiffness()(0, 1));
    }
}

TEST_CASE("Section Eccentricity: Cell Sections", "[Section][Section.Eccentricity]") {
    SECTION("Cell2D stores the negated location") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "Cell2D 1 100 1 25");

        REQUIRE(Approx(-25.).epsilon(1E-12) == section->get_eccentricity()(0));

        const auto K = section->get_initial_stiffness();

        REQUIRE(Approx(-elastic_modulus * 100. * 25.).epsilon(1E-12) == K(0, 1));
        REQUIRE(Approx(elastic_modulus * 100. * 625.).epsilon(1E-12) == K(1, 1));
    }

    SECTION("Bar2D is an alias of Cell2D") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "Bar2D 1 100 1 25");

        REQUIRE(Approx(-25.).epsilon(1E-12) == section->get_eccentricity()(0));
        REQUIRE(Approx(-elastic_modulus * 100. * 25.).epsilon(1E-12) == section->get_initial_stiffness()(0, 1));
    }

    SECTION("Cell3D stores the negated location in both directions") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "Cell3D 1 100 1 25 -40");

        const auto eccentricity = section->get_eccentricity();

        REQUIRE(Approx(-25.).epsilon(1E-12) == eccentricity(0));
        REQUIRE(Approx(40.).epsilon(1E-12) == eccentricity(1));

        const auto K = section->get_initial_stiffness();

        REQUIRE(Approx(-elastic_modulus * 100. * 25.).epsilon(1E-12) == K(0, 1));
        REQUIRE(Approx(-elastic_modulus * 100. * 40.).epsilon(1E-12) == K(0, 2));
        REQUIRE(Approx(elastic_modulus * 100. * 1000.).epsilon(1E-12) == K(1, 2));
    }

    SECTION("Cell3DOS uses the same reference axis as Cell3D") {
        const auto domain = make_os_domain();
        const auto section = make_section(domain, 1, "Cell3DOS 1 100. 1. 1. 1. 1 25 -40");

        const auto eccentricity = section->get_eccentricity();

        REQUIRE(Approx(-25.).epsilon(1E-12) == eccentricity(0));
        REQUIRE(Approx(40.).epsilon(1E-12) == eccentricity(1));

        const auto K = section->get_initial_stiffness();

        REQUIRE(12 == K.n_rows);
        // Open-section bending uses the second derivatives of both transverse displacements.
        REQUIRE(Approx(-elastic_modulus * 100. * 25.).epsilon(1E-12) == K(0, 3));
        REQUIRE(Approx(elastic_modulus * 100. * 40.).epsilon(1E-12) == K(0, 4));

        vec deformation(12, fill::zeros);
        deformation(0) = 1E-3;
        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(deformation));
        REQUIRE(arma::approx_equal(section->get_trial_resistance(), K * deformation, "absdiff", 1E-8));
        REQUIRE(SUANPAN_SUCCESS == section->commit_status());
        const auto force = section->record(OutputType::S).at(0);
        REQUIRE(Approx(-25. * force(0)) == force(1));
        REQUIRE(Approx(-40. * force(0)) == force(2));

        vec twisted = deformation;
        twisted(6) = .002;
        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(twisted));
        const auto shear = elastic_modulus / 2.6;
        const auto axial = elastic_modulus * 100. * (.001 + .5 * (625. + 1600.) * .002 * .002);
        REQUIRE(Approx(axial) == section->get_trial_resistance()(0));
        REQUIRE(Approx(.002 * (2225. * axial + 100. * shear * (41. * 41. + 26. * 26.))) == section->get_trial_resistance()(6));
        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(deformation));
        REQUIRE(arma::approx_equal(section->get_trial_resistance(), section->get_current_resistance(), "absdiff", 1E-8));
        REQUIRE(arma::approx_equal(section->get_trial_geometry(), section->get_current_geometry(), "absdiff", 1E-8));
    }
}

TEST_CASE("Section Eccentricity: Translation and trial recovery", "[Section][Section.Eccentricity]") {
    // At the original origin, axial strain changes by e_y * k_z - e_z * k_y.
    for(const std::string command : {"Rectangle2D 1 4 6 1 0", "Box2D 1 4 6 .5 1 0", "HSection2D 1 4 1 3 1 5 1 1 0", "CircularHollow2D 1 5 1 1 0", "Circle2D 1 5 1 3", "ISection2D 1 4 1 3 1 5 1 1 0", "TSection2D 1 4 1 5 1 1 3", "Rectangle3D 1 4 6 1 2", "Box3D 1 4 6 .5 1 0", "CircularHollow3D 1 5 1 1 0", "Circle3D 1 5 1 3", "ISection3D 1 4 1 3 1 5 1 1 3", "TSection3D 1 4 1 5 1 1 3"}) {
        CAPTURE(command);
        const auto spatial = command.find("3D") != std::string::npos;
        const auto reference = make_section(make_domain(), 1, command);
        const auto shifted = make_section(make_domain(), 1, command + (spatial ? " -2 3" : " -2"));
        const auto& K = reference->get_initial_stiffness();
        REQUIRE(Approx(elastic_modulus * reference->get_area()) == K(0, 0));
        if(!command.starts_with("ISection") && !command.starts_with("TSection")) REQUIRE(std::abs(K(0, 1)) < 1E-12 * K(0, 0));
        if(spatial) REQUIRE(std::abs(K(0, 2)) < 1E-12 * K(0, 0));

        mat transform(K.n_rows, K.n_cols, fill::eye);
        transform(0, 1) = -2.;
        if(spatial) transform(0, 2) = -3.;
        const mat expected = transform.t() * K * transform;
        REQUIRE(arma::approx_equal(shifted->get_initial_stiffness(), expected, "absdiff", 1E-10 * K(0, 0)));

        const vec strain = spatial ? vec{.001, -.003, .002} : vec{.001, -.003};
        REQUIRE(SUANPAN_SUCCESS == shifted->update_trial_status(strain));
        REQUIRE(arma::approx_equal(shifted->get_trial_stiffness(), expected, "absdiff", 1E-10 * K(0, 0)));
        REQUIRE(arma::approx_equal(shifted->get_trial_resistance(), expected * strain, "absdiff", 1E-12 * K(0, 0)));
        REQUIRE(SUANPAN_SUCCESS == shifted->update_trial_status(vec(K.n_rows, fill::zeros)));
        REQUIRE(shifted->get_trial_resistance().is_zero());
    }
}

TEST_CASE("Section Eccentricity: Explicit Offsets", "[Section][Section.Eccentricity]") {
    SECTION("Solid circles have the same area and parallel-axis terms in both dimensions") {
        const auto domain = make_domain();
        const auto planar = make_section(domain, 1, "Circle2D 1 5 1 6 2");
        const auto spatial = make_section(domain, 2, "Circle3D 2 5 1 6 2 -3");
        const auto ea = elastic_modulus * datum::pi * 25.;
        const mat expected = ea * mat{{1., 2., 3.}, {2., 10.25, 6.}, {3., 6., 15.25}};
        REQUIRE(arma::approx_equal(planar->get_initial_stiffness(), expected.submat(0, 0, 1, 1), "reldiff", 1E-12));
        REQUIRE(arma::approx_equal(spatial->get_initial_stiffness(), expected, "reldiff", 1E-12));
        const vec strain{.001, .002, -.001};
        REQUIRE(SUANPAN_SUCCESS == spatial->update_trial_status(strain));
        REQUIRE(arma::approx_equal(spatial->get_trial_resistance(), expected * strain, "reldiff", 1E-12));
    }

    SECTION("Setting a single offset clears the lateral component") {
        const auto domain = make_domain();
        auto stream = std::istringstream("Rectangle3D 1 4 6 1 6 2 3");
        suanpan::parser::create_new_section(domain, stream);
        const auto& section = domain->get_section(1);
        REQUIRE(section);
        section->set_eccentricity(vec{-5.});
        REQUIRE(arma::approx_equal(section->get_eccentricity(), vec{-5., 0.}, "absdiff", 1E-12));
        REQUIRE(SUANPAN_SUCCESS == section->initialize_base(domain));
        REQUIRE(SUANPAN_SUCCESS == section->initialize(domain));
        const auto& K = section->get_initial_stiffness();
        REQUIRE(Approx(-5. * K(0, 0)) == K(0, 1));
        REQUIRE(Approx(0.).margin(1E-12) == K(0, 2) / K(0, 0));
    }

    SECTION("Rectangle2D defaults to a centred reference axis") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "Rectangle2D 1 100 100 1 6");

        REQUIRE(Approx(0.).margin(1E-12) == section->get_eccentricity()(0));
        REQUIRE(relative_coupling(section->get_initial_stiffness()) < 1E-10);
    }

    SECTION("Rectangle2D stores an explicit offset") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "Rectangle2D 1 100 100 1 6 50");

        REQUIRE(Approx(50.).epsilon(1E-12) == section->get_eccentricity()(0));

        const auto K = section->get_initial_stiffness();

        // A = 10000, I = 100 * 100^3 / 12
        REQUIRE(Approx(elastic_modulus * 10000.).epsilon(1E-12) == K(0, 0));
        REQUIRE(Approx(elastic_modulus * 10000. * 50.).epsilon(1E-12) == K(0, 1));
        REQUIRE(Approx(elastic_modulus * (100. * 1E6 / 12. + 10000. * 2500.)).epsilon(1E-12) == K(1, 1));

        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(vec{1E-3, 0.}));
        REQUIRE(Approx(elastic_modulus * 10000. * 50. * 1E-3).epsilon(1E-12) == section->get_trial_resistance()(1));
    }

    SECTION("HSection2D keeps the eccentricity as the last token") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "HSection2D 1 100 5 100 5 100 5 1 6 12.");

        REQUIRE(Approx(12.).epsilon(1E-12) == section->get_eccentricity()(0));

        // the section is symmetric, A = 1500, hence K(0, 1) = E * A * 12
        REQUIRE(Approx(elastic_modulus * 1500. * 12.).epsilon(1E-12) == section->get_initial_stiffness()(0, 1));
    }

    SECTION("One dimensional sections store a two component eccentricity") {
        const auto domain = make_domain();
        const auto section = make_section(domain, 1, "Rectangle1D 1 100 200 1");

        REQUIRE(2 == section->get_eccentricity().n_elem);
        REQUIRE(arma::approx_equal(vec{0., 0.}, section->get_eccentricity(), "absdiff", 1E-12));
    }
}

TEST_CASE("Homogeneous shell thickness integration", "[Section][Section.Shell]") {
    constexpr double thickness = .2;
    constexpr double poissons_ratio = .3;

    const auto domain = std::make_shared<Domain>(0);

    auto material = std::make_shared<Elastic2D>(1, elastic_modulus, poissons_ratio);
    REQUIRE(domain->insert(material));
    REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
    material->set_initialized(true);

    Homogeneous section(1, 1, thickness);

    REQUIRE(SUANPAN_SUCCESS == section.initialize(domain));

    const auto membrane = section.get_initial_membrane_stiffness();
    const auto plate = section.get_initial_plate_stiffness();

    // the offset layers, not the membrane stiffness, define the plate stiffness
    const auto layer = material->get_initial_stiffness();

    REQUIRE(3 == membrane.n_rows);
    REQUIRE(arma::approx_equal(membrane, layer * thickness, "reldiff", 1E-12));
    REQUIRE(arma::approx_equal(plate, layer * thickness * thickness * thickness / 12., "reldiff", 1E-12));
    REQUIRE(arma::approx_equal(plate, membrane * thickness * thickness / 12., "reldiff", 1E-12));

    REQUIRE(arma::approx_equal(section.get_trial_membrane_stiffness(), membrane, "absdiff", 1E-12));
    REQUIRE(arma::approx_equal(section.get_current_membrane_stiffness(), membrane, "absdiff", 1E-12));
    REQUIRE(arma::approx_equal(section.get_trial_plate_stiffness(), plate, "absdiff", 1E-12));
    REQUIRE(arma::approx_equal(section.get_current_plate_stiffness(), plate, "absdiff", 1E-12));

    // Reinitialization must replace the layer coordinates and weights.
    REQUIRE(SUANPAN_SUCCESS == section.initialize(domain));

    // a pure curvature only produces a plate stress, the offset of the layers must not leak into the membrane stress
    const vec curvature{0., 0., 1E-3};

    REQUIRE(SUANPAN_SUCCESS == section.update_trial_status(vec(3, fill::zeros), curvature));
    REQUIRE(arma::approx_equal(section.get_trial_membrane_stress(), vec(3, fill::zeros), "absdiff", 1E-12));
    REQUIRE(arma::approx_equal(section.get_trial_plate_stress(), plate * curvature, "reldiff", 1E-12));
}

TEST_CASE("Axial projection of inclined trusses and planar beams", "[Section][Orientation]") {
    const auto corotational = GENERATE(false, true);
    const auto check = [&](Element& element, const vec& axis, const unsigned dof) {
        const auto domain = make_domain(6.);
        make_section(domain, 1, "Rectangle2D 1 1 1 1 4")->set_initialized(true);
        REQUIRE(domain->insert(std::make_shared<Node>(1, vec(axis.n_elem, fill::zeros))));
        REQUIRE(domain->insert(std::make_shared<Node>(2, vec(axis))));
        REQUIRE(SUANPAN_SUCCESS == element.initialize_base(domain));
        for(unsigned i = 1; i <= 2; ++i) domain->get<Node>(i)->initialize(domain);
        REQUIRE(SUANPAN_SUCCESS == element.initialize(domain));

        vec extension(dof, fill::zeros);
        extension.head(axis.n_elem) = .001 * axis;
        const vec displacement = join_cols(vec(dof, fill::zeros), extension);
        const vec expected = elastic_modulus * join_cols(-extension, extension);
        domain->get<Node>(2u)->update_trial_displacement(vec(extension));
        REQUIRE(SUANPAN_SUCCESS == element.update_status());
        REQUIRE(arma::approx_equal(element.get_initial_stiffness() * displacement, expected, "absdiff", 1E-8));
        REQUIRE(arma::approx_equal(element.get_trial_resistance(), expected, "absdiff", 1E-8));
        REQUIRE(arma::approx_equal(element.get_initial_mass() * displacement, join_cols(extension, 2. * extension), "absdiff", 1E-12));
    };

    B21 beam(1, {1, 2}, 1, 6, corotational);
    T2D2 planar(1, {1, 2}, 1, 1., corotational, false, false);
    T3D2 spatial(1, {1, 2}, 1, 1., corotational, false, false);
    check(beam, {.6, .8}, 3);
    check(planar, {.6, .8}, 2);
    check(spatial, {.36, .48, .8}, 3);
}

TEST_CASE("Section Eccentricity: Axial extension and bending of a spatial beam", "[Section][Section.Eccentricity]") {
    const auto corotational = GENERATE(false, true);
    const auto axis = GENERATE(vec({1., 0., 0.}), vec({.6, .8, 0.}), vec({.36, .48, .8}));
    const vec vertical{0., 0., 1.};
    const vec lateral = normalise(cross(vertical, axis));
    const vec local_z = cross(axis, lateral);
    for(const bool open : {false, true}) {
        CAPTURE(open, axis, corotational);
        const auto domain = open ? make_os_domain() : make_domain(6.);
        const auto section = make_section(domain, 1, open ? "Cell3DOS 1 1 0 0 0 1 2 3" : "Cell3D 1 1 1 2 3");
        section->set_initialized(true);
        shared_ptr<Element> beam;
        if(open) {
            if(corotational) REQUIRE(domain->insert(std::make_shared<B3DOSC>(1, vec(vertical))));
            else REQUIRE(domain->insert(std::make_shared<B3DOSL>(1, vec(vertical))));
            beam = std::make_shared<B31OS>(1, uvec{1, 2}, 1, 1, 6, corotational);
        }
        else {
            if(corotational) REQUIRE(domain->insert(std::make_shared<B3DC>(1, vec(vertical))));
            else REQUIRE(domain->insert(std::make_shared<B3DL>(1, vec(vertical))));
            beam = std::make_shared<B31>(1, uvec{1, 2}, 1, 1, 6, corotational);
        }
        REQUIRE(domain->insert(std::make_shared<Node>(1, vec(3, fill::zeros))));
        REQUIRE(domain->insert(std::make_shared<Node>(2, vec(axis))));
        REQUIRE(domain->insert(beam));
        REQUIRE(SUANPAN_SUCCESS == beam->initialize_base(domain));
        const auto dof = open ? 7u : 6u;
        vec displacement(2 * dof, fill::zeros);
        displacement.subvec(dof, dof + 2) = .001 * axis;
        for(unsigned i = 1; i <= 2; ++i) domain->get<Node>(i)->initialize(domain);
        REQUIRE(SUANPAN_SUCCESS == beam->initialize(domain));
        const auto orientation = domain->get_orientation(1)->unique_copy();
        orientation->set_element_ptr(beam.get());
        REQUIRE(arma::approx_equal(orientation->get_transformation(), join_rows(axis, lateral, local_z), "absdiff", 1E-12));
        domain->get<Node>(2u)->update_trial_displacement(displacement.tail(dof));
        REQUIRE(SUANPAN_SUCCESS == beam->update_status());
        // The moment of the axial force about the reference axis is r x F.
        const vec force = .001 * elastic_modulus * axis;
        vec end(dof, fill::zeros);
        end.head(3) = force;
        end.subvec(3, 5) = cross(2. * lateral + 3. * local_z, force);
        const vec expected = join_cols(-end, end);
        REQUIRE(arma::approx_equal(beam->get_initial_stiffness() * displacement, expected, "absdiff", 1E-8));
        REQUIRE(arma::approx_equal(beam->get_trial_resistance(), expected, "absdiff", 1E-8));

        // Opposite end rotations give constant positive curvature about y on this unit beam.
        // At z = 3 the linear axial strain is +3 kappa_y, independently of the y coordinate.
        constexpr auto curvature = .002;
        vec bending(2 * dof, fill::zeros);
        bending.subvec(3, 5) = -.5 * curvature * lateral;
        bending.subvec(dof + 3, dof + 5) = .5 * curvature * lateral;
        const vec response = beam->get_initial_stiffness() * bending;
        REQUIRE(Approx(3. * elastic_modulus * curvature) == dot(axis, response.subvec(dof, dof + 2)));

        // Reversing curvature cancels the quadratic contribution from the open section.
        const auto axial_force = [&](const double sign) {
            domain->get<Node>(1u)->update_trial_displacement(sign * bending.head(dof));
            domain->get<Node>(2u)->update_trial_displacement(sign * bending.tail(dof));
            REQUIRE(SUANPAN_SUCCESS == beam->update_status());
            return dot(axis, beam->get_trial_resistance().subvec(dof, dof + 2));
        };
        const auto positive = axial_force(1.);
        const auto negative = axial_force(-1.);
        REQUIRE(Approx(3. * elastic_modulus * curvature) == .5 * (positive - negative));

        if(!open) {
            // Unit length and area, density 6. The axial mass column has weights 1 and 2.
            vec inertia(12, fill::zeros);
            inertia.head(3) = .001 * axis;
            inertia.subvec(6, 8) = .002 * axis;
            REQUIRE(arma::approx_equal(beam->get_initial_mass() * displacement, inertia, "absdiff", 1E-12));
        }
    }
}

TEST_CASE("Section Eccentricity: Nonlinear pure bending of a solid circle", "[Section][Section.Eccentricity]") {
    for(unsigned order = 2; order <= 20; ++order) {
        CAPTURE(order);
        const auto section = make_section(make_bilinear_domain(), 1, "Circle3D 1 1 1 " + std::to_string(order));
        const auto& stiffness = section->get_initial_stiffness();
        REQUIRE(Approx(elastic_modulus * datum::pi) == stiffness(0, 0));
        REQUIRE(Approx(elastic_modulus * datum::pi / 4.) == stiffness(1, 1));
        REQUIRE(Approx(stiffness(1, 1)) == stiffness(2, 2));
        REQUIRE(SUANPAN_SUCCESS == section->update_trial_status(vec{0., .005, .002}));
        REQUIRE(std::abs(section->get_trial_resistance()(0)) < 1E-10);
        REQUIRE(section->get_trial_stiffness()(0, 0) < stiffness(0, 0));
    }
}
