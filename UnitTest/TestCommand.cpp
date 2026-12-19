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

#include <Step/Bead.h>
#include <Toolbox/command.h>

using suanpan::cli::process_command;

TEST_CASE("Reset Diagnostic Counters", "[Utility][Utility.Command]") {
    const auto warning_backup = suanpan::atomic_load(SUANPAN_WARNING_COUNT);
    const auto error_backup = suanpan::atomic_load(SUANPAN_ERROR_COUNT);
    const auto print_backup = SUANPAN_PRINT;

    SUANPAN_PRINT = false;

    const auto model = std::make_shared<Bead>();

    suanpan_warning("reset test warning");
    suanpan_error("reset test error");

    REQUIRE(suanpan::atomic_load(SUANPAN_WARNING_COUNT) > 0);
    REQUIRE(suanpan::atomic_load(SUANPAN_ERROR_COUNT) > 0);

    process_command(model, "reset warning");
    REQUIRE(0U == suanpan::atomic_load(SUANPAN_WARNING_COUNT));
    REQUIRE(suanpan::atomic_load(SUANPAN_ERROR_COUNT) > 0);

    process_command(model, "reset errors");
    REQUIRE(0U == suanpan::atomic_load(SUANPAN_ERROR_COUNT));

    suanpan_warning("reset test warning");
    suanpan_error("reset test error");
    process_command(model, "reset warnings errors");
    REQUIRE(0U == suanpan::atomic_load(SUANPAN_WARNING_COUNT));
    REQUIRE(0U == suanpan::atomic_load(SUANPAN_ERROR_COUNT));

    suanpan_warning("reset test warning");
    process_command(model, "reset warning unknown-target");
    REQUIRE(1U == suanpan::atomic_load(SUANPAN_WARNING_COUNT));
    REQUIRE(1U == suanpan::atomic_load(SUANPAN_ERROR_COUNT));

    process_command(model, "reset model warning error");
    REQUIRE(0U == suanpan::atomic_load(SUANPAN_WARNING_COUNT));
    REQUIRE(0U == suanpan::atomic_load(SUANPAN_ERROR_COUNT));

    suanpan::atomic_store(SUANPAN_WARNING_COUNT, warning_backup);
    suanpan::atomic_store(SUANPAN_ERROR_COUNT, error_backup);
    SUANPAN_PRINT = print_backup;
}
