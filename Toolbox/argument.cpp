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

#include "argument.h"

#include <Include/whereami/whereami.h>
#include <Toolbox/async_print.h>
#include <Toolbox/command.h>
#include <Toolbox/revision.h>
#include <Toolbox/utility.h>
#include <UnitTest/CatchHeader.h>
#include <argparse/argparse.hpp>
#include <array>
#ifdef SUANPAN_WIN
#include <Windows.h>
#endif
#ifdef SUANPAN_MSVC
#pragma warning(push)
#pragma warning(disable : 4996)
#endif
#include <linenoise/linenoise.hpp>
#ifdef SUANPAN_MSVC
#pragma warning(pop)
#endif

#ifdef SUANPAN_MSVC
#pragma warning(push)
#pragma warning(disable : 4702)
#endif

#ifdef SUANPAN_VTK
#include <vtkVersion.h>
#endif

#ifdef SUANPAN_CUDA
#include <cuda.h>
#endif

#ifdef SUANPAN_MAGMA
#include <magma_auxiliary.h>
#endif

#ifndef SUANPAN_DATE
#define SUANPAN_DATE __DATE__
#endif

using std::ifstream;
using std::ofstream;
using suanpan::if_startswith;
using suanpan::is_equal;
using suanpan::is_equal_any;
using suanpan::cli::execute_command;

bool SUANPAN_PRINT = true;
bool SUANPAN_COLOR = true;
#ifdef SUANPAN_DEBUG
bool SUANPAN_VERBOSE = true;
#else
bool SUANPAN_VERBOSE = false;
#endif

std::filesystem::path SUANPAN_EXE = "";

namespace {
    // ReSharper disable once CppDFAConstantFunctionResult
    bool check_debugger() {
#ifdef SUANPAN_DEBUG
        return false;
#endif
#ifdef SUANPAN_WIN
        if(IsDebuggerPresent()) exit(EXIT_SUCCESS); // NOLINT(concurrency-mt-unsafe)

        BOOL FLAG = false;
        if(CheckRemoteDebuggerPresent(GetCurrentProcess(), &FLAG) && FLAG) std::swap(access::rw(datum::eps), access::rw(datum::pi));

        CONTEXT CTX{};
        CTX.ContextFlags = CONTEXT_DEBUG_REGISTERS;
        if(GetThreadContext(GetCurrentThread(), &CTX) && (CTX.Dr0 != 0 || CTX.Dr1 != 0 || CTX.Dr2 != 0 || CTX.Dr3 != 0)) exit(EXIT_SUCCESS); // NOLINT(concurrency-mt-unsafe)
#elif defined(SUANPAN_UNIX)
#endif
        return false;
    }

    bool support_emoji() {
#ifdef SUANPAN_WIN
        NTSTATUS(WINAPI * RtlGetVersion)(LPOSVERSIONINFOEXW);
        OSVERSIONINFOEXW osInfo;
        const auto nt_module = GetModuleHandleA("ntdll");
        if(nullptr == nt_module) return false;
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wstrict-aliasing"
        // ReSharper disable once CppCStyleCast
        *(FARPROC*)&RtlGetVersion = GetProcAddress(nt_module, "RtlGetVersion");
#pragma GCC diagnostic pop
        if(nullptr == RtlGetVersion) return false;

        osInfo.dwOSVersionInfoSize = sizeof(osInfo);
        // ReSharper disable once CppFunctionResultShouldBeUsed
        RtlGetVersion(&osInfo);
        return osInfo.dwBuildNumber >= 22000;
#else
        return true;
#endif
    }

    int check_version(const std::filesystem::path& path_to_executable) {
        if(comm_size > 1) return SUANPAN_SUCCESS;

        auto updater_module = path_to_executable.parent_path();

#ifdef SUANPAN_WIN
        updater_module.append("updater.exe");
#else
        updater_module.append("updater");
#endif

        if(!exists(updater_module)) return SUANPAN_SUCCESS;

        suanpan_info("Checking for updates. To skip, delete or rename updater/updater.exe, or use the '-nu' flag.\n");

        auto terminal = std::istringstream("\"" + updater_module.string() + "\" " + std::to_string(100 * SUANPAN_MAJOR + 10 * SUANPAN_MINOR + SUANPAN_PATCH));

        return 0 == execute_command(terminal) ? SUANPAN_SUCCESS : SUANPAN_EXIT;
    }

    void print_header() {
        // ReSharper disable once CppIfCanBeReplacedByConstexprIf
        // ReSharper disable once CppDFAUnreachableCode
        if(0 != comm_rank) return;

        /***
         *                ____
         *      ___ _   _|  _ \ __ _ _ __
         *     / __| | | | |_) / _` | '_ \
         *     \__ \ |_| |  __/ (_| | | | |
         *     |___/\__,_|_|   \__,_|_| |_|
         *
         */
        constexpr auto header = "+--------------------------------------------------------+\n";
        suanpan_info(header);
        suanpan_info("|             ____             suanPan is an open source |\n");
        suanpan_info("|   ___ _   _|  _ \\ __ _ _ __     FEM framework (64-bit) |\n");
        suanpan_info("|  / __| | | | |_) / _` | '_ \\        {:>10} ({}.{}.{}) |\n", SUANPAN_CODE, SUANPAN_MAJOR, SUANPAN_MINOR, SUANPAN_PATCH);
        suanpan_info("|  \\__ \\ |_| |  __/ (_| | | | |        by tlc @ {} |\n", SUANPAN_REVISION);
        suanpan_info("|  |___/\\__,_|_|   \\__,_|_| |_|      all rights reserved |\n");
        suanpan_info("|                                 10.5281/zenodo.1285221 |\n");
        suanpan_info(header);
        // ReSharper disable once CppDFAConstantConditions
        if(support_emoji() && SUANPAN_COLOR) {
            static constexpr std::array POOL{"\xF0\x9F\x8C\x88", "\xF0\x9F\x8C\x8F", "\xF0\x9F\x8E\xA7", "\xF0\x9F\x8E\xB1", "\xF0\x9F\x91\xB9", "\xF0\x9F\x92\xBB", "\xF0\x9F\x94\x8B", "\xF0\x9F\x94\x94", "\xF0\x9F\x9A\x80", "\xF0\x9F\xA7\xA9"};
            arma_rng::set_seed_random();
            suanpan_info("|  \xF0\x9F\xA7\xAE https://github.com/TLCFEM/suanPan                  |\n");
            suanpan_info("|  \xF0\x9F\x93\x9A https://suanpan.tlcfem.top                         |\n");
            suanpan_info(header);
            suanpan_info("|  {} https://bit.ly/vsc-sp                              |\n", POOL[randi() % POOL.size()]);
        }
        else {
            suanpan_info("|  https://github.com/TLCFEM/suanPan                     |\n");
            suanpan_info("|  https://suanpan.tlcfem.top                            |\n");
            suanpan_info(header);
            suanpan_info("|  https://bit.ly/vsc-sp                                 |\n");
        }
        suanpan_info("{}\n", header);
    }

    std::filesystem::path whereami(const char* argv) {
        std::filesystem::path exe_path(argv);

        if(const auto length = wai_getExecutablePath(nullptr, 0, nullptr); length > 0) {
            const unique_ptr<char[]> buffer(new char[length + 1]);
            wai_getExecutablePath(buffer.get(), length, nullptr);
            buffer[length] = '\0';
            exe_path = buffer.get();
        }

        return weakly_canonical(exe_path);
    }

    bool catchtest_main(const int argc, char** argv) {
        constexpr auto empty_arg = "";
        for(auto I = 1; I < argc; ++I)
            if(is_equal_any(argv[I], "-ct", "--catch2test")) {
                for(auto J = 1; J <= I; ++J) argv[J] = const_cast<char*>(empty_arg);
                Catch::Session().run(argc, argv);
                return true;
            }

        return false;
    }
} // namespace

namespace suanpan::cli {
    void argument_parser(const int argc, char** argv) {
        // ReSharper disable once CppDFAUnreachableCode
        // ReSharper disable once CppDFAConstantConditions
        if(check_debugger()) return;

        if(0 == argc) return;

        SUANPAN_EXE = whereami(argv[0]);

        if(catchtest_main(argc, argv)) return;

        argparse::ArgumentParser program("suanPan", fmt::format("{}.{}.{}", SUANPAN_MAJOR, SUANPAN_MINOR, SUANPAN_PATCH), argparse::default_arguments::none);
        program.add_argument("-h", "--help").help("show this help message and exit").flag();
        program.add_argument("-v", "--version").help("show version information and exit").flag();
        program.add_argument("-t", "--test").help("run predefined test code and exit, mainly for quick debugging during development").flag();

        program.add_argument("-nc", "--no-color").help("suppress colors in terminal output").flag();
        program.add_argument("-np", "--no-print").help("suppress (most) terminal output").flag();
        program.add_argument("-nu", "--no-update").help("skip new version check on startup").flag();
        program.add_argument("-vb", "--verbose").help("enable (very) verbose terminal output").flag();

        program.add_argument("-f", "--input", "--input-file").help("specify path to the file containing input analysis").metavar("INPUT_FILE_PATH");
        program.add_argument("-o", "--output", "--output-file").help("specify path to the file for terminal output redirection").metavar("OUTPUT_FILE_PATH");

        wall_clock T;
        T.tic();

        const auto history_path = get_history_path();
        const auto history_path_string = history_path.generic_string();

        linenoise::SetHistoryMaxLen(4096);
        linenoise::LoadHistory(history_path_string.c_str());

        if(argc > 1) {
            try {
                program.parse_args(argc, argv);
            }
            catch(const std::exception& err) {
                suanpan_error("Fail to parse arguments: {}\n", err.what());
                return;
            }

            SUANPAN_PRINT = !program.get<bool>("-np");
            SUANPAN_COLOR = !program.get<bool>("-nc");
            SUANPAN_VERBOSE = program.get<bool>("-vb");

            if(program.get<bool>("-h")) {
                // ReSharper disable once CppIfCanBeReplacedByConstexprIf
                if(0 == comm_rank) suanpan_info("{}", program.help().str());
                return;
            }
            if(program.get<bool>("-t")) return test_mode();
            if(program.get<bool>("-v")) return print_version();

            if(!program.get<bool>("-nu") && SUANPAN_EXIT == check_version(SUANPAN_EXE)) return;

            const auto file_in = program.present("-f").value_or("");
            const auto file_out = program.present("-o").value_or("");

            const auto buffer_backup = SUANPAN_COUT.rdbuf();

            ofstream output_file;

            if(!file_out.empty()) {
                output_file.open(file_out);
                if(output_file.is_open()) SUANPAN_COUT.rdbuf(output_file.rdbuf());
                else
                    suanpan_error("Cannot open the output file \"{}\".\n", file_out);
            }

            print_header();
            const auto model = std::make_shared<Bead>();
            if(file_in.empty()) cli_mode(model);
            else {
                // Batch analysis prints heavily, offload the screen writes to the
                // print worker. The guard flushes everything before the stream
                // buffer is restored and before the interactive CLI starts.
                int code = SUANPAN_SUCCESS;
                {
                    const suanpan::AsyncPrintGuard guard;
                    code = process_file(model, file_in.c_str());
                }
                if(code != SUANPAN_EXIT) {
                    if(output_file.is_open()) {
                        SUANPAN_COUT.rdbuf(buffer_backup);
                        print_header();
                    }
                    cli_mode(model);
                }
            }
        }
        else {
            if(SUANPAN_EXIT == check_version(SUANPAN_EXE)) return;
            print_header();
            cli_mode(std::make_shared<Bead>());
        }

        linenoise::SaveHistory(history_path_string.c_str());

        // ReSharper disable once CppIfCanBeReplacedByConstexprIf
        if(comm_rank == 0) suanpan_highlight("\nPlease feel free to share feedback, start discussions, or request new features on the GitHub repository.\n");
        suanpan_info("\nTime Wasted: {:.4f} Seconds.\n", T.toc());
    }

    void print_version() {
        // ReSharper disable once CppIfCanBeReplacedByConstexprIf
        // ReSharper disable once CppDFAUnreachableCode
        if(0 != comm_rank) return;

        suanpan_info("Copyright (C) 2017-2027 Theodore Chang\n\n");
        suanpan_info("This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.\n\n");
        suanpan_info("This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.\n\n");
        suanpan_info("You should have received a copy of the GNU General Public License along with this program.  If not, see <https://www.gnu.org/licenses/>.\n\n\n");
        suanpan_info("suanPan is an open source FEM framework.\n");
        suanpan_info("    The binary ({}.{}.{}) is compiled on {} with the {} instruction set.\n", SUANPAN_MAJOR, SUANPAN_MINOR, SUANPAN_PATCH, SUANPAN_DATE,
#ifdef SUANPAN_AVX512
                     "AVX512"
#elif defined(SUANPAN_AVX2)
                     "AVX2"
#elif defined(SUANPAN_AVX)
                     "AVX"
#elif defined(SUANPAN_NEON) || defined(__ARM_NEON) || defined(__ARM_NEON__) || defined(__aarch64__) || defined(_M_ARM64)
                     "NEON"
#else
                     "SSE"
#endif
        );
        suanpan_info("    The source code of suanPan is hosted on GitHub. https://github.com/TLCFEM/suanPan/\n");
        suanpan_info("    The documentation is hosted on GitHub. https://suanpan.tlcfem.top/\n");
        suanpan_info("    The linear algebra support is provided by Armadillo ({}) with {}. https://arma.sourceforge.net/\n", arma_version::as_string(),
#ifdef SUANPAN_MKL
                     "Intel oneAPI Math Kernel Library (MKL)"
#elif defined(SUANPAN_AOCL)
                     "AMD Optimizing CPU Libraries (AOCL)"
#else
                     "OpenBLAS"
#endif
        );
        suanpan_info("    The {}-bit indexing is used in Armadillo {} local static stack array.\n",
#ifdef ARMA_64BIT_WORD
                     "64",
#else
                     "32",
#endif
#if ARMA_MAT_PREALLOC == 0
                     "without"
#else
                     "with"
#endif

        );
#ifdef SUANPAN_CUDA
        suanpan_info("    The GPCPU solvers are provided by CUDA ({}). https://developer.nvidia.com/about-cuda/\n", CUDA_VERSION);
#endif
#ifdef SUANPAN_MAGMA
        int major, minor, micro;
        magma_version(&major, &minor, &micro);
        suanpan_info("    The GPCPU solvers are provided by MAGMA ({}.{}.{}). https://icl.utk.edu/magma/\n", major, minor, micro);
#endif
#ifdef SUANPAN_MT
        suanpan_info("    The shared-memory parallelism support is implemented via TBB ({}) library. https://github.com/oneapi-src/oneTBB/\n", TBB_runtime_interface_version());
#endif
#ifdef SUANPAN_DISTRIBUTED
        suanpan_info("    The distributed-memory parallelism (MPI on clusters) support is enabled.\n");
#endif
#ifdef SUANPAN_VTK
        suanpan_info("    The visualisation support is implemented via VTK ({}) library. https://vtk.org/\n", vtkVersion::GetVTKVersion());
#endif
        suanpan_info("\n\n[From Wikipedia] Deneb is a blue supergiant star in the constellation of Cygnus. It is the brightest star in the constellation and the 19th brightest in the night sky, with an apparent magnitude slightly varying between +1.21 and +1.29. Deneb is one of the vertices of the asterism known as the Summer Triangle and the \"head\" of the Northern Cross.\n");
    }

    void cli_mode(const shared_ptr<Bead>& model) {
        // ReSharper disable once CppIfCanBeReplacedByConstexprIf
        if(comm_size > 1) {
            suanpan_error("CLI mode is not available on distributed platforms.\n");
            return;
        }

        const auto history_path = get_history_path();

        // ReSharper disable once CppIfCanBeReplacedByConstexprIf
        // ReSharper disable once CppRedundantBooleanExpressionArgument
        if(!exists(history_path)) {
            suanpan_info("To go through a brief introduction, use '");
            suanpan_highlight("overview");
            suanpan_info("'.\nTo check the build info, use '");
            suanpan_highlight("version");
            suanpan_info("'.\nTo exit, type in '");
            suanpan_highlight("exit");
            suanpan_info("' or '");
            suanpan_highlight("quit");
            suanpan_info("'.\n\n");
        }

        static constexpr std::array TOP_LEVEL_COMMANDS{
            "amplitude",
            "analyse",
            "analyze",
            "benchmark",
            "clear",
            "command",
            "constraint",
            "converger",
            "criterion",
            "delete",
            "disable",
            "domain",
            "element",
            "enable",
            "erase",
            "example",
            "exit",
            "expression",
            "file",
            "fullname",
            "group",
            "import",
            "initial",
            "integrator",
            "interaction",
            "license",
            "list",
            "load",
            "material",
            "modifier",
            "mute",
            "node",
            "orientation",
            "overview",
            "peek",
            "plot",
            "precheck",
            "protect",
            "pwd",
            "qrcode",
            "quit",
            "recorder",
            "remove",
            "reset",
            "response_spectrum",
            "save",
            "sdof_response",
            "section",
            "set",
            "sleep",
            "solver",
            "step",
            "summary",
            "suspend",
            "t",
            "terminal",
            "upsampling",
            "use",
            "var",
            "variable",
            "version",
        };

        static constexpr std::array ELEMENT_TYPES{
            "Allman",
            "B21",
            "B21EH",
            "B21EL",
            "B21H",
            "B31",
            "B31OS",
            "C3D20",
            "C3D4",
            "C3D8",
            "C3D8I",
            "C3D8R",
            "CAX3",
            "CAX4",
            "CAX8",
            "CIN3D8",
            "CINP4",
            "CP3",
            "CP4",
            "CP4I",
            "CP4R",
            "CP5",
            "CP6",
            "CP7",
            "CP8",
            "CPE8",
            "CPE8R",
            "CPS8",
            "CSMQ4",
            "CSMQ5",
            "CSMQ6",
            "CSMQ7",
            "CSMQ8",
            "CSMT3",
            "CSMT6",
            "Contact2D",
            "Contact3D",
            "DC3D4",
            "DC3D4M",
            "DC3D8",
            "DC3D8M",
            "DCP3",
            "DCP3M",
            "DCP4",
            "DCP4M",
            "DKT3",
            "DKT4",
            "DKTS3",
            "Damper01",
            "Damper02",
            "Damper03",
            "Damper04",
            "Damper05",
            "Damper06",
            "EB21",
            "EB31OS",
            "Embedded2D",
            "Embedded3D",
            "F21",
            "F21H",
            "F31",
            "GCMQ",
            "GCMQG",
            "GCMQI",
            "GCMQL",
            "GQ12",
            "Joint",
            "MVLEM",
            "Mass",
            "Mass2D",
            "Mass3D",
            "MassPoint2D",
            "MassPoint3D",
            "Mindlin",
            "NMB21",
            "NMB21EH",
            "NMB21EL",
            "NMB31",
            "NonlocalC3D8",
            "NonlocalCP4",
            "PCPE4DC",
            "PCPE4UC",
            "PCPE8DC",
            "PCPE8UC",
            "PS",
            "PatchCube",
            "PatchQuad",
            "QE2",
            "S4",
            "SGCMQG",
            "SGCMQI",
            "SGCMQL",
            "SGCMS",
            "SingleSection2D",
            "SingleSection3D",
            "SphericalParticle2D",
            "SphericalParticle3D",
            "Spring01",
            "Spring02",
            "T2D2",
            "T2D2S",
            "T3D2",
            "T3D2S",
            "Tie",
            "TranslationConnector2D",
            "TranslationConnector3D",
        };

        static constexpr std::array MATERIAL_TYPES{
            "AFCO1D",
            "AFC",
            "AFC01",
            "AFC02",
            "AFCS",
            "AFC03",
            "AFCN",
            "AbaqusCDP",
            "ArmstrongFrederick",
            "ArmstrongFrederick1D",
            "AsymmElastic1D",
            "Axisymmetric",
            "AxisymmetricElastic",
            "BWBN",
            "Balloon",
            "Balloon1D",
            "Bilinear1D",
            "BilinearCC",
            "BilinearDP",
            "BilinearElastic1D",
            "BilinearHoffman",
            "BilinearJ2",
            "BilinearMises1D",
            "BilinearOO",
            "BilinearPO",
            "BilinearPeric",
            "BilinearTsaiWu",
            "BilinearViscosity",
            "BlatzKo",
            "BoucWen",
            "CDP",
            "CDPM2",
            "CDPM2ISO",
            "CDPM2ANISO",
            "CDPM2NO",
            "Concrete21",
            "Concrete22",
            "ConcreteCM",
            "ConcreteExp",
            "ConcreteK4",
            "ConcreteTable",
            "ConcreteTsai",
            "CoulombFriction",
            "CustomCC",
            "CustomCDP",
            "CustomDP",
            "CustomElastic1D",
            "CustomGurson",
            "CustomGurson1D",
            "CustomHoffman",
            "CustomJ2",
            "CustomMises1D",
            "CustomStrainDegradation",
            "CustomStressDegradation",
            "CustomTsaiWu",
            "CustomViscosity",
            "DafaliasManzari",
            "Dhakal",
            "DuncanSelig",
            "Elastic1D",
            "Elastic2D",
            "Elastic3D",
            "IsotropicElastic3D",
            "NonlocalElastic3D",
            "NonlocalIsotropicElastic3D",
            "ElasticOS",
            "ExpCC",
            "ExpDP",
            "ExpGurson",
            "ExpGurson1D",
            "ExpHoffman",
            "ExpJ2",
            "ExpMises1D",
            "ExpTsaiWu",
            "Flag01",
            "Flag02",
            "Fluid",
            "Gap01",
            "Kelvin",
            "Laminated",
            "LinearDamage",
            "MPF",
            "Maxwell",
            "MooneyRivlin",
            "MultiSubloading1D",
            "MultilinearElastic1D",
            "MultilinearJ2",
            "MultilinearMises1D",
            "MultilinearOO",
            "MultilinearPO",
            "NLE1D01",
            "NLE3D01",
            "NonlocalBilinearJ2",
            "Nonviscous01",
            "OS146",
            "OS146S",
            "OrthotropicElastic3D",
            "ParabolicCC",
            "Parallel",
            "PlaneStrain",
            "PlaneStress",
            "PlaneSymmetric13",
            "PlaneSymmetric23",
            "PolyElastic1D",
            "PolyJ2",
            "Prestrain",
            "RambergOsgood",
            "Rebar2D",
            "Rebar3D",
            "Rotation2D",
            "Rotation3D",
            "Sequential",
            "SimpleSand",
            "Sinh1D",
            "SlipLock",
            "Stacked",
            "SteelBRB",
            "Subloading",
            "Subloading1D",
            "SubloadingViscous1D",
            "Substepping",
            "TableCDP",
            "TableGurson",
            "Tanh1D",
            "TimberPD",
            "TrilinearStrainDegradation",
            "Trivial",
            "Uniaxial",
            "VAFCRP",
            "VAFCRP1D",
            "Viscosity01",
            "Viscosity02",
            "YLD0418P",
            "YLD0418PISO",
            "Yeoh",
        };

        const auto suggest_types = [](const std::string& first_word, const std::string& line, const size_t pos, std::vector<linenoise::Completion>& completions) {
            if(!is_equal(first_word, "element") && !is_equal(first_word, "material")) return;

            const auto first_word_end = line.find(' ');
            if(first_word_end == std::string::npos) return;
            const auto found = line.find_first_not_of(' ', first_word_end);
            const auto second_start = found == std::string::npos ? line.length() : found;
            if(pos < second_start) return;

            const auto second_end = line.find(' ', second_start);
            const auto boundary = second_end == std::string::npos ? line.length() : second_end;
            if(pos > boundary) return;

            const auto prefix = line.substr(second_start, pos - second_start);
            if(is_equal(first_word, "element")) {
                for(const auto& type : ELEMENT_TYPES)
                    if(if_startswith(type, prefix)) completions.push_back({.text = std::string{type}, .start = second_start, .end = boundary});
            }
            else if(is_equal(first_word, "material")) {
                for(const auto& type : MATERIAL_TYPES)
                    if(if_startswith(type, prefix)) completions.push_back({.text = std::string{type}, .start = second_start, .end = boundary});
            }
        };

        linenoise::SetCompletionCallback(
            [&](const char* buf, const size_t pos, std::vector<linenoise::Completion>& completions) {
                const std::string line{buf};

                const auto first_word_end = line.find(' ');

                if(const auto boundary = first_word_end == std::string::npos ? line.length() : first_word_end; pos <= boundary) {
                    const auto prefix = line.substr(0, pos);
                    for(const auto& command : TOP_LEVEL_COMMANDS)
                        if(if_startswith(command, prefix)) completions.push_back({.text = std::string{command}, .start = 0, .end = boundary});
                }
                else if(boundary < line.length()) suggest_types(line.substr(0, first_word_end), line, pos, completions);
            }
        );

        std::string prompt{"suanPan ~<> "};
        if(SUANPAN_COLOR) prompt = fmt::format(fmt::emphasis::bold | fg(fmt::color::deep_sky_blue), "{}", prompt);

        std::string all_line;
        while(true) {
            std::string command_line;
            if(linenoise::Readline(prompt.c_str(), command_line)) break;
            if(!normalise_command(all_line, command_line)) continue;
            // now process the command
            if(process_command(model, all_line) == SUANPAN_EXIT) return;
            linenoise::AddHistory(all_line.c_str());
            all_line.clear();
        }
    }

#ifdef SUANPAN_MSVC
#pragma warning(pop)
#endif
} // namespace suanpan::cli
