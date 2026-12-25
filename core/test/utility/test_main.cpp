//This file is part of Bertini 2.
//
//test/utility/test_main.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/utility/test_main.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/utility/test_main.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/utility/test_main.cpp

\brief The one Boost.Test main of every C++ test executable, and the fixtures they all share.

Compiled once and linked into each test executable (core/CMakeLists.txt,
b2_add_test_executable), so no test source defines BOOST_TEST_MODULE.  How Boost.Test is
linked (shared or static) comes from the Boost package CMake found, through the
definitions its targets carry; no test source says it either.
*/

#define BOOST_TEST_MODULE "Bertini 2"
#include <boost/test/unit_test.hpp>

#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <string>

#include "bertini2/logging.hpp"
#include "test/utility/scratch_dir.hpp"

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace {

/// The executable's name, without directory or extension: what ctest's test names start with.
std::string ExecutableName()
{
    auto const& master = boost::unit_test::framework::master_test_suite();
    if (master.argc < 1 || master.argv[0] == nullptr)
        return "bertini2_tests";
    return std::filesystem::path(master.argv[0]).stem().string();
}

/// What ctest says distinguishes this process's log from its siblings' (BERTINI_TEST_LOG_SUFFIX), or "".
std::string LogSuffix()
{
    char const* suffix = std::getenv("BERTINI_TEST_LOG_SUFFIX");
    if (suffix == nullptr)
        return "";
    std::string safe;
    for (char const* c = suffix; *c != '\0'; ++c)
        safe += (std::isalnum(static_cast<unsigned char>(*c)) || *c == '_' || *c == '-') ? *c : '.';
    return safe;
}

/// The level the tests log at: BERTINI_TEST_LOG_LEVEL (trace, debug, info, warning, error, fatal), or warning.
bertini::logging::severity_level TestLogLevel()
{
    using level = bertini::logging::severity_level;
    char const* asked = std::getenv("BERTINI_TEST_LOG_LEVEL");
    if (asked == nullptr)
        return level::warning;
    std::string const name(asked);
    for (auto const candidate : {level::trace, level::debug, level::info, level::warning, level::error, level::fatal})
        if (name == boost::log::trivial::to_string(candidate))
            return candidate;
    return level::warning;
}

} // namespace

/**
Names the module for the executable, and writes the library's log to
`bertini2_tests_<executable><suffix>_<n>.log` in the working directory: warnings and errors only,
unless BERTINI_TEST_LOG_LEVEL asks for more (trace, when chasing a failure).  It was trace for
every test, about 20 MB per run of test_nag_algorithms, which nobody read.  ctest runs the
suites of one executable as separate processes at the same time (#635), and gives each the
suffix `_<suite>` in BERTINI_TEST_LOG_SUFFIX, so two processes never share a log.  (The
--run_test filter itself cannot be read here: with Boost.Test a shared library, its runtime
parameters are typed by addresses inside that library.)
*/
struct NameAndLog
{
    NameAndLog()
    {
        auto const name = ExecutableName();
        boost::unit_test::framework::master_test_suite().p_name.value = name;
        bertini::logging::Logging::Init("bertini2_tests_" + name + LogSuffix() + "_%N.log",
                                        "%Message%", 10 * 1024 * 1024, TestLogLevel());
    }
};

BOOST_TEST_GLOBAL_FIXTURE(NameAndLog);

/**
Recording is opt-in, but a BERTINI_RECORDS_DIR in the shell that runs the tests turns it on.
Tests must be hermetic: with it on, a bare solve would recall paths recorded by a previous run,
silently changing what a rerun exercises.  Records tests attach their own directories via
RecordTo, which always wins over the ambient resolution, and a test of the ambient resolution
sets the variable itself.
*/
struct RecordsOffInTests
{
    /// Export the explicit records-off sentinel for the whole test process.
    RecordsOffInTests()
    {
#ifdef _WIN32
        _putenv_s("BERTINI_RECORDS_DIR", "none");
#else
        setenv("BERTINI_RECORDS_DIR", "none", 1);
#endif
    }
};

BOOST_TEST_GLOBAL_FIXTURE(RecordsOffInTests);

namespace {

/// The scratch directory's path for this process, whether or not it exists yet.
std::filesystem::path ScratchPath()
{
#ifdef _WIN32
    auto const pid = _getpid();
#else
    auto const pid = getpid();
#endif
    return std::filesystem::temp_directory_path() / ("b2_tests_" + std::to_string(pid));
}

} // namespace

std::filesystem::path bertini::test::ScratchRoot()
{
    static std::filesystem::path const root = [] {
        auto const path = ScratchPath();
        std::filesystem::remove_all(path);   // a directory left by an earlier process with this pid
        std::filesystem::create_directories(path);
        return path;
    }();
    return root;
}

/// Removes this process's scratch directory when its tests end (see scratch_dir.hpp).
struct RemoveScratchAtExit
{
    /// Nothing to set up: the directory is made on first use.
    RemoveScratchAtExit() = default;

    /// Remove the directory, if a test made it; a file still open (on Windows) leaves it be.
    ~RemoveScratchAtExit()
    {
        std::error_code ignored;
        std::filesystem::remove_all(ScratchPath(), ignored);
    }
};

BOOST_TEST_GLOBAL_FIXTURE(RemoveScratchAtExit);
