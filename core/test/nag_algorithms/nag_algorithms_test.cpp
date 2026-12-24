//This file is part of Bertini 2.
//
//endgames_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//nag_algorithms_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with nag_algorithms_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/nag_algorithms_test.cpp:  main source file for the algorithm testing executable for Bertini2
*/




#define BOOST_ALL_DYN_LINK 1

//this #define MUST appear before #include <boost/test/unit_test.hpp>
#define BOOST_TEST_MODULE "Bertini 2 NAG Algorithm Testing"
#include <boost/test/unit_test.hpp>

#define BERTINI_TEST_MODULE "nag_algorithms"
#include "bertini2/mpfr_extensions.hpp"
#include "test/utility/enable_logging.hpp"

#include <cstdlib>

// Recording is opt-in, but a BERTINI_RECORDS_DIR in the shell that runs the tests turns it
// on.  Tests must be hermetic: with it on, a bare solve would recall paths recorded by a
// PREVIOUS ctest run, silently changing what a rerun actually exercises.  Records tests
// attach their own directories via RecordTo, which always wins over the ambient resolution.
struct RecordsOffInTests
{
    /// Export the explicit records-off sentinel for the whole test module.
    RecordsOffInTests()
    {
#ifdef _WIN32
        _putenv_s("BERTINI_RECORDS_DIR", "none");
#else
        setenv("BERTINI_RECORDS_DIR", "none", 1);
#endif
    }
};

BOOST_GLOBAL_FIXTURE( RecordsOffInTests );

// deliberately left blank.  link other files with this one.
