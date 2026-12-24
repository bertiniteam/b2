//This file is part of Bertini 2.
//
//numerical_irreducible_decomposition.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//numerical_irreducible_decomposition.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with numerical_irreducible_decomposition.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/numerical_irreducible_decomposition.cpp  Tests the NID algorithm.
*/

#include "bertini2/system/precon.hpp"
#include "bertini2/nag_algorithms/numerical_irreducible_decomposition.hpp"
#include "bertini2/endgames.hpp"
#include "bertini2/system/start_systems.hpp"
#include <boost/test/unit_test.hpp>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace numerical_irreducible_decomposition_tests {

BOOST_AUTO_TEST_SUITE(nid)


    BOOST_AUTO_TEST_CASE(basics1)
    {

    }


BOOST_AUTO_TEST_SUITE_END()

} // namespace numerical_irreducible_decomposition_tests
