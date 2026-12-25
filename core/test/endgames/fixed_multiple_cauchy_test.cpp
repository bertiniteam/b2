//This file is part of Bertini 2.
//
//fixed_multiple_cauchy_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//fixed_multiple_cauchy_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with fixed_multiple_cauchy_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include <iostream>
#include <boost/test/unit_test.hpp>

#include "bertini2/system/start_systems.hpp"
#include "bertini2/num_traits.hpp"

#include "bertini2/endgames/fixed_prec_endgame.hpp"
#include "bertini2/endgames/cauchy.hpp"

#include "bertini2/endgames/observers.hpp"
#include "bertini2/trackers/observers.hpp"


// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace fixed_multiple_cauchy_test_tests {

BOOST_AUTO_TEST_SUITE(fixed_multiple_cauchy_endgame, * boost::unit_test::label("slow"))



BOOST_AUTO_TEST_SUITE(generic_tests_precision_16)


using namespace bertini::endgame;

using TrackerType = bertini::tracking::MultiplePrecisionTracker; // select a tracker type
using TestedEGType = EndgameSelector<TrackerType>::Cauchy;
auto TestedPredictor = bertini::tracking::Predictor::HeunEuler;
unsigned ambient_precision = bertini::DoublePrecision();

#include "test/endgames/generic_cauchy_test.hpp"

BOOST_AUTO_TEST_SUITE_END() // generic tests at some precision




BOOST_AUTO_TEST_SUITE(generic_tests_precision_30)


using namespace bertini::endgame;

using TrackerType = bertini::tracking::MultiplePrecisionTracker; // select a tracker type
using TestedEGType = EndgameSelector<TrackerType>::Cauchy;
auto TestedPredictor = bertini::tracking::Predictor::HeunEuler;
unsigned ambient_precision = 30;

#include "test/endgames/generic_cauchy_test.hpp"

BOOST_AUTO_TEST_SUITE_END() // generic tests at some precision




BOOST_AUTO_TEST_SUITE(generic_tests_precision_50)


using namespace bertini::endgame;

using TrackerType = bertini::tracking::MultiplePrecisionTracker; // select a tracker type
using TestedEGType = EndgameSelector<TrackerType>::Cauchy;
auto TestedPredictor = bertini::tracking::Predictor::HeunEuler;
unsigned ambient_precision = 50;

#include "test/endgames/generic_cauchy_test.hpp"

BOOST_AUTO_TEST_SUITE_END() // generic tests at some precision


BOOST_AUTO_TEST_SUITE_END() // the overall test suite for fixed multiple

} // namespace fixed_multiple_cauchy_test_tests
