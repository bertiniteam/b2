//This file is part of Bertini 2.
//
//test/utility/class_globals.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/utility/class_globals.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/utility/class_globals.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/utility/class_globals.hpp

\brief The values the tests of the core classes share: tolerances, a precision, and a few numbers.

Defined, with the fixture that sets their precision, in class_globals.cpp, which test_numbers,
test_intervals, test_symbolics, test_system, test_start_systems and test_records link.  Declared
at global scope, outside any test file's namespace.
*/

#pragma once

#include <string>

#include "bertini2/num_traits.hpp"

extern const double relaxed_threshold_clearance_d;
extern const double threshold_clearance_d;
extern bertini::real_mp threshold_clearance_mp;
extern const unsigned CLASS_TEST_MPFR_DEFAULT_DIGITS;

extern const std::string xstr_real;
extern const std::string xstr_imag;
extern const std::string ystr_real;
extern const std::string ystr_imag;
extern const std::string astr_real;
extern const std::string astr_imag;
extern const std::string bstr_real;
extern const std::string bstr_imag;
extern const std::string pstr_real;
extern const std::string pstr_imag;
extern const std::string zstr_real;
extern const std::string zstr_imag;

extern const bertini::complex_dbl xnum_dbl;
extern const bertini::complex_dbl ynum_dbl;
extern const bertini::complex_dbl znum_dbl;
extern const bertini::complex_dbl anum_dbl;
extern const bertini::complex_dbl bnum_dbl;
extern const bertini::complex_dbl pnum_dbl;

extern bertini::complex_mp xnum_mpfr;
extern bertini::complex_mp ynum_mpfr;
extern bertini::complex_mp znum_mpfr;
extern bertini::complex_mp anum_mpfr;
extern bertini::complex_mp bnum_mpfr;
extern bertini::complex_mp pnum_mpfr;
