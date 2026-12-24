//This file is part of Bertini 2.
//
//test/utility/scoped_precision.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/utility/scoped_precision.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/utility/scoped_precision.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/utility/scoped_precision.hpp

\brief A default precision that holds for a scope and is given back however the scope ends.
*/

#pragma once

#include "bertini2/mpfr_extensions.hpp"

namespace bertini {
namespace test {

/**
\brief Sets the default precision, and restores the one before when it goes out of scope.

The default precision belongs to the whole process: a test that set it and did not set it back
changed what every later test of its process computed, so a suite passed or failed depending on
what ran before it.  Every suite must pass alone (ADR-0106).
*/
class ScopedDefaultPrecision
{
public:
    /// Make `digits` the default precision.
    /// \param digits The default precision for the scope, in decimal digits.
    explicit ScopedDefaultPrecision(unsigned digits) : previous_(bertini::DefaultPrecision())
    {
        bertini::DefaultPrecision(digits);
    }

    /// Restore the default precision from before.
    ~ScopedDefaultPrecision() { bertini::DefaultPrecision(previous_); }

    ScopedDefaultPrecision(ScopedDefaultPrecision const&) = delete;
    ScopedDefaultPrecision& operator=(ScopedDefaultPrecision const&) = delete;

private:
    unsigned previous_;   ///< The default precision to restore.
};

} // namespace test
} // namespace bertini
