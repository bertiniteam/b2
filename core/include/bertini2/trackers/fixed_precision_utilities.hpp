//This file is part of Bertini 2.
//
//fixed_precision_utilities.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//fixed_precision_utilities.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with fixed_precision_utilities.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#pragma once

#include "bertini2/trackers/config.hpp"


namespace bertini{ namespace tracking {
namespace fixed{

// The endgames' precision hook, for fixed precision: everything is at one precision already, and
// cannot be changed, so each overload returns that precision and changes nothing.

/// \brief The precision of double times and samples: DoublePrecision.
inline
unsigned EnsureAtUniformPrecision(TimeCont<complex_dbl> const & /*times*/, SampCont<complex_dbl> const & /*samples*/)
{
    return DoublePrecision();
}

/// \brief The precision of double times, samples and derivatives: DoublePrecision.
inline
unsigned EnsureAtUniformPrecision(TimeCont<complex_dbl> const & /*times*/, SampCont<complex_dbl> const & /*samples*/, SampCont<complex_dbl> const & /*derivatives*/)
{
    return DoublePrecision();
}


/// \brief The precision of the samples, all at one precision: changes nothing.
inline
unsigned EnsureAtUniformPrecision(TimeCont<complex_mp> const & /*times*/, SampCont<complex_mp> const & samples)
{
    return MaxPrecision(samples);
}


/// \brief The precision of the samples and derivatives, all at one precision: changes nothing.
inline
unsigned EnsureAtUniformPrecision(TimeCont<complex_mp> const & /*times*/, SampCont<complex_mp> const & samples, SampCont<complex_mp> const & derivatives)
{
    return max(MaxPrecision(samples),
               MaxPrecision(derivatives));
}


}}} // re: namespaces
