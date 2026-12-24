//This file is part of Bertini 2.
//
//python/interval_export.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/interval_export.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/interval_export.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/interval_export.hpp:  Header file for exposing the multiprecision interval types to python.

#pragma once
#ifndef BERTINI_PYTHON_INTERVAL_EXPORT_HPP
#define BERTINI_PYTHON_INTERVAL_EXPORT_HPP

#include "python_common.hpp"
#include "eigenpy_interaction.hpp"

#include <bertini2/interval_mp.hpp>

namespace bertini{
    namespace python{

        /**
        \brief Expose the multiprecision interval types, `real_iv_mp` and `complex_iv_mp`, as the
        submodule `interval`: the scalar classes, their numpy dtypes and the ufunc loops those
        dtypes support.

        Must run after ExportMpfr (the constructors and the numpy casts take `real_mp` and
        `complex_mp`) and before anything that returns a vector of intervals (ExportAllSystems).
        */
        void ExportInterval();

    }
}

#endif
