//This file is part of Bertini 2.
//
//python/determinant_export.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/determinant_export.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/determinant_export.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/determinant_export.hpp:  Header file for exposing determinants and minors of
//  matrices of nodes to python (ADR-0131).

#pragma once

#ifndef BERTINI_PYTHON_DETERMINANT_EXPORT_HPP
#define BERTINI_PYTHON_DETERMINANT_EXPORT_HPP

#include "python_common.hpp"

namespace bertini{
    namespace python{

        /// \brief Expose MinorExpander, determinant and minors into the current scope (the
        /// function_tree module).
        void ExportDeterminants();

    }
}

#endif
