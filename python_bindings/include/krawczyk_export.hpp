//This file is part of Bertini 2.
//
//python/krawczyk_export.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/krawczyk_export.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/krawczyk_export.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

/**
\file python/krawczyk_export.hpp

\brief Exposes the Krawczyk test (an interval certificate that a box holds exactly one root of
a square system) to Python, in the interval submodule.
*/

#pragma once

#include "python_common.hpp"

namespace bertini {
namespace python {

/**
\brief Export the krawczyk free functions and the KrawczykVerdict enumeration into the interval submodule.

Call after ExportInterval(), which makes that submodule.
*/
void ExportKrawczyk();

} // namespace python
} // namespace bertini
