//This file is part of Bertini 2.
//
//nag_algorithms/common/algorithm_base.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//nag_algorithms/common/algorithm_base.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with nag_algorithms/common/algorithm_base.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file nag_algorithms/common/algorithm_base.hpp

\brief provides a common base type for algorithms to inherit from, for the abstraction layer above for calling them from blackbox-type programs
*/

#pragma once

#include "bertini2/detail/observable.hpp"

#include <memory>

namespace bertini{

namespace algorithm {

    /**
    \brief Type-erased base for what an algorithm's run produces.

    An algorithm's own result type derives from it, so that code which holds only an
    AnyAlgorithm can carry a result without knowing its type, and recover the type with
    dynamic_cast.
    */
    struct AnyResult
    {
        virtual ~AnyResult() = default;
    };

    /**
    \brief Type-erased base for all nag algorithms, exposing a single Run() entry point.

    Observable, so that being watchable is a property of being an algorithm rather than
    something each one remembers to add: anything holding an AnyAlgorithm can attach an
    observer to it.  Virtually inherited, because the concrete algorithms reach this base
    through their own type-erased bases (AnyZeroDim, AnyNID) and must not end up with two
    observer lists.
    */
    struct AnyAlgorithm : public virtual Observable
    {

        /// \brief Run the algorithm and return what it produced; null if it produces nothing.
        virtual
        std::unique_ptr<AnyResult> Run() = 0;

        virtual ~AnyAlgorithm() = default;
    };
}
}
