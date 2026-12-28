//This file is part of Bertini 2.
//
//optionally_named.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//optionally_named.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with optionally_named.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file bertini2/system/blocks/optionally_named.hpp

\brief The name a structured block may be given.
*/

#pragma once

#include <string>
#include <utility>

namespace bertini {
namespace blocks {

/**
\brief A block that may be given a name.

A name is never required: a block has one only when somebody gave it one, and any number of
blocks without a name can sit in one System.  The System a block is added to refuses a name
another of its blocks, or one of its variables, already has.  The name is part of the block's
identity in the System's content digest.

A block class derives from this and archives `name_` itself.  A class with a hand-written copy
constructor or copy assignment copies this base in them.
*/
class OptionallyNamed
{
public:
    /// \brief The block's name.
    /// \return The name, empty when the block has none.
    std::string const& Name() const { return name_; }

    /// \brief Whether the block was given a name.
    /// \return Whether the name is not empty.
    bool HasName() const { return !name_.empty(); }

    /// \brief Give the block a name, or take it away with an empty one.
    /// \param name The new name.
    void Name(std::string name) { name_ = std::move(name); }

protected:
    std::string name_;  ///< the name, empty when the block has none
};

} // namespace blocks
} // namespace bertini
