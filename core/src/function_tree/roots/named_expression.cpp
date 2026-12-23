//This file is part of Bertini 2.
//
//src/function_tree/roots/named_expression.cpp is free software: you can redistribute it and/or
//modify it under the terms of the GNU General Public License as published by the Free Software
//Foundation, either version 3 of the License, or (at your option) any later version.
//
//src/function_tree/roots/named_expression.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
//PARTICULAR PURPOSE.  See the GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License along with
//src/function_tree/roots/named_expression.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

#include "bertini2/function_tree.hpp"
#include "bertini2/common/error.hpp"

namespace bertini{
namespace node{








const std::shared_ptr<Node> & NamedExpression::EntryNode() const
{
    assert (entry_node_!=nullptr);

    return entry_node_;
}




void NamedExpression::EnsureNotEmpty() const
{
    if (entry_node_==nullptr)
    {
        throw InternalError("NamedExpression node type has empty entry node");
    }
}

std::shared_ptr<Node> NamedExpression::DifferentiateImpl(std::shared_ptr<Variable> const& v) const
{
    return entry_node_->Differentiate(v);
}

int NamedExpression::DegreeImpl(std::shared_ptr<Variable> const& v) const
{
    return entry_node_->Degree(v);
}


int NamedExpression::Degree(VariableGroup const& vars) const
{
    return entry_node_->Degree(vars);
}

std::vector<int> NamedExpression::MultiDegreeImpl(VariableGroup const& vars) const
{

    std::vector<int> deg(vars.size());
    for (auto iter = vars.begin(); iter!= vars.end(); ++iter)
    {
        *(deg.begin()+(iter-vars.begin())) = this->DegreeImpl(*iter);   // never Degree(): this node's record is being made from this
    }
    return deg;
}


std::shared_ptr<Node> NamedExpression::Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const
{
    auto homogenized_entry = entry_node_->Homogenized(vars, homvar);
    if (homogenized_entry == entry_node_)
        return std::const_pointer_cast<Node>(shared_from_this());  // unchanged -- share
    // functional: a fresh NamedExpression wrapping the homogenized entry; the original is
    // untouched, so a user (or another System) holding this node never observes it change.
    return NamedExpression::Make(homogenized_entry, name());
}

std::shared_ptr<Node> NamedExpression::Subs(SubstitutionMap const& substitutions) const
{
    auto new_entry = entry_node_->Subs(substitutions);
    if (new_entry == entry_node_)
        return std::const_pointer_cast<Node>(shared_from_this());  // nothing substituted -- share, name preserved
    // A substitution changed the contents, so this is no longer "the" named expression: return the
    // bare substituted entry, un-named (substitution destroys named-ness).
    return new_entry;
}

bool NamedExpression::IsHomogeneous(std::shared_ptr<Variable> const& v) const
{
    return entry_node_->IsHomogeneous(v);
}

bool NamedExpression::IsHomogeneous(VariableGroup const& vars) const
{
    return entry_node_->IsHomogeneous(vars);
}




} // re: namespace node
} // re: namespace bertini
