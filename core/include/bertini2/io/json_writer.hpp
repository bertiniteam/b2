//This file is part of Bertini 2.
//
//json_writer.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//json_writer.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with json_writer.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file json_writer.hpp

\brief Render a System's structure as JSON: named fields for its parts.

This is the *presentation* view of a system for the structured records directory --
variable groups, path variable, functions, patches -- machine-parseable with one
`json.load`.  Classic (Bertini 1) syntax is deliberately NOT used here: classic is an
input/compatibility format for replicating results in that software, and it cannot
express bertini2's block structure.  The exact, identity-bearing form of a system is
its canonical encoding (`b2sysenc`, ADR-0042); this view is derived and regenerable.
*/

#pragma once

#include <boost/json.hpp>

#include "bertini2/system/system.hpp"
#include "bertini2/function_tree/find.hpp"

#include <ostream>
#include <streambuf>
#include <string>
#include <variant>

namespace bertini{
    namespace io{

        /// \brief The most characters SystemPartsJson writes for one expression.
        constexpr std::size_t kMaxRenderedExpression = 2000;

        /**
        \brief An expression as text, cut off (and marked `...`) after a number of characters.

        Printing writes a shared subexpression out at every place it is used, so the text of a
        nested product or a determinant can be exponentially longer than the expression.  The
        printing itself stops at the limit, so the time is bounded too, not only the length.

        \param n The expression to render.
        \param limit The most characters of the expression to keep.
        \return The text, ending in ` ...` when it was cut.
        */
        inline std::string BoundedExpressionText(node::Node const& n, std::size_t limit = kMaxRenderedExpression)
        {
            struct LimitReached {};
            class BoundedBuffer : public std::streambuf
            {
            public:
                explicit BoundedBuffer(std::size_t limit) : limit_(limit) {}
                std::string text;   // what was written, up to the limit
            protected:
                int_type overflow(int_type c) override
                {
                    if (traits_type::eq_int_type(c, traits_type::eof()))
                        return traits_type::not_eof(c);
                    char const one = traits_type::to_char_type(c);
                    xsputn(&one, 1);
                    return c;
                }
                std::streamsize xsputn(char const* s, std::streamsize count) override
                {
                    auto const room = limit_ - text.size();
                    if (static_cast<std::size_t>(count) > room)
                    {
                        text.append(s, room);
                        throw LimitReached{};
                    }
                    text.append(s, static_cast<std::size_t>(count));
                    return count;
                }
            private:
                std::size_t limit_;
            };

            BoundedBuffer buffer(limit);
            std::ostream out(&buffer);
            out.exceptions(std::ios::badbit);   // let LimitReached out of the insertion operators
            try
            {
                out << n;
            }
            catch (LimitReached const&)
            {
                return buffer.text + " ...";
            }
            return buffer.text;
        }

        /**
        \brief A System's structure as a JSON object with fields for its parts.

        Fields: `variable_groups` / `hom_variable_groups` (arrays of arrays of names,
        declaration order), `homogenizing_variables` (names; present in homogenized
        systems), `path_variable` (name, or null), `parameters` (`{name: [real, imaginary]}`,
        or `{name: null}` for a parameter that has no value), `named_subexpressions`
        (`{name: expression}`, discovered inside the function trees), `functions`
        (the functions as expression strings; only the polynomial blocks' when a slice has no
        value, since it has no linear forms to write), `blocks` (one
        `{"kind", "num_functions"}` per evaluation block, in order -- so randomized,
        sliced, and blended systems say so), and `is_patched` (with `num_patches`
        when patched).  An expression longer than kMaxRenderedExpression characters is cut
        off.  Exact block coefficients, and whole expressions, live in the canonical encoding,
        not here.

        \param sys The system to render.
        \return The parts as a boost::json object (presentation only, never identity).
        */
        inline boost::json::object SystemPartsJson(System const& sys)
        {
            namespace json = boost::json;
            json::object parts;

            auto groups_as_json = [](auto const& groups) {
                json::array out;
                for (auto const& grp : groups)
                {
                    json::array names;
                    for (auto const& v : grp)
                        names.push_back(json::value(v->name()));
                    out.push_back(names);
                }
                return out;
            };
            parts["variable_groups"] = groups_as_json(sys.VariableGroups());
            parts["hom_variable_groups"] = groups_as_json(sys.HomVariableGroups());

            {
                json::array homogenizers;
                for (auto const& v : sys.HomogenizingVariables())
                    homogenizers.push_back(json::value(v->name()));
                parts["homogenizing_variables"] = homogenizers;
            }

            if (sys.HavePathVariable())
                parts["path_variable"] = sys.GetPathVariable()->name();
            else
                parts["path_variable"] = nullptr;

            {
                // each parameter with its value as [real, imaginary] strings (an integer or a
                // rational as written, a multiprecision number in decimal at the digits it holds),
                // or null for one that has no value
                json::object parameters;
                for (auto const& p : sys.Parameters())
                {
                    if (sys.HasParameterValue(p))
                    {
                        auto const value = sys.ParameterValue(p).DisplayParts();
                        parameters[p->name()] = json::array{ json::value(value.first), json::value(value.second) };
                    }
                    else
                        parameters[p->name()] = nullptr;
                }
                parts["parameters"] = parameters;
            }

            // a slice that has no value yet has no linear forms to write: then the functions written
            // are the polynomial blocks', and the slice's summary in `blocks` says it has no value
            bool has_a_slice_with_no_value = false;
            for (auto const& b : sys.Blocks())
                if (auto const* linear = std::get_if<blocks::LinearFormsBlock>(&b))
                    has_a_slice_with_no_value = has_a_slice_with_no_value || !linear->HasCoefficients();
            std::vector<std::shared_ptr<node::Node>> functions;
            if (!has_a_slice_with_no_value)
                functions = sys.NaturalFunctionsAsNodes();
            else
                for (auto const& b : sys.Blocks())
                    if (auto const* polynomial = std::get_if<blocks::PolynomialBlock>(&b))
                        functions.insert(functions.end(), polynomial->Functions().begin(), polynomial->Functions().end());
            {
                // named subexpressions are discovered inside the trees (nested included)
                json::object named;
                std::vector<std::shared_ptr<const node::Node>> roots(functions.begin(),
                                                                     functions.end());
                for (auto const& ne : node::Find<node::NamedExpression>(roots))
                {
                    named[ne->name()] = BoundedExpressionText(*(ne->EntryNode()));
                }
                if (!named.empty())
                    parts["named_subexpressions"] = named;
            }
            {
                json::array function_texts;
                for (auto const& f : functions)
                {
                    function_texts.push_back(json::value(BoundedExpressionText(*f)));
                }
                parts["functions"] = function_texts;
            }

            {
                // one summary object per evaluation block, in evaluation order --
                // a randomized, sliced, or blended system says so here (the exact
                // coefficients live in the canonical encoding)
                struct BlockKindName
                {
                    std::string operator()(blocks::PolynomialBlock const&) const { return "polynomial"; }
                    std::string operator()(blocks::LinearFormsBlock const&) const { return "linear_forms"; }
                    std::string operator()(blocks::ProductsOfLinearsBlock const&) const { return "products_of_linears"; }
                    std::string operator()(blocks::BlendBlock<System> const&) const { return "blend"; }
                    std::string operator()(blocks::MovingLinearFormsBlock const&) const { return "moving_linear_forms"; }
                    std::string operator()(blocks::RandomizationBlock<System> const&) const { return "randomization"; }
                };
                json::array block_summaries;
                for (auto const& b : sys.Blocks())
                {
                    json::object summary;
                    summary["kind"] = std::visit(BlockKindName{}, b);
                    summary["num_functions"] = static_cast<std::int64_t>(
                        std::visit([](auto const& blk) { return blk.NumFunctions(); }, b));
                    // a block's name, when it was given one; whether linear forms are a slice of
                    // the system; and a slice that has no value yet says so
                    std::visit([&summary](auto const& blk) {
                        using B = std::decay_t<decltype(blk)>;
                        if constexpr (!std::is_same_v<B, blocks::PolynomialBlock>)
                            if (blk.HasName())
                                summary["name"] = blk.Name();
                        if constexpr (std::is_same_v<B, blocks::LinearFormsBlock>)
                        {
                            if (blk.IsParameter())
                                summary["is_slice"] = true;
                            if (!blk.HasCoefficients())
                                summary["has_value"] = false;
                        }
                    }, b);
                    block_summaries.push_back(summary);
                }
                parts["blocks"] = block_summaries;
            }

            parts["is_patched"] = sys.IsPatched();
            if (sys.IsPatched())
                parts["num_patches"] = static_cast<std::int64_t>(sys.NumPatches());

            return parts;
        }

    } // namespace io
} // namespace bertini
