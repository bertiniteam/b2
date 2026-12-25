//This file is part of Bertini 2.
//
//bertini2/io/parsers.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/io/parsing/function_rules.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/io/parsing/function_rules.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
 \file bertini2/io/parsing/function_rules.hpp

 \brief Provides the parsing rules for functions in bertini2.
 */

#pragma once




#include "bertini2/io/parsing/qi_files.hpp"

#include "bertini2/function_tree/node.hpp"
#include "bertini2/function_tree/roots/named_expression.hpp"

#include "bertini2/function_tree/operators/arithmetic.hpp"
#include "bertini2/function_tree/operators/trig.hpp"

#include "bertini2/function_tree/symbols/number.hpp"
#include "bertini2/function_tree/symbols/variable.hpp"

#include "bertini2/io/parsing/number_rules.hpp"



// see the following link for reading from arbitrary streams without putting the content into a std::string first
//http://boost-spirit.com/home/articles/qi-example/tracking-the-input-position-while-parsing/



// Named, not anonymous: the grammars below use these in their semantic actions, and a grammar is
// instantiated in more than one file (the library's src/io/parsing/system_parsers.cpp, and any file
// that uses a parser itself).  In an anonymous namespace each file had its own copy of these types,
// so the grammar's functions differed from file to file under one name, and which file's the linker
// kept decided how a parse failed: on macOS CI a parse error stopped being reported as one (#635).
/// \cond INTERNAL
namespace bertini { namespace parsing { namespace classic { namespace function_rules_detail {
    // this solution for *lazy* make shared comes from the SO forum, asked by polytheme, answered by user sehe.
    // https://stackoverflow.com/questions/21516201/how-to-create-boost-phoenix-make-shared
    //    post found using google search terms `phoenix construct shared_ptr`
    // the code has been adapted slightly to fit the naming conventions of this project.
    template <typename T>
    struct MakeSharedFunctor
    {
        template <typename... A>
        struct result
        {
            typedef std::shared_ptr<T> type;
        };

        template <typename... A>
        typename result<A...>::type operator()(A&&... a) const
        {
            return T::Make(std::forward<A>(a)...);
        }
    };

    template <typename T>
    using make_shared_ = boost::phoenix::function<MakeSharedFunctor<T> >;

    // A numeral in an input is the number it says (#490): an integer is an Integer, and anything
    // with a point or an exponent is the exact Rational it names ("0.37" is 37/100, "2e-3" is
    // 1/500), as Bertini 1 reads it.  Never a binary float rounded at the precision of the moment.
    struct ExactNumeralFunctor
    {
        template <typename... A>
        struct result
        {
            typedef std::shared_ptr<bertini::node::Node> type;
        };

        std::shared_ptr<bertini::node::Node> operator()(std::string const& numeral) const
        {
            // Read as a decimal either way, so a leading zero is not GMP's octal ("08" is eight).
            auto const value = bertini::node::Rational::ExactDecimal(numeral);
            if (numeral.find_first_of(".eE") == std::string::npos)
                return bertini::node::Integer::Make(bertini::mpz_int(boost::multiprecision::numerator(value)));
            return bertini::node::Rational::Make(value, bertini::mpq_rational(0));
        }
    };

    using exact_numeral_ = boost::phoenix::function<ExactNumeralFunctor>;
}}}} // namespace bertini::parsing::classic::function_rules_detail
/// \endcond







//////
//
//  the following code adapts the trig functions and other special functions to be phoenix-callable.
//
/////////

// http://www.boost.org/doc/libs/1_58_0/libs/phoenix/doc/html/phoenix/modules/function/adapting_functions.html

//
// form is as follows:
//
//BOOST_PHOENIX_ADAPT_FUNCTION(
//                           RETURN_TYPE
//                           , LAZY_FUNCTION
//                           , FUNCTION
//                           , FUNCTION_ARITY
//                           )



/// \cond FUNCTION_RULES_PHOENIX
BOOST_PHOENIX_ADAPT_FUNCTION(std::shared_ptr<bertini::node::Node>, cos_lazy, cos, 1);
BOOST_PHOENIX_ADAPT_FUNCTION(std::shared_ptr<bertini::node::Node>, sin_lazy, sin, 1);
BOOST_PHOENIX_ADAPT_FUNCTION(std::shared_ptr<bertini::node::Node>, tan_lazy, tan, 1);

BOOST_PHOENIX_ADAPT_FUNCTION(std::shared_ptr<bertini::node::Node>, log_lazy, log, 1);
BOOST_PHOENIX_ADAPT_FUNCTION(std::shared_ptr<bertini::node::Node>, exp_lazy, exp, 1);
BOOST_PHOENIX_ADAPT_FUNCTION(std::shared_ptr<bertini::node::Node>, sqrt_lazy, sqrt, 1);
/// \endcond







namespace bertini {
    namespace parsing {
        namespace classic {



            namespace qi = ::boost::spirit::qi;
            namespace ascii = ::boost::spirit::ascii;





            /**
             A Qi grammar parser for parsing text into function trees.  Currently called from the SystemParser.

             \todo Improve error detection and reporting for the FunctionParser.

             \brief A Qi grammar parser for parsing text into function trees.

             This parser could not have been written without the generous help of SO user sehe.
             */
            template<typename Iterator>
            struct FunctionParser : qi::grammar<Iterator, std::shared_ptr<node::Node>(), boost::spirit::ascii::space_type>
            {
                using Node = node::Node;  ///< The generic expression-tree node type.
                using Complex = node::Complex;  ///< The complex-number node type.
                using Integer = node::Integer;  ///< The integer node type.
                using Rational = node::Rational;  ///< The rational-number node type.

                /// \brief Construct the function parser, given the table of already-encountered symbols.
                FunctionParser(qi::symbols<char,std::shared_ptr<Node> > * encountered_symbols) : FunctionParser::base_type(root_rule_,"FunctionParser")
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;

                    using std::pow;
                    using ::pow;

                    root_rule_.name("function_");
                    // Return the bare parsed expression (no Function wrapper): the System parser names
                    // it (a NamedExpression for subfunctions) or stores it directly (top-level functions).
                    root_rule_ = expression_ [ _val = _1];


                    ///////////////////
                    expression_.name("expression_");
                    expression_ =
                    term_ [_val = _1]
                    >> *(   (lit('+') > term_ [_val += _1])
                         |  (lit('-') > term_ [_val -= _1])
                         )
                    ;

                    term_.name("term_");
                    term_ =
                    factor_ [_val = _1]
                    >> *(   (lit('*') > factor_ [_val *= _1])
                         |  (lit('/') > factor_ [_val /= _1])
                         )
                    ;

                    factor_.name("factor_");
                    factor_ =
                    exp_elem_ [_val = _1]
                    >> *(lit('^') // any number of ^somethings
                         > exp_elem_ [ phx::bind( []
                                                 (std::shared_ptr<Node> & B, std::shared_ptr<Node> P)
                                                 {
                                                     B = pow(B,P);
                                                 },
                                                 _val,_1)] )
                    ;

                    exp_elem_.name("exp_elem_");
                    exp_elem_ =
                    // The negative lookahead keeps a known symbol from matching a
                    // prefix of a longer identifier (e.g. `e` inside `exp`, or `x`
                    // inside `xy`).  It must use the UTF-8 continuation predicate so
                    // a following Unicode letter (e.g. `α` after a known `Ω`) also
                    // blocks the match -- a bare ASCII !qi::alnum would not.
                    (symbol_  >> utf8_ident_boundary_parser()) [_val = _1]
                    |   ( '(' > expression_  [_val = _1] > ')'  ) // using the > expectation here.
                    // unary +/- bind a single factor_, NOT the whole expression_: "-y+x" is
                    // (-y)+x, and "-x^2" is -(x^2).  (Binding expression_ here made a leading
                    // minus greedily negate everything after it.)
                    |   (lit('-') > factor_  [_val = -_1])
                    |   (lit('+') > factor_  [_val = _1])
                    |   (lit("sin") > '(' > expression_ [_val = sin_lazy(_1)] > ')' )
                    |   (lit("cos") > '(' > expression_ [_val = cos_lazy(_1)] > ')' )
                    |   (lit("tan") > '(' > expression_ [_val = tan_lazy(_1)] > ')' )
                    |   (lit("exp") > '(' > expression_ [_val = exp_lazy(_1)] > ')' )
                    |   (lit("log") > '(' > expression_ [_val = log_lazy(_1)] > ')' )
                    |   (lit("sqrt") > '(' > expression_ [_val = sqrt_lazy(_1)] > ')' )
                    ;








                    symbol_.name("symbol_");
                    symbol_ %=
                    (*encountered_symbols) // the star here is the dereferencing of the encountered_symbols parameter to the constructor.
                    |
                    number_
                    ;











                    number_.name("number_");
                    number_ =
                    mpfr_rules_.long_number_string_ [ _val = function_rules_detail::exact_numeral_()(_1) ]
                    |
                    mpfr_rules_.integer_string_ [ _val = function_rules_detail::exact_numeral_()(_1) ];








                                        qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("FunctionParser"))
                    );





                    //      debug(root_rule_);
                    //      debug(expression_);
                    //      debug(term_);
                    //      debug(factor_);
                    //      debug(exp_elem_);
                    //      debug(number_);
                    //      debug(number_with_no_point_);
                    //      debug(number_with_digits_after_point_);
                    //      debug(number_with_digits_before_point_);
                    //      debug(exponent_notation_);
                }






                /// \cond FUNCTION_RULES_GRAMMAR
                qi::rule<Iterator, std::shared_ptr<Node>(), ascii::space_type > root_rule_;
                // the rule for kicking the entire thing off

                qi::rule<Iterator, std::shared_ptr<Node>(), ascii::space_type> expression_, term_, factor_, exp_elem_;
                // rules for how to turn +-*/^ into operator nodes.



                qi::rule<Iterator, std::shared_ptr<Node>(),  ascii::space_type > symbol_;
                // any of the variables and numbers will be symbols.

                qi::rule<Iterator, std::shared_ptr<Node>(),  ascii::space_type > variable_;  // finds a previously encountered number, and associates the correct variable node with it.

                // the number_ rule wants to find strings from the various other number_ rules, and produces a Number node
                qi::rule<Iterator, std::shared_ptr<Node>(),  ascii::space_type > number_;

                parsing::rules::LongNum<Iterator> mpfr_rules_;
                /// \endcond
            };

        } // re: namespace classic

    } // re: namespace parsing

} // re: namespace bertini
