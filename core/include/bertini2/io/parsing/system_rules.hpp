//This file is part of Bertini 2.
//
//bertini2/io/parsers.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/io/parsing/system_rules.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/io/parsing/system_rules.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
 \file bertini2/io/parsing/system_rules.hpp

 \brief Provides the parsing rules for systems in bertini2.
 */

#pragma once




#include <map>

#include "bertini2/io/parsing/qi_files.hpp"
#include "bertini2/common/error.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/io/parsing/function_rules.hpp"



namespace bertini {
    namespace parsing {
        namespace classic {
            // a few local using statements to reduce typing etc.
            using Variable = node::Variable;  ///< The variable node type.
            using Node = node::Node;  ///< The generic expression-tree node type.


            using Var = std::shared_ptr<Variable>;  ///< Shorthand for a shared pointer to a variable node.
            using Nd = std::shared_ptr<Node>;  ///< Shorthand for a shared pointer to a generic node.

            /**
             Qi Parser object for parsing text into the System class.  This ensures we can provide backwards compatibility with Bertini Classic input files.

             To use this parser, construct an object of its type, then use it to parse.

             \code
             System sys;
             std::string str = "variable_group x, y, z; \nfunction f1, f2;\n  f1 = x*y*z;\n f2 = x+y+z;\n";

             std::string::const_iterator iter = str.begin();
             std::string::const_iterator end = str.end();


             bertini::SystemParser<std::string::const_iterator> S;


             bool s = phrase_parse(iter, end, S,boost::spirit::ascii::space, sys);

             \endcode

             \brief Qi Parser object for parsing text into the System class.

             This parser could not have been written without the help of SO user sehe.
             */
            template<typename Iterator, typename Skipper = ascii::space_type>
            struct SystemParser : qi::grammar<Iterator, System(), Skipper>
            {


                SystemParser() :    SystemParser::base_type(root_rule_),
                /*initialize function_parser_ here with address of encountered_symbols*/
                function_parser_(&encountered_symbols_)
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using boost::spirit::lexeme;


                    declarative_symbols_.add("variable_group",0);
                    declarative_symbols_.add("hom_variable_group",1);
                    declarative_symbols_.add("variable",2);
                    declarative_symbols_.add("function",3);
                    declarative_symbols_.add("constant",4);
                    declarative_symbols_.add("parameter",5);
                    declarative_symbols_.add("pathvariable",7);
                    declarative_symbols_.add("random",8);
                    declarative_symbols_.add("random_real",9);






                    special_numbers_.add("pi", node::Pi());
                    special_numbers_.add("Pi", special_numbers_.at("pi"));

                    special_numbers_.add("e", node::E());
                    special_numbers_.add("E", special_numbers_.at("e"));


                    special_numbers_.add("i", node::I());
                    special_numbers_.add("I", special_numbers_.at("i"));



                    encountered_symbols_.add("pi", special_numbers_.at("pi"));
                    encountered_symbols_.add("Pi", special_numbers_.at("pi"));

                    encountered_symbols_.add("e", special_numbers_.at("e"));
                    encountered_symbols_.add("E", special_numbers_.at("e"));


                    encountered_symbols_.add("i", special_numbers_.at("i"));
                    encountered_symbols_.add("I", special_numbers_.at("i"));





                    // Declaration blocks may appear in any number and any order, which is what
                    // Bertini 1 input looks like.  What IS enforced: a second `pathvariable` is
                    // refused here, and a name declared but never defined is reported by name from
                    // EmitDeclaredFunctions once the whole input has been read (it cannot be caught
                    // earlier, since the defining line may come anywhere after the declaration).
                    // Deliberately not enforced: a definition for a name that was never declared is
                    // absorbed as a subfunction, which is what Bertini 1 does.
                    root_rule_.name("system_parsing");
                    root_rule_ =
                    *(
                      variable_group_ [phx::bind(&System::AddVariableGroup, _val, _1)]
                      |
                      hom_variable_group_ [phx::bind(&System::AddHomVariableGroup, _val, _1)]
                      |
                      variables_ [phx::bind(&System::AddUngroupedVariables, _val, _1)]
                      |
                      functions_ [phx::bind([this](std::vector<std::string> const& names){ this->CollectFunctionNames(names); }, _1)]
                      |
                      constants_ [phx::bind([this](std::vector<std::string> const& names){ this->CollectConstantNames(names); }, _1)]
                      |
                      parameters_ [phx::bind([this](std::vector<std::string> const& names){ this->CollectParameterNames(names); }, _1)]
                      |
                      path_variable_ [phx::bind([this](System& s, Var const& v){ this->AddPathVariableChecked(s, v); }, _val, _1)]
                      |
                      // definition_ before subfunction_: a declared name (function/constant/
                      // parameter) lives only in encountered_functions_, not encountered_symbols_,
                      // so its definition line would otherwise be misread as a fresh subfunction.
                      // definition_ matches declared LHS names; subfunction_ catches the rest.
                      definition_
                      |
                      qi::omit[subfunction_]
                      )
                    ;





                    variables_.name("variables_"); hom_variable_group_.name("hom_variable_group_"); variable_group_.name("variable_group_");


                    // A keyword is a whole word: `constantly = x;` defines a subfunction, and is not
                    // the keyword `constant` followed by a declaration of `ly` (b2#495).
                    auto keyword = [](char const* word)
                    {
                        return qi::copy(lexeme[ lit(word) >> utf8_ident_boundary_parser() ]);
                    };

                    variables_          = keyword("variable") > genericvargp_ > ';';
                    hom_variable_group_ = keyword("hom_variable_group") > genericvargp_ > ';';
                    variable_group_     = keyword("variable_group") > genericvargp_ > ';';



                    path_variable_.name("path_variable_");
                    path_variable_ = keyword("pathvariable") > new_variable_ > ';';



                    genericvargp_.name("genericvargp_");
                    genericvargp_ = new_variable_ % ',';

                    new_variable_.name("new_variable_");
                    new_variable_ = unencountered_symbol_ [boost::phoenix::bind( [this](Var & V, std::string str)
                                                                                {
                                                                                    MakeAndAddVariable(V,str);
                                                                                }, _val, _1 )];



                    functions_.name("functions_"); constants_.name("constants_"); parameters_.name("parameters_");

                    functions_ = keyword("function") > genericfuncgp_ > ';';
                    constants_ = keyword("constant") > genericfuncgp_ > ';';
                    parameters_ = keyword("parameter") > genericfuncgp_ > ';';


                    genericfuncgp_.name("genericfuncgp_");
                    genericfuncgp_ = new_function_ % ',';


                    new_function_.name("new_function_");
                    new_function_ = unencountered_symbol_ [boost::phoenix::bind( [this](std::string & name, std::string str)
                                                                                {
                                                                                    MakeAndDeclareName(name,str);
                                                                                }, _val, _1 )];




                    // A name that is not a keyword, a constant, or a name already declared.  A symbol
                    // table matches a prefix, so each table is followed by the identifier boundary:
                    // `e` blocks the name `e`, not `ex` (b2#495).  The guard goes on each table, not
                    // on their alternative: once the keyword table has matched `random` inside
                    // `random_y`, Spirit does not try the declared names, and a second `random_y`
                    // would be accepted.
                    unencountered_symbol_.name("unencountered_symbol_");
                    unencountered_symbol_ = valid_variable_name_
                                            - lexeme[ (declarative_symbols_ >> utf8_ident_boundary_parser())
                                                    | (encountered_symbols_ >> utf8_ident_boundary_parser()) ];




                    // get a string which fits the naming rules.  Identifiers are
                    // UTF-8: they start with a Unicode letter and continue with
                    // Unicode alphanumerics or [ ] _ .  The matched raw bytes are
                    // the stored name (already UTF-8).  See io/parsing/unicode_ident.hpp.
                    valid_variable_name_.name("valid_variable_name_");
                    valid_variable_name_ = utf8_identifier_parser();




                    definition_.name("definition_");
                    // The declared name is matched whole, so that with `f` declared the line
                    // `fx = ...;` falls through to subfunction_ rather than failing after `f` (b2#495).
                    definition_ = (lexeme[encountered_functions_ >> utf8_ident_boundary_parser()] > '=' > function_parser_ > ';') [phx::bind( [this](std::string const& name, const Nd & expr)
                                                                                                     {
                                                                                                         this->DefineNamed(name, expr);
                                                                                                     },_1, _2)] ;


                    using qi::_a;
                    using qi::omit;
                    subfunction_.name("subfunction");
                    subfunction_ = unencountered_symbol_ [_a = _1]  > '=' >
                    function_parser_ [phx::bind( [this](Nd & result, std::string const& name, const Nd & expr)
                                           {
                                               auto ne = node::NamedExpression::Make(expr, name);
                                               encountered_symbols_.add(name, ne);
                                               result = ne;
                                           }, _val, _a, _1)]
                    > ';';


                    //          debug(root_rule_);
                    //
                    //
                    //
                    //          debug(functions_);
                    //          debug(constants_);
                    //          debug(parameters_);
                    //
                    //          debug(genericfuncgp_);
                    //          debug(new_function_);
                    //
                    //
                    //
                    //          debug(definition_);
                    //
                    //          debug(subfunction_);
                    //
                    //
                    //
                    //
                    //          debug(variables_);
                    //          debug(hom_variable_group_);
                    //          debug(variable_group_);
                    //          debug(path_variable_);
                    //
                    //          debug(new_variable_);
                    //          debug(genericvargp_); debug(variable_group_);
                    //
                    //          debug(unencountered_symbol_);
                    //
                    //          debug(valid_variable_name_);




                    //          BOOST_SPIRIT_DEBUG_NODES( (unencountered_symbol_) (new_variable_) (genericvargp_))

                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("SystemParser"))
                    );


                }




            private:

                // rule declarations.  these are member variables for the parser.
                qi::rule<Iterator, System(), Skipper > root_rule_;


                qi::rule<Iterator, VariableGroup(), Skipper > variable_group_, hom_variable_group_, variables_;
                qi::rule<Iterator, VariableGroup(), Skipper > genericvargp_;

                qi::rule<Iterator, Var(), Skipper> path_variable_;
                qi::rule<Iterator, Var()> new_variable_;




                qi::rule<Iterator, std::vector<std::string>(), Skipper > functions_, constants_, parameters_;
                qi::rule<Iterator, std::vector<std::string>(), Skipper > genericfuncgp_;
                qi::rule<Iterator, Nd(), Skipper, qi::locals<std::string> >  subfunction_;

                qi::rule<Iterator, std::string()>  new_function_;


                qi::rule<Iterator, std::string()> unencountered_symbol_;


                // the rule which determines valid variable names
                qi::rule<Iterator, std::string()> valid_variable_name_;

                qi::rule<Iterator, Skipper, qi::unused_type> definition_;

                // symbol declarations
                qi::symbols<char,Nd> encountered_symbols_;
                qi::symbols<char,int> declarative_symbols_;
                qi::symbols<char,std::string>  encountered_functions_;
                qi::symbols<char,Nd> special_numbers_;

                FunctionParser<Iterator> function_parser_;

                /**
                 To accompany the rule for making new functions when you encounter a new symbol.
                 Simultaneously makes a new function, and adds it to the set of symbols.
                 */
                void MakeAndDeclareName(std::string & name, std::string str)
                {
                    // A declare-then-define name (function / constant / parameter) is just a
                    // marker until its definition is parsed: record the name in
                    // encountered_functions_ so the definition_ rule can match its LHS.  We do
                    // NOT add it to encountered_symbols_ yet -- the name binds to its
                    // NamedExpression only once defined (DefineNamed), at which point references
                    // to it resolve.  (Define-before-use is assumed.)
                    name = str;
                    encountered_functions_.add(str, str);
                }

                /**
                 To accompany the rule for making new variables when you encounter a new symbol.
                 Simultaneously makes a new variable, and adds it to the set of symbols.
                 */
                void MakeAndAddVariable(Var & V, std::string str)
                {
                    V = Variable::Make(str);
                    encountered_symbols_.add(str, V);
                }

                // Bertini-1 input declares the declare-then-define kinds first ("function f, g;",
                // "constant c;", "parameter p;"), then defines them (and any inline subfunctions)
                // later.  We record the declared names per kind, and bind each name to an immutable
                // NamedExpression when its definition is parsed (DefineNamed).  After the whole input
                // is parsed we emit them to the System (EmitDeclaredFunctions): the System receives
                // bare, fully-built expressions -- no Function declaration box is ever created.
            public:
                /// \brief Record the declared function names (in declaration order).
                void CollectFunctionNames(std::vector<std::string> const& names)
                { for (auto const& n : names) declared_function_names_.push_back(n); }
                /// \brief Record the declared constant names.
                void CollectConstantNames(std::vector<std::string> const& names)
                { for (auto const& n : names) declared_constant_names_.push_back(n); }
                /// \brief Record the declared parameter names, and let the lines after the
                /// declaration mention them.
                ///
                /// Bertini 1 uses `parameter p;` in two ways.  With a defining line `p = ...;` (a
                /// user-defined homotopy) p is a named expression, usually of the path variable.
                /// With no defining line (its parameter homotopy mode) p is a parameter of the
                /// system, whose value comes from outside the input.  Which one this is cannot be
                /// known at the declaration, so the name is bound to a variable at once, and a
                /// defining line, if one comes, binds it to the named expression in its place.
                void CollectParameterNames(std::vector<std::string> const& names)
                {
                    for (auto const& n : names)
                    {
                        declared_parameter_names_.push_back(n);
                        auto const variable = Variable::Make(n);
                        parameter_variables_[n] = variable;
                        encountered_symbols_.add(n, variable);
                    }
                }

                // Bind a declared name to its (immutable) NamedExpression: makes references to the
                // name resolve, and records the definition for emission to the System.
                /// \brief Bind a declared name to its (immutable) NamedExpression definition.
                void DefineNamed(std::string const& name, Nd const& expr)
                {
                    auto ne = node::NamedExpression::Make(expr, name);
                    // a declared parameter was bound to a variable until this line defined it
                    if (parameter_variables_.count(name))
                        encountered_symbols_.remove(name);
                    encountered_symbols_.add(name, ne);
                    definitions_[name] = ne;
                }

                /// \brief Add the path variable, refusing a second declaration.
                ///
                /// A system has exactly one path variable, so a second `pathvariable` line is a
                /// mistake in the input rather than a re-assignment.  Enforced here, at the
                /// declaration, rather than in System::AddPathVariable, which stays permissive so
                /// that a caller building a system programmatically may still change its mind.
                /// \param s The system being built.
                /// \param v The declared path variable.
                void AddPathVariableChecked(System& s, Var const& v)
                {
                    if (have_path_variable_declaration_)
                        throw ParseError(
                            "[SystemParser] more than one `pathvariable` declared: a system has "
                            "exactly one path variable.  Declare only the one you mean.");
                    have_path_variable_declaration_ = true;
                    s.AddPathVariable(v);
                }

                /// \brief Emit the collected declared functions/constants/parameters to the System.
                ///
                /// Every declared function and constant must have been defined.  One that was
                /// declared and never defined is reported here, by name and kind: before this the
                /// missing definition reached `std::map::at` and surfaced as the meaningless
                /// `map::at`, which told the user nothing about which name they had forgotten
                /// (b2#441).  A declared parameter that was never defined is a parameter of the
                /// system; one that was defined is a named expression, which the functions that
                /// mention it already hold, so there is nothing to emit for it.
                /// \param s The system to emit into.
                void EmitDeclaredFunctions(System& s) const
                {
                    for (auto const& n : declared_function_names_)
                        s.AddFunction(DefinitionOf(n, "function")->EntryNode());
                    for (auto const& n : declared_constant_names_)
                        s.AddConstant(DefinitionOf(n, "constant"));
                    for (auto const& n : declared_parameter_names_)
                        if (!definitions_.count(n))
                            s.AddParameter(parameter_variables_.at(n));
                }

            private:
                /// \brief Look up a declared name's definition, or say which declaration was left undefined.
                /// \param name The declared name.
                /// \param kind What it was declared as, for the message ("function", "constant", "parameter").
                /// \return The name's definition.
                std::shared_ptr<node::NamedExpression> const& DefinitionOf(std::string const& name,
                                                                           std::string const& kind) const
                {
                    auto const found = definitions_.find(name);
                    if (found == definitions_.end())
                        throw ParseError(
                            "[SystemParser] " + kind + " `" + name + "` was declared but never defined.  "
                            "Every declared name needs a defining line, as in `" + name + " = ...;`.");
                    return found->second;
                }

                bool have_path_variable_declaration_ = false;
                std::vector<std::string> declared_function_names_, declared_constant_names_, declared_parameter_names_;
                std::map<std::string, std::shared_ptr<node::NamedExpression>> definitions_;
                std::map<std::string, Var> parameter_variables_;  ///< the variable each declared parameter's name was bound to at its declaration
            };

        } // re: namespace classic

    } //re: namespace parsing




} // re: namespace bertini
