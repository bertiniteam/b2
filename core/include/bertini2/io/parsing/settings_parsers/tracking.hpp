//This file is part of Bertini 2.
//
//bertini2/io/parsing/settings_parsers/tracking.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/io/parsing/settings_parsers/tracking.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/io/parsing/settings_parsers/tracking.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
 \file bertini2/io/parsing/settings_parsers/tracking.hpp

 \brief Provides the parsing rules for tracking-related settings in bertini2.
 */

#pragma once


#include "bertini2/io/parsing/settings_parsers/base.hpp"
#include "bertini2/io/classic_settings.hpp"
#include "bertini2/trackers/config.hpp"


namespace bertini {
    namespace parsing {
        namespace classic {


            namespace {
                using namespace bertini::tracking;
            }
            /**
             Qi Parser object for parsing config settings  This ensures we can provide backwards compatibility with Bertini Classic input files.

             To use this parser, construct an object of its type, then use it to parse.

             \code
             ConfigT conf
             std::string str = "tracktype: 1; tracktolbeforeeg: 1e-8; \n";

             std::string::const_iterator iter = str.begin();
             std::string::const_iterator end = str.end();


             bertini::ConfigSettingParser<std::string::const_iterator, ConfigT> S;


             bool s = phrase_parse(iter, end, S,boost::spirit::ascii::space, conf);

             \endcode

             \brief Qi Parser object for parsing config file to determine settings.

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the PrecisionType settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, PrecisionType, Skipper> : qi::grammar<Iterator, PrecisionType(), Skipper>
            {

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "PrecisionType")
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;

                    precisiontype_.add("0", PrecisionType::Fixed);
                    precisiontype_.add("1", PrecisionType::FixedMultiple);
                    precisiontype_.add("2", PrecisionType::Adaptive);




                    root_rule_.name("config::PrecisionType");

                    root_rule_ = (config_name_[_val = _1] >> -no_setting_) | no_setting_[_val = PrecisionType::Adaptive];

                    config_name_.name("precisiontype_");
                    std::string const setting_name = ::bertini::classic::ClassicNames<PrecisionType>::precision_type;
                    config_name_ = *(char_ - (no_case[setting_name]>>':')) >> (no_case[setting_name] >> ':') >> precisiontype_[_val = _1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - (no_case[setting_name] >> ':'));

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);




                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::PrecisionType"))
                    );



                }


            private:
                qi::rule<Iterator, PrecisionType(), ascii::space_type > root_rule_, config_name_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_;

                qi::symbols<char,PrecisionType> precisiontype_;


            }; //re: PrecisionTypeParser








            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the Predictor settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, Predictor, Skipper> : qi::grammar<Iterator, Predictor(), Skipper>
            {

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "config::PredictorType")
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;

                    predictor_.add("-1", Predictor::Constant);
                    predictor_.add("0", Predictor::Euler);
                    predictor_.add("1", Predictor::Heun);
                    predictor_.add("2", Predictor::RK4);
                    predictor_.add("3", Predictor::HeunEuler);
                    predictor_.add("4", Predictor::RKNorsett34);
                    predictor_.add("5", Predictor::RKF45);
                    predictor_.add("6", Predictor::RKCashKarp45);
                    predictor_.add("7", Predictor::RKDormandPrince56);
                    predictor_.add("8", Predictor::RKVerner67);


                    std::string setting_name = ::bertini::classic::ClassicNames<tracking::Predictor>::predictor;


                    root_rule_.name("Predictor");

                    root_rule_ = (config_name_[_val = _1] >> -no_setting_) | no_setting_[_val = Predictor::RKF45];

                    config_name_.name("predictor_");
                    config_name_ = *(char_ - (no_case[setting_name] >> ':')) >> (no_case[setting_name] >> ':') >> predictor_[_val = _1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - no_case[setting_name]);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);




                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("Predictor"))
                    );



                }


            private:
                qi::rule<Iterator, Predictor(), ascii::space_type > root_rule_, config_name_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_;

                qi::symbols<char,Predictor> predictor_;


            }; //re: PredictorTypeParser


            /**
            \brief The tracker's own settings, from a classic input file.

            `odepredictor` and `pathtruncationthreshold`.  They are one config because they are one
            thing a tracker is configured by; before, the predictor arrived as a bare enum and the
            threshold came from the solver's tolerances (b2#457).
            */
            template<typename Iterator, typename Skipper>
            struct ConfigSettingParser<Iterator, TrackerConfig, Skipper> : qi::grammar<Iterator, TrackerConfig(), Skipper>
            {
                using T = NumErrorT;  ///< The numeric type the thresholds are read at.

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "config::Tracker")
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;

                    predictor_.add("-1", Predictor::Constant);
                    predictor_.add("0", Predictor::Euler);
                    predictor_.add("1", Predictor::Heun);
                    predictor_.add("2", Predictor::RK4);
                    predictor_.add("3", Predictor::HeunEuler);
                    predictor_.add("4", Predictor::RKNorsett34);
                    predictor_.add("5", Predictor::RKF45);
                    predictor_.add("6", Predictor::RKCashKarp45);
                    predictor_.add("7", Predictor::RKDormandPrince56);
                    predictor_.add("8", Predictor::RKVerner67);

                    std::string predictor_name = ::bertini::classic::ClassicNames<tracking::Predictor>::predictor;
                    std::string path_trunc_name = ::bertini::classic::ClassicNames<tracking::TrackerConfig>::path_truncation_threshold;

                    root_rule_.name("config::Tracker");

                    root_rule_ = ((predictor_choice_[phx::bind( [](TrackerConfig & S, Predictor p)
                                                               {
                                                                   S.predictor = p;
                                                               }, _val, _1 )]
                                   ^ path_trunc_threshold_[phx::bind( [](TrackerConfig & S, T num)
                                                                     {
                                                                         S.path_truncation_threshold = num;
                                                                     }, _val, _1 )])

                                  >> -no_setting_)
                    | no_setting_;

                    all_names_ = (no_case[predictor_name] >> ':') | (no_case[path_trunc_name] >> ':');

                    predictor_choice_.name("predictor_choice_");
                    predictor_choice_ = *(char_ - all_names_) >> (no_case[predictor_name] >> ':')
                    >> predictor_[_val = _1] >> ';';

                    path_trunc_threshold_.name("path_trunc_threshold_");
                    path_trunc_threshold_ = *(char_ - all_names_) >> (no_case[path_trunc_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( [](T & num, std::string str)
                                                           {
                                                               num = bertini::NumTraits<T>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);

                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::Tracker"))
                    );
                }

            private:
                qi::rule<Iterator, TrackerConfig(), ascii::space_type > root_rule_;
                qi::rule<Iterator, Predictor(), ascii::space_type > predictor_choice_;
                qi::rule<Iterator, T(), ascii::space_type > path_trunc_threshold_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
                rules::LongNum<Iterator> mpfr_rules;

                qi::symbols<char,Predictor> predictor_;

            }; //re: TrackerConfig parser


















            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the SteppingConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, SteppingConfig, Skipper> : qi::grammar<Iterator, SteppingConfig(), Skipper>
            {

            private:
                    using T = mpq_rational; // exact rational: no MPFR precision state to go stale
                    using R = mpq_rational;  ///< The real type used by this parser.

            public:

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "config::SteppingType")
                {

                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;



                    std::string maxstep_name = ::bertini::classic::ClassicNames<tracking::SteppingConfig>::max_step_size;
                    std::string stepsuccess_name = ::bertini::classic::ClassicNames<tracking::SteppingConfig>::step_size_success_factor;
                    std::string stepfail_name = ::bertini::classic::ClassicNames<tracking::SteppingConfig>::step_size_fail_factor;
                    std::string stepsincrease_name = ::bertini::classic::ClassicNames<tracking::SteppingConfig>::steps_for_increase;
                    std::string maxnumsteps_name = ::bertini::classic::ClassicNames<tracking::SteppingConfig>::max_num_steps;


                    root_rule_.name("SteppingConfig");

                    root_rule_ = ((max_step_size_[phx::bind( [](SteppingConfig & S, T num)
                                                            {
                                                                S.max_step_size = num;
                                                            }, _val, _1 )]
                                   ^ stepsize_success_[phx::bind( [](SteppingConfig & S, R num)
                                                                 {
                                                                     S.step_size_success_factor = num;
                                                                 }, _val, _1 )]
                                   ^ stepsize_fail_[phx::bind( [](SteppingConfig & S, R num)
                                                              {
                                                                  S.step_size_fail_factor = num;
                                                              }, _val, _1 )]
                                   ^ steps_increase_[phx::bind( [](SteppingConfig & S, unsigned num)
                                                                     {
                                                                         S.consecutive_successful_steps_before_stepsize_increase = num;
                                                                     }, _val, _1 )]
                                   ^ max_num_steps_[phx::bind( [](SteppingConfig & S, unsigned num)
                                                                    {
                                                                        S.max_num_steps = num;
                                                                    }, _val, _1 )])

                                  >> -no_setting_)
                    | no_setting_;


                    all_names_ = (no_case[maxstep_name] >> ':') | (no_case[stepsuccess_name] >> ':')|
                    (no_case[stepfail_name] >> ':')| (no_case[stepsincrease_name] >> ':') | (no_case[maxnumsteps_name] >> ':');

                    max_step_size_.name("max_step_size_");
                    max_step_size_ = *(char_ - all_names_) >> (no_case[maxstep_name] >> ':')
                    >> mpfr_rules.rational[phx::bind( [](T & num, std::string const& str)
                                                           {
                                                               num = bertini::NumTraits<R>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    stepsize_success_.name("stepsize_success_");
                    stepsize_success_ = *(char_ - all_names_) >> (no_case[stepsuccess_name] >> ':')
                    >> mpfr_rules.rational[phx::bind( [](R & num, std::string const& str)
                                                           {
                                                               num = bertini::NumTraits<R>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    stepsize_fail_.name("stepsize_fail_");
                    stepsize_fail_ = *(char_ - all_names_) >> (no_case[stepfail_name] >> ':')
                    >> mpfr_rules.rational[phx::bind( [](R & num, std::string const& str)
                                                           {
                                                               num = bertini::NumTraits<R>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    steps_increase_.name("steps_increase_");
                    steps_increase_ = *(char_ - all_names_) >> (no_case[stepsincrease_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    max_num_steps_.name("max_num_steps_");
                    max_num_steps_ = *(char_ - all_names_) >> (no_case[maxnumsteps_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);





                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("SteppingConfig"))
                    );



                }


            private:
                qi::rule<Iterator, SteppingConfig(), ascii::space_type > root_rule_;
                qi::rule<Iterator, T(), ascii::space_type > max_step_size_;
                qi::rule<Iterator, R(), ascii::space_type > stepsize_success_, stepsize_fail_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > steps_increase_, max_num_steps_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
                rules::LongNum<Iterator> mpfr_rules;



            }; //re: SteppingParser





            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the NewtonConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, NewtonConfig, Skipper> : qi::grammar<Iterator, NewtonConfig(), Skipper>
            {

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "config::NewtonType")
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;



                    std::string maxits_name = ::bertini::classic::ClassicNames<tracking::NewtonConfig>::max_num_newton_iterations;


                    root_rule_.name("NewtonConfig");

                    root_rule_ = (max_its_[phx::bind( [](NewtonConfig & S, unsigned num)
                                                     {
                                                         S.max_num_newton_iterations = num;
                                                     }, _val, _1 )]

                                  >> -no_setting_)
                    | no_setting_;



                    all_names_ = eps >> (no_case[maxits_name] >> ':');

                    max_its_.name("max_its_");
                    max_its_ = *(char_ - no_case[maxits_name]) >> (no_case[maxits_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);





                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("NewtonConfig"))
                    );



                }


            private:
                qi::rule<Iterator, NewtonConfig(), Skipper> root_rule_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > max_its_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
            }; //re: NewtonParser




            /**
            The precision of a fixed-multiple-precision solve: Bertini 1's `precision`, in bits,
            read into FixedPrecisionConfig::precision in decimal digits, the fewest whose bits hold
            it (classic::DigitsForBits).
            */
            template<typename Iterator, typename Skipper>
            /// \brief Parser for the FixedPrecisionConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, FixedPrecisionConfig, Skipper> : qi::grammar<Iterator, FixedPrecisionConfig(), Skipper>
            {

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "config::FixedPrecision")
                {
                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;



                    std::string const precision_name = ::bertini::classic::ClassicNames<FixedPrecisionConfig>::precision;

                    root_rule_.name("config::FixedPrecision");
                    root_rule_ = (precision_[phx::bind( [](FixedPrecisionConfig & S, unsigned bits)
                                                        {
                                                            S.precision = ::bertini::classic::DigitsForBits(bits);
                                                        }, _val, _1 )]
                                  >> -no_setting_)
                    | no_setting_;

                    all_names_ = eps >> (no_case[precision_name] >> ':');

                    precision_.name("precision_");
                    precision_ = *(char_ - all_names_) >> (no_case[precision_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);


                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::FixedPrecision"))
                    );
                }


            private:
                qi::rule<Iterator, FixedPrecisionConfig(), ascii::space_type > root_rule_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > precision_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_setting_, all_names_;
            }; //re: FixedPrecisionConfig Parser







            /// \brief Alias bringing the AMP config type into this scope for the parser specialization below.
            using AdaptiveMultiplePrecisionConfig = AdaptiveMultiplePrecisionConfig;
            template<typename Iterator, typename Skipper>
            /// \brief Parser for the AdaptiveMultiplePrecisionConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, AdaptiveMultiplePrecisionConfig, Skipper> : qi::grammar<Iterator, AdaptiveMultiplePrecisionConfig(), Skipper>
            {

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "AdaptiveMultiplePrecisionConfig")
                {
                    using T = double;  ///< The number type used by this parser.

                    namespace phx = boost::phoenix;
                    using qi::_1;
                    using qi::_2;
                    using qi::_3;
                    using qi::_4;
                    using qi::_val;
                    using qi::eps;
                    using qi::lit;
                    using qi::char_;
                    using qi::omit;
                    using boost::spirit::lexeme;
                    using boost::spirit::as_string;
                    using boost::spirit::ascii::no_case;



                    std::string coefficient_bound_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::coefficient_bound;
                    std::string degree_bound_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::degree_bound;
                    std::string lin_solve_error_bnd_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::linear_solve_error_bound;
                    std::string jac_eval_err_bnd_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::jacobian_eval_error_bound;
                    std::string func_eval_err_bnd_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::function_eval_error_bound;
                    std::string safety_one_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::safety_digits_1;
                    std::string safety_two_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::safety_digits_2;
                    std::string max_prec_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::maximum_precision;
                    std::string max_num_prec_decs_name = ::bertini::classic::ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>::max_num_precision_decreases;

                    root_rule_.name("config::AMP");

                    root_rule_ = ((coefficient_bound_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, T num)
                                                           {
                                                               S.coefficient_bound = num;
                                                           }, _val, _1 )]
                                   ^ degree_bound_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, T num)
                                                             {
                                                                 S.degree_bound = num;
                                                             }, _val, _1 )]
                                   ^ lin_solve_error_bnd_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, T num)
                                                             {
                                                                 S.linear_solve_error_bound = num;
                                                             }, _val, _1 )]
                                   ^ jac_eval_err_bnd_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, T num)
                                                             {
                                                                 S.jacobian_eval_error_bound = num;
                                                             }, _val, _1 )]
                                   ^ func_eval_err_bnd_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, T num)
                                                             {
                                                                 S.function_eval_error_bound = num;
                                                             }, _val, _1 )]
                                   ^ safety_one_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, int num)
                                                             {
                                                                 S.safety_digits_1 = num;
                                                             }, _val, _1 )]
                                   ^ safety_two_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, int num)
                                                             {
                                                                 S.safety_digits_2 = num;
                                                             }, _val, _1 )]
                                   ^ max_prec_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, unsigned num)
                                                             {
                                                                 S.maximum_precision = num;
                                                             }, _val, _1 )]
                                   ^ max_num_prec_decs_[phx::bind( [](AdaptiveMultiplePrecisionConfig & S, unsigned num)
                                                             {
                                                                 S.max_num_precision_decreases = num;
                                                             }, _val, _1 )]
                                   )
                                  >> -no_setting_) | no_setting_;

                    all_names_ = (no_case[coefficient_bound_name] >> ':') |
                                 (no_case[degree_bound_name] >> ':') |
                                 (no_case[lin_solve_error_bnd_name] >> ':') |
                                 (no_case[jac_eval_err_bnd_name] >> ':') |
                                 (no_case[func_eval_err_bnd_name] >> ':') |
                                 (no_case[safety_one_name] >> ':') |
                                 (no_case[safety_two_name] >> ':') |
                                 (no_case[max_prec_name] >> ':') |
                                 (no_case[max_num_prec_decs_name] >> ':')
                                 ;


                    auto str_to_T = [](T & num, std::string const& str)
                                       {
                                        // std::cout << str << std::endl;
                                           num = bertini::NumTraits<T>::FromString(str);
                                       };


                    degree_bound_.name("degree_bound_");
                    degree_bound_ = *(char_ - all_names_) >> (no_case[degree_bound_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( str_to_T, _val, _1 )] >> ';';

                    coefficient_bound_.name("coefficient_bound_");
                    coefficient_bound_ = *(char_ - all_names_) >> (no_case[coefficient_bound_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( str_to_T, _val, _1 )] >> ';';

                    lin_solve_error_bnd_.name("lin_solve_error_bnd_");
                    lin_solve_error_bnd_ = *(char_ - all_names_) >> (no_case[lin_solve_error_bnd_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( str_to_T, _val, _1 )] >> ';';

                    jac_eval_err_bnd_.name("jac_eval_err_bnd_");
                    jac_eval_err_bnd_ = *(char_ - all_names_) >> (no_case[jac_eval_err_bnd_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( str_to_T, _val, _1 )] >> ';';

                    func_eval_err_bnd_.name("func_eval_err_bnd_");
                    func_eval_err_bnd_ = *(char_ - all_names_) >> (no_case[func_eval_err_bnd_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( str_to_T, _val, _1 )] >> ';';

                    safety_one_.name("safety_one_");
                    safety_one_ = *(char_ - all_names_) >> (no_case[safety_one_name] >> ':') >> qi::int_[_val=_1] >> ';';

                    safety_two_.name("safety_two_");
                    safety_two_ = *(char_ - all_names_) >> (no_case[safety_two_name] >> ':') >> qi::int_[_val=_1] >> ';';

                    max_prec_.name("max_prec_");
                    max_prec_ = *(char_ - all_names_) >> (no_case[max_prec_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    max_num_prec_decs_.name("max_num_prec_decs_");
                    max_num_prec_decs_ = *(char_ - all_names_) >> (no_case[max_num_prec_decs_name] >> ':') >> qi::uint_[_val=_1] >> ';';


                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);




                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::AMP"))
                    );



                }


            private:
                qi::rule<Iterator, AdaptiveMultiplePrecisionConfig(), ascii::space_type > root_rule_;

                qi::rule<Iterator, double(), ascii::space_type > degree_bound_, coefficient_bound_, lin_solve_error_bnd_, jac_eval_err_bnd_, func_eval_err_bnd_;
                qi::rule<Iterator, int(), ascii::space_type > safety_one_, safety_two_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > max_prec_, max_num_prec_decs_;

                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
                rules::LongNum<Iterator> mpfr_rules;



            }; //re: AMPParser





        } // re: namespace classic

    }// re: namespace parsing
}// re: namespace bertini
