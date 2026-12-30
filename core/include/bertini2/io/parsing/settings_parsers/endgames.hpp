//This file is part of Bertini 2.
//
//bertini2/io/parsing/settings_parsers/endgames.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/io/parsing/settings_parsers/endgames.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/io/parsing/settings_parsers/endgames.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
 \file bertini2/io/parsing/settings_parsers/endgames.hpp

 \brief Provides the parsing rules for endgames-related settings in bertini2.
 */

#pragma once


#include "bertini2/io/parsing/settings_parsers/base.hpp"
#include "bertini2/io/classic_settings.hpp"
#include "bertini2/endgames/config.hpp"


namespace bertini {
    namespace parsing {
        namespace classic {



            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the SecurityConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, bertini::endgame::SecurityConfig, Skipper> : qi::grammar<Iterator, bertini::endgame::SecurityConfig(), Skipper>
            {
                using T = double;  ///< The number type used by this parser.

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "SecurityConfig")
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



                    std::string level_name = ::bertini::classic::ClassicNames<endgame::SecurityConfig>::level;
                    std::string maxnorm_name = ::bertini::classic::ClassicNames<endgame::SecurityConfig>::max_norm;


                    root_rule_.name("config::Security");

                    root_rule_ = ((security_level_[phx::bind( [](bertini::endgame::SecurityConfig & S, int l)
                                                             {
                                                                 S.level = l;
                                                             }, _val, _1 )]
                                   ^ security_max_norm_[phx::bind( [](bertini::endgame::SecurityConfig & S, T norm)
                                                                  {
                                                                      S.max_norm = norm;
                                                                  }, _val, _1 )])
                                  >> -no_setting_) | no_setting_;

                    all_names_ = (no_case[level_name] >> ':') | (no_case[maxnorm_name] >> ':');

                    security_level_.name("security_level_");
                    security_level_ = *(char_ - all_names_) >> (no_case[level_name] >> ':') >> qi::int_[_val = _1] >> ';';

                    security_max_norm_.name("security_max_norm_");
                    security_max_norm_ = *(char_ - all_names_) >> (no_case[maxnorm_name] >> ':')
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
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::Security"))
                    );



                }


            private:
                qi::rule<Iterator, bertini::endgame::SecurityConfig(), ascii::space_type > root_rule_;
                qi::rule<Iterator, int(), ascii::space_type > security_level_;
                qi::rule<Iterator, T(), ascii::space_type > security_max_norm_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
                rules::LongNum<Iterator> mpfr_rules;



            }; //re: SecurityParser





            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the EndgameConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, bertini::endgame::EndgameConfig, Skipper> : qi::grammar<Iterator, bertini::endgame::EndgameConfig(), Skipper>
            {
                using T = double;  ///< The number type used by this parser.
                using R = mpq_rational; ///< Exact rational type (decimal-to-rational, no floating-point precision to go stale).


                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "EndgameConfig")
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



                    std::string samplefactor_name = ::bertini::classic::ClassicNames<endgame::EndgameConfig>::sample_factor;
                    std::string numpoints_name = ::bertini::classic::ClassicNames<endgame::EndgameConfig>::num_sample_points;
                    std::string mintrack_name = ::bertini::classic::ClassicNames<endgame::EndgameConfig>::min_track_time;
                    std::string final_tol_name = ::bertini::classic::ClassicNames<endgame::EndgameConfig>::final_tolerance;
                    std::string cyclecutoff_name = ::bertini::classic::ClassicNames<endgame::EndgameConfig>::cycle_cutoff_time;


                    root_rule_.name("config::Endgame");

                    root_rule_ = ((sample_factor_[phx::bind( [](bertini::endgame::EndgameConfig & S, R num)
                                                            {
                                                                S.sample_factor = num;
                                                            }, _val, _1 )]
                                   ^ min_track_[phx::bind( [](bertini::endgame::EndgameConfig & S, T num)
                                                          {
                                                              S.min_track_time = num;
                                                          }, _val, _1 )]
                                   ^ num_sample_[phx::bind( [](bertini::endgame::EndgameConfig & S, unsigned num)
                                                              {
                                                                  S.num_sample_points = num;
                                                              }, _val, _1 )]
                                   ^ final_tol_[phx::bind( [](bertini::endgame::EndgameConfig & S, T num)
                                                          {
                                                              S.final_tolerance = num;
                                                          }, _val, _1 )]
                                   ^ cycle_cutoff_[phx::bind( [](bertini::endgame::EndgameConfig & S, T num)
                                                          {
                                                              S.cycle_cutoff_time = num;
                                                          }, _val, _1 )])

                                  >> -no_setting_)
                    | no_setting_;


                    all_names_ = (no_case[samplefactor_name] >> ':') | (no_case[numpoints_name] >> ':')| (no_case[mintrack_name] >> ':')
                    | (no_case[final_tol_name] >> ':') | (no_case[cyclecutoff_name] >> ':');

                    sample_factor_.name("sample_factor_");
                    sample_factor_ = *(char_ - all_names_) >> (no_case[samplefactor_name] >> ':')
                    >> mpfr_rules.rational[phx::bind( [](R & num, std::string const& str)
                                                           {
                                                               num = bertini::NumTraits<R>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    min_track_.name("min_track_");
                    min_track_ = *(char_ - all_names_) >> (no_case[mintrack_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( [](T & num, std::string str)
                                                           {
                                                               num = bertini::NumTraits<T>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    num_sample_.name("num_sample_");
                    num_sample_ = *(char_ - all_names_) >> (no_case[numpoints_name] >> ':')
                    >> qi::uint_[_val=_1] >> ';';

                    cycle_cutoff_.name("cycle_cutoff_");
                    cycle_cutoff_ = *(char_ - all_names_) >> (no_case[cyclecutoff_name] >> ':')
                    >> mpfr_rules.number_string_[phx::bind( [](T & num, std::string str)
                                                           {
                                                               num = bertini::NumTraits<T>::FromString(str);
                                                           }, _val, _1 )] >> ';';

                    final_tol_.name("final_tol_");
                    final_tol_ = *(char_ - all_names_) >> (no_case[final_tol_name] >> ':')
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
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::Endgame"))
                    );



                }


            private:
                qi::rule<Iterator, bertini::endgame::EndgameConfig(), ascii::space_type > root_rule_;
                qi::rule<Iterator, R(), ascii::space_type > sample_factor_;
                qi::rule<Iterator, T(), ascii::space_type > min_track_, final_tol_, cycle_cutoff_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > num_sample_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
                rules::LongNum<Iterator> mpfr_rules;
            }; //re: EndgameParser





            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the PowerSeriesConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, bertini::endgame::PowerSeriesConfig, Skipper> : qi::grammar<Iterator, bertini::endgame::PowerSeriesConfig(), Skipper>
            {
                using T = double;  ///< The number type used by this parser.

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "bertini::endgame::PowerSeriesConfigType")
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



                    std::string maxcycle_name = ::bertini::classic::ClassicNames<endgame::PowerSeriesConfig>::max_cycle_number;


                    root_rule_.name("bertini::endgame::PowerSeriesConfig");

                    root_rule_ = (max_cycle_[phx::bind( [](bertini::endgame::PowerSeriesConfig & S, unsigned num)
                                                       {
                                                           S.max_cycle_number = num;
                                                       }, _val, _1 )]

                                  >> -no_setting_)
                    | no_setting_;



                    all_names_ = eps >> (no_case[maxcycle_name] >> ':');

                    max_cycle_.name("max_cycle_");
                    max_cycle_ = *(char_ - all_names_) >> (no_case[maxcycle_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);





                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("bertini::endgame::PowerSeriesConfig"))
                    );



                }


            private:
                qi::rule<Iterator, bertini::endgame::PowerSeriesConfig(), Skipper> root_rule_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > max_cycle_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
            }; //re: PowerSeriesParser





            /**

             */
            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the CauchyConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, bertini::endgame::CauchyConfig, Skipper> : qi::grammar<Iterator, bertini::endgame::CauchyConfig(), Skipper>
            {
                using T = double;  ///< The number type used by this parser.

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "bertini::endgame::CauchyConfig")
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



                    std::string ratiocutoff_name = ::bertini::classic::ClassicNames<endgame::CauchyConfig>::ratio_cutoff_time;


                    root_rule_.name("config::Cauchy");

                    root_rule_ = ((ratio_cutoff_[phx::bind( [](bertini::endgame::CauchyConfig & S, T num)
                                                             {
                                                                 S.ratio_cutoff_time = num;
                                                             }, _val, _1 )])
                                  >> -no_setting_) | no_setting_;

                    all_names_ = qi::eps >> (no_case[ratiocutoff_name] >> ':');

                    ratio_cutoff_.name("ratio_cutoff_");
                    ratio_cutoff_ = *(char_ - all_names_) >> (no_case[ratiocutoff_name] >> ':')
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
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("config::Cauchy"))
                    );



                }


            private:
                qi::rule<Iterator, bertini::endgame::CauchyConfig(), ascii::space_type > root_rule_;
                qi::rule<Iterator, T(), ascii::space_type > cycle_cutoff_, ratio_cutoff_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
                rules::LongNum<Iterator> mpfr_rules;



            }; //re: CauchyParser



            template<typename Iterator, typename Skipper> //boost::spirit::unused_type
            /// \brief Parser for the TrackBackConfig settings block of classic Bertini input.
            struct ConfigSettingParser<Iterator, bertini::endgame::TrackBackConfig, Skipper> : qi::grammar<Iterator, bertini::endgame::TrackBackConfig(), Skipper>
            {
                using T = double;  ///< The number type used by this parser.

                ConfigSettingParser() : ConfigSettingParser::base_type(root_rule_, "bertini::endgame::TrackBackConfig")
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



                    std::string min_cycle_name = ::bertini::classic::ClassicNames<endgame::TrackBackConfig>::min_cycle;
                    std::string junk_removal_name = ::bertini::classic::ClassicNames<endgame::TrackBackConfig>::junk_removal_test;
                    std::string maxdepth_name = ::bertini::classic::ClassicNames<endgame::TrackBackConfig>::max_depth_LDT;

                    root_rule_.name("bertini::endgame::TrackBackConfig");

                    root_rule_ = root_rule_ = ((min_cycle_[phx::bind( [](bertini::endgame::TrackBackConfig & S, unsigned num)
                                                                       {
                                                                           S.min_cycle = num;
                                                                       }, _val, _1 )]
                                               ^ junk_removal_[phx::bind( [](bertini::endgame::TrackBackConfig & S, int num)
                                                                         {
                                                                             S.junk_removal_test = static_cast<bool>(num);
                                                                         }, _val, _1 )]
                                               ^ max_depth_[phx::bind( [](bertini::endgame::TrackBackConfig & S, unsigned num)
                                                                       {
                                                                           S.max_depth_LDT = num;
                                                                       }, _val, _1 )]
                                              )
                                              >> -no_setting_) | no_setting_;



                    all_names_ = eps >> (no_case[min_cycle_name] >> ':') |
                                        (no_case[junk_removal_name] >> ':') |
                                        (no_case[maxdepth_name] >> ':');

                    min_cycle_.name("min_cycle_");
                    min_cycle_ = *(char_ - all_names_) >> (no_case[min_cycle_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    junk_removal_.name("junk_removal_");
                    junk_removal_ = *(char_ - all_names_) >> (no_case[junk_removal_name] >> ':') >> qi::int_[_val=_1] >> ';';

                    max_depth_.name("max_depth_");
                    max_depth_ = *(char_ - all_names_) >> (no_case[maxdepth_name] >> ':') >> qi::uint_[_val=_1] >> ';';

                    no_setting_.name("no_setting_");
                    no_setting_ = *(char_ - all_names_);

                    no_decl_.name("no_decl_");
                    no_decl_ = *(char_);





                    qi::on_error<qi::fail>(
                        root_rule_,
                        phx::bind(&ReportParseError, _1, _2, _3, _4, std::string("bertini::endgame::TrackBackConfig"))
                    );



                }


            private:
                qi::rule<Iterator, bertini::endgame::TrackBackConfig(), Skipper> root_rule_;
                qi::rule<Iterator, unsigned int(), ascii::space_type > min_cycle_, max_depth_;
                qi::rule<Iterator, int(), ascii::space_type > junk_removal_;
                qi::rule<Iterator, ascii::space_type, std::string()> no_decl_, no_setting_, all_names_;
            }; //re: TrackBackParser





        } // re: namespace classic

    }// re: namespace parsing
}// re: namespace bertini
