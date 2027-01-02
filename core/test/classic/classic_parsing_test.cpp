//This file is part of Bertini 2.
//
//classic_parsing_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//classic_parsing_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with classic_parsing_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  parsing.cpp


#include "bertini2/bertini.hpp"
#include <bertini2/io/parsing/classic_utilities.hpp>
#include <bertini2/io/parsing/system_parsers.hpp>
#include <bertini2/io/classic_writer.hpp>
#include <string>
#include <set>
#include <typeinfo>
#include <regex>
#include <algorithm>
#include <fstream>
#include <boost/filesystem.hpp>
#include <boost/test/unit_test.hpp>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace classic_parsing_test_tests {


BOOST_AUTO_TEST_SUITE(classic_parsing)


BOOST_AUTO_TEST_CASE(config_end_input_end_15) // 15
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\nEND; between INPUT\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\nEND;  efgh";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);
    BOOST_CHECK(config.find("between")==std::string::npos);

    BOOST_CHECK(input.find("tracktype: 1;")==std::string::npos);
    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(input.find("f = x^2 + y^2 - 1;")!=std::string::npos);
    BOOST_CHECK(input.find("efgh")==std::string::npos);
    BOOST_CHECK(input.find("between")==std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}


BOOST_AUTO_TEST_CASE(config_end_input_14) // 14
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\nEND; between INPUT\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);
    BOOST_CHECK(config.find("between")==std::string::npos);

    BOOST_CHECK(input.find("tracktype: 1;")==std::string::npos);
    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(input.find("between")==std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}


BOOST_AUTO_TEST_CASE(config_end_end_13) // 13
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\nEND;\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\nEND;  efgh";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("tracktype: 1;")==std::string::npos);
    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(input.find("efgh")==std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}



BOOST_AUTO_TEST_CASE(config_end__no_input_markers_12) // 12
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\nEND;\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("tracktype: 1;")==std::string::npos);
    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}


BOOST_AUTO_TEST_CASE(config_input_end_11) // 11
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\nINPUT\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\nEND;  efgh";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("tracktype: 1;")==std::string::npos);
    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(input.find("efgh")==std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}









BOOST_AUTO_TEST_CASE(config_input_10) // 10
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\n INPUT\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("tracktype: 1;")==std::string::npos);
    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}






//////////
//
//  TEST CASES WHERE CONFIG SHOULD BE EMPTY.
//
///////









BOOST_AUTO_TEST_CASE(input_end_3) // 3
{
    std::string test_string = "abcd INPUT\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\nEND;  efgh";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(input.find("efgh")==std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}


BOOST_AUTO_TEST_CASE(input_2) // 2
{
    std::string test_string = "abcd INPUT\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}

BOOST_AUTO_TEST_CASE(end_1) // 1
{
    std::string test_string = "\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\nEND;  efgh";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());

    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(input.find("efgh")==std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}


BOOST_AUTO_TEST_CASE(no_markers_0) // 0
{
    std::string test_string = "\n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n";

//  bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//  bertini::classic::SplitInputFile config_and_input;
//  std::string::const_iterator iter = test_string.begin();
//  std::string::const_iterator end = test_string.end();
//  phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    BOOST_CHECK(config_and_input.Readable());


    BOOST_CHECK(config.find("variable_group x, y;")==std::string::npos);

    BOOST_CHECK(input.find("variable_group x, y;")!=std::string::npos);

    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);

    BOOST_CHECK(input.find("INPUT")==std::string::npos);
    BOOST_CHECK(input.find("CONFIG")==std::string::npos);
    BOOST_CHECK(input.find("END;")==std::string::npos);

}








////////////////
//
//  TEST CASES WHERE CONFIG IS DISCARDED OR THE INPUT FILE IS MALFORMED
//
//////////////////////

BOOST_AUTO_TEST_CASE(config_end_9) // 9
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\n between \n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\nEND;  efgh";

//    bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//    bertini::classic::SplitInputFile config_and_input;
//    std::string::const_iterator iter = test_string.begin();
//    std::string::const_iterator end = test_string.end();
//    phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();


    BOOST_CHECK(config.find("abcd")==std::string::npos);
    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("variable_group x, y;")!=std::string::npos);
    BOOST_CHECK(config.find("f = x^2 + y^2 - 1;")!=std::string::npos);
    BOOST_CHECK(config.find("between")!=std::string::npos);


    BOOST_CHECK(config.find("CONFIG")==std::string::npos);
    BOOST_CHECK(config.find("INPUT;")==std::string::npos);
    BOOST_CHECK(config.find("END;")==std::string::npos);


}


BOOST_AUTO_TEST_CASE(config__8) // 8
{
    std::string test_string = "abcd CONFIG\n\ntracktype: 1;\n\n between \n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n  efgh";

//    bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//    bertini::classic::SplitInputFile config_and_input;
//    std::string::const_iterator iter = test_string.begin();
//    std::string::const_iterator end = test_string.end();
//    phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();


    BOOST_CHECK(!config_and_input.Readable());


}


BOOST_AUTO_TEST_CASE(end_input_end_7) // 7
{
    std::string test_string = "abcd tracktype: 1;\n\n END; between INPUT \n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n END; efgh";

//    bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//    bertini::classic::SplitInputFile config_and_input;
//    std::string::const_iterator iter = test_string.begin();
//    std::string::const_iterator end = test_string.end();
//    phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();


    BOOST_CHECK(!config_and_input.Readable());


}

BOOST_AUTO_TEST_CASE(end_input_6) // 6
{
    std::string test_string = "abcd tracktype: 1;\n\n END; between INPUT \n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\n\n efgh";

//    bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//    bertini::classic::SplitInputFile config_and_input;
//    std::string::const_iterator iter = test_string.begin();
//    std::string::const_iterator end = test_string.end();
//    phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();


    BOOST_CHECK(!config_and_input.Readable());


}


BOOST_AUTO_TEST_CASE(end___end_5) // 5
{
    std::string test_string = "abcd tracktype: 1;\n\n END; between \n\nvariable_group x, y;\nfunction f;\nf = x^2 + y^2 - 1;\nEND; \n efgh";

//    bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> parser;
//    bertini::classic::SplitInputFile config_and_input;
//    std::string::const_iterator iter = test_string.begin();
//    std::string::const_iterator end = test_string.end();
//    phrase_parse(iter, end, parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();


    BOOST_CHECK(!config_and_input.Readable());


}


BOOST_AUTO_TEST_CASE(uncomment)
{
    std::string test_string = "%Title of file\n  \n tracktype: 1;  %comment about setting\n %  More full comments\n %Another line of comments\n trackit: 12;\n %commentsetting: 4; \n  %%%%%%%%%%%%%%%%%END of Settings%%%%%%%%%%%%%%\n";

    bertini::parsing::classic::CommentStripper<std::string::const_iterator> parser;
    bertini::parsing::classic::SplitInputFile config_and_input;
    std::string::const_iterator iter = test_string.begin();
    std::string::const_iterator end = test_string.end();

    std::string test_out = "";
    bool s = phrase_parse(iter, end, parser, boost::spirit::ascii::space, test_out);

    std::string rest(iter, end);


    BOOST_CHECK(s && iter==end);

    BOOST_CHECK(test_out.find("%")==std::string::npos);
    BOOST_CHECK(test_out.find("Title of file")==std::string::npos);
    BOOST_CHECK(test_out.find("comment about setting")==std::string::npos);
    BOOST_CHECK(test_out.find("Another line of comments")==std::string::npos);
    BOOST_CHECK(test_out.find("commentsetting: 4;")==std::string::npos);
    BOOST_CHECK(test_out.find("END of Settings")==std::string::npos);

    BOOST_CHECK(test_out.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(test_out.find("trackit: 12;")!=std::string::npos);
}


BOOST_AUTO_TEST_CASE(test_split_and_uncomment)
{
    std::string test_string = "%Title of file\n CONFIG \n tracktype: 1;  %comment about setting\n %  More full comments\n %Another line of comments\n trackit: 12;\n %commentsetting: 4; \n  %%%%%%%%%%%%%%%%%END of Settings%%%%%%%%%%%%%%\n END; \n stuff %more comments\n INPUT\n %Beginning comments\n variable_group x,y; %variables\n % Parameters \n parameter t; \n function f\n %Polynomials \n f = x^2 + y;\n %End of INput\n END; stuff end";

//    bertini::classic::parsing::SplitFileInputConfig<std::string::const_iterator> split_parser;
    bertini::parsing::classic::CommentStripper<std::string::const_iterator> comment_parser;
//    bertini::classic::SplitInputFile config_and_input;
    std::string::const_iterator iter = test_string.begin();
    std::string::const_iterator end = test_string.end();
//    phrase_parse(iter, end, split_parser, boost::spirit::ascii::space, config_and_input);

    auto config_and_input = bertini::parsing::classic::ParseInputFile(test_string);

    auto config = config_and_input.Config();
    auto input = config_and_input.Input();

    std::string test_out = "";
    iter = config.begin();
    end = config.end();
    phrase_parse(iter, end, comment_parser, boost::spirit::ascii::space, test_out);
    config_and_input.SetConfig(test_out);

    test_out = "";
    iter = input.begin();
    end = input.end();
    phrase_parse(iter, end, comment_parser, boost::spirit::ascii::space, test_out);
    config_and_input.SetInput(test_out);
    config = config_and_input.Config();
    input = config_and_input.Input();


    std::string rest(iter, end);



    BOOST_CHECK(config.find("%")==std::string::npos);
    BOOST_CHECK(config.find("Title of file")==std::string::npos);
    BOOST_CHECK(config.find("comment about setting")==std::string::npos);
    BOOST_CHECK(input.find("%")==std::string::npos);
    BOOST_CHECK(input.find("Title of file")==std::string::npos);
    BOOST_CHECK(input.find("comment about setting")==std::string::npos);

    BOOST_CHECK(config.find("tracktype: 1;")!=std::string::npos);
    BOOST_CHECK(config.find("trackit: 12;")!=std::string::npos);

    BOOST_CHECK(input.find("variable_group x,y;")!=std::string::npos);
    BOOST_CHECK(input.find("f = x^2 + y;")!=std::string::npos);

}


// The classic WRITER is the inverse of the parser: emitting a system to classic syntax and parsing
// it back must reconstruct an equivalent system (so a Bertini 1 run sees the same problem).
BOOST_AUTO_TEST_CASE(classic_writer_round_trips_a_system)
{
    using namespace bertini;
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(x*x + y*y - 1);
    sys.AddFunction(x - y);

    System reparsed{ classic::SystemToClassic(sys) };
    BOOST_CHECK_EQUAL(reparsed.NumNaturalFunctions(), sys.NumNaturalFunctions());

    // identical values at a generic point -> the emitted classic text is a faithful round-trip
    Vec<complex_dbl> pt(2); pt << complex_dbl(0.3, 0.7), complex_dbl(-0.4, 0.2);
    auto a = sys.Eval(pt);
    auto b = reparsed.Eval(pt);
    BOOST_REQUIRE_EQUAL(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i)
        BOOST_CHECK_SMALL(abs(a(i) - b(i)), 1e-12);
}


// b2#366: a homotopy is a system too.  Its path variable must be declared in the emitted text,
// or the functions that use it do not parse back and the round trip fails.
BOOST_AUTO_TEST_CASE(classic_writer_round_trips_a_homotopy_with_its_path_variable)
{
    using namespace bertini;
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    auto t = node::Variable::Make("t");
    auto one = node::Integer::Make(1);
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddPathVariable(t);
    sys.AddFunction((one - t) * (x*x + y*y - one) + t * (x*x - one));
    sys.AddFunction(x - y * t);

    std::string const emitted = classic::SystemToClassic(sys);
    BOOST_CHECK(emitted.find("pathvariable t;") != std::string::npos);

    System reparsed{ emitted };
    BOOST_CHECK(reparsed.HavePathVariable());
    BOOST_CHECK_EQUAL(reparsed.NumNaturalFunctions(), sys.NumNaturalFunctions());

    Vec<complex_dbl> pt(2); pt << complex_dbl(0.3, 0.7), complex_dbl(-0.4, 0.2);
    complex_dbl const time(0.37, -0.11);
    auto a = sys.Eval(pt, time);
    auto b = reparsed.Eval(pt, time);
    BOOST_REQUIRE_EQUAL(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i)
        BOOST_CHECK_SMALL(abs(a(i) - b(i)), 1e-12);
}


// Regression: a classic input FILE with '%' comments must parse.  The blackbox reads files via
// the Path overload of SplitIntoConfigAndInput, which used to split the raw text WITHOUT running
// the CommentStripper first -- so a '%' comment (Bertini 1's comment marker) survived into the
// input section and the system parser choked ("did not consume entire input").  Comments appear
// here both on their own line and trailing real declarations, in both CONFIG and INPUT.
BOOST_AUTO_TEST_CASE(file_with_percent_comments_parses)
{
    namespace fs = boost::filesystem;
    auto path = fs::temp_directory_path() / fs::unique_path("b2_comment_%%%%-%%%%.b2");

    {
        std::ofstream out(path.string());
        out <<
            "CONFIG\n"
            "% a full-line comment in config\n"
            "tracktype: 0;   % trailing comment after a real setting\n"
            "END;\n"
            "INPUT\n"
            "% two groups => multihomogeneous; this comment must be stripped\n"
            "variable_group x;\n"
            "variable_group y;   % trailing comment on a declaration\n"
            "function f1, f2;\n"
            "f1 = x*y - 1;\n"
            "f2 = x + y - 3;   % and another\n"
            "END;\n";
    }

    std::string config, input;
    bertini::parsing::classic::SplitIntoConfigAndInput(config, input, path);
    fs::remove(path);

    // the '%' comment text is gone from both sections...
    BOOST_CHECK(config.find('%') == std::string::npos);
    BOOST_CHECK(input.find('%')  == std::string::npos);
    // ...while the real declarations survive...
    BOOST_CHECK(input.find("variable_group x;") != std::string::npos);
    BOOST_CHECK(input.find("f1 = x*y - 1;")     != std::string::npos);

    // ...and the system parser actually consumes the comment-free input.
    bertini::System sys;
    auto iter = input.begin();
    auto end  = input.end();
    bertini::parsing::classic::parse(iter, end, sys);
    BOOST_CHECK_EQUAL(sys.NumNaturalFunctions(), 2u);
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
}


// ---- Unicode (UTF-8) identifier support ----
// The classic grammar accepts Unicode *letters* as identifiers (Ω, α, CJK, ...),
// storing names as their raw UTF-8 bytes.  UTF-8 is spelled with byte escapes so
// the source stays plain ASCII (portable across compilers), and inputs are built
// by std::string concatenation so a hex escape never swallows a following digit.
// See io/parsing/unicode_ident.hpp.
    const std::string kOmega = "\xCE\xA9";         // U+03A9 GREEK CAPITAL LETTER OMEGA
    const std::string kAlpha = "\xCE\xB1";         // U+03B1 GREEK SMALL LETTER ALPHA
    const std::string kCJK   = "\xE4\xB8\xAD";     // U+4E2D
    const std::string kParty = "\xF0\x9F\x8E\x89"; // U+1F389 PARTY POPPER (single-code-point emoji)
    // 👍🏽 = THUMBS UP (U+1F44D) + skin-tone modifier (U+1F3FD): a two-code-point emoji.
    const std::string kThumbsToned = "\xF0\x9F\x91\x8D" "\xF0\x9F\x8F\xBD";
    // 👩‍👩‍👧 = WOMAN + ZWJ + WOMAN + ZWJ + GIRL: a five-code-point ZWJ sequence.
    const std::string kFamily = "\xF0\x9F\x91\xA9" "\xE2\x80\x8D" "\xF0\x9F\x91\xA9"
                                "\xE2\x80\x8D" "\xF0\x9F\x91\xA7";

BOOST_AUTO_TEST_CASE(unicode_variable_group_omega_parses)
{
    std::string input = "variable_group " + kOmega + ", " + kAlpha + ";\n"
                        "function f;\n"
                        "f = " + kOmega + "^2 + " + kAlpha + "^2 - 1;\n";
    bertini::System sys{ input };
    BOOST_CHECK_EQUAL(sys.NumNaturalFunctions(), 1u);
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
    auto names = sys.VariableNameSet();
    BOOST_CHECK(names.count(kOmega) == 1);
    BOOST_CHECK(names.count(kAlpha) == 1);
}

BOOST_AUTO_TEST_CASE(unicode_name_roundtrips_utf8)
{
    using namespace bertini;
    std::string input = "variable_group " + kOmega + ";\n"
                        "function f;\n"
                        "f = " + kOmega + "^2 - 2;\n";
    System sys{ input };
    std::string emitted = classic::SystemToClassic(sys);   // the classic writer emits UTF-8
    BOOST_CHECK(emitted.find(kOmega) != std::string::npos);
}

BOOST_AUTO_TEST_CASE(unicode_cjk_variable_parses)
{
    std::string input = "variable_group " + kCJK + ", y;\n"
                        "function f;\n"
                        "f = " + kCJK + " + y;\n";
    bertini::System sys{ input };
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
    BOOST_CHECK(sys.VariableNameSet().count(kCJK) == 1);
}

BOOST_AUTO_TEST_CASE(unicode_mixed_ascii_unicode_identifier)
{
    // A single identifier mixing ASCII and Unicode letters/digits.
    std::string ident = "x" + kOmega + "1";
    std::string input = "variable_group " + ident + ", y;\n"
                        "function f;\n"
                        "f = " + ident + " + y;\n";
    bertini::System sys{ input };
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
    BOOST_CHECK(sys.VariableNameSet().count(ident) == 1);
}

BOOST_AUTO_TEST_CASE(unicode_symbol_prefix_not_greedy)
{
    // Ω is declared but Ωα is not; the boundary guard stops the known symbol Ω from
    // matching a prefix of Ωα, so referencing Ωα must fail to parse rather than
    // silently becoming Ω (leaving α dangling).
    std::string input = "variable_group " + kOmega + ";\n"
                        "function f;\n"
                        "f = " + kOmega + kAlpha + ";\n";
    BOOST_CHECK_THROW(bertini::System sys{ input }, std::runtime_error);
}

BOOST_AUTO_TEST_CASE(utf8_bom_is_stripped)
{
    // A leading UTF-8 BOM must be dropped by System(std::string) so it is not seen
    // as a stray leading character.
    std::string input = std::string("\xEF\xBB\xBF") +
                        "variable_group x, y;\n"
                        "function f;\n"
                        "f = x^2 + y^2 - 1;\n";
    bertini::System sys{ input };
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
    BOOST_CHECK_EQUAL(sys.NumNaturalFunctions(), 1u);
}

BOOST_AUTO_TEST_CASE(emoji_variable_parses)
{
    // Single-code-point emoji are valid identifiers.
    std::string input = "variable_group " + kParty + ", y;\n"
                        "function f;\n"
                        "f = " + kParty + " + y;\n";
    bertini::System sys{ input };
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
    BOOST_CHECK(sys.VariableNameSet().count(kParty) == 1);
}

BOOST_AUTO_TEST_CASE(multipoint_emoji_variable_parses)
{
    // A multi-code-point emoji (skin-toned, and a ZWJ sequence) reads as ONE
    // contiguous identifier -- the whole byte sequence is the variable's name.
    std::string input = "variable_group " + kThumbsToned + ", " + kFamily + ";\n"
                        "function f;\n"
                        "f = " + kThumbsToned + " + " + kFamily + ";\n";
    bertini::System sys{ input };
    BOOST_CHECK_EQUAL(sys.NumVariables(), 2u);
    auto names = sys.VariableNameSet();
    BOOST_CHECK(names.count(kThumbsToned) == 1);   // not split at the skin-tone modifier
    BOOST_CHECK(names.count(kFamily) == 1);        // not split at the ZWJs
}



// ---- the classic-input round trip, and the three defects found in it -----------------
//
// ClassicInputFile() emits a complete Bertini 1 file (CONFIG ... END; then
// INPUT ... END;) because its purpose is running the same problem in Bertini 1.  The
// grammar reads the INPUT-section body.  The two must round-trip, and where they cannot,
// they must say so rather than yield an empty system.  See #395, #396, #397.

    /// f = (x^2+y^2+z^2+3)^2 - 16(x^2+y^2) -- a torus.  TOTAL DEGREE 4.
    bertini::System TorusSystem()
    {
        using bertini::node::Variable;
        auto x = Variable::Make("x"), y = Variable::Make("y"), z = Variable::Make("z");
        bertini::System sys;
        bertini::VariableGroup vars{x, y, z};
        sys.AddVariableGroup(vars);
        sys.AddFunction(pow(pow(x,2)+pow(y,2)+pow(z,2)+3, 2) - 16*(pow(x,2)+pow(y,2)));
        return sys;
    }

BOOST_AUTO_TEST_CASE(classic_file_of_a_system_with_no_functions_does_not_crash)
{
    // REGRESSION (#395): this SEGFAULTED.  CoefficientBound ends in
    //   max(f_vals.array().abs().maxCoeff(), dh_dx.array().abs().maxCoeff(), bound)
    // and with no functions both arrays are EMPTY -- Eigen's maxCoeff() on an empty array
    // is undefined behaviour.  ClassicInputFile reaches it because the CONFIG section
    // emits `coefficientbound:`.  DegreeBound(), in the same file, already guarded the
    // identical case; CoefficientBound never did.
    bertini::System empty;
    BOOST_CHECK_NO_THROW(bertini::classic::ClassicInputFile(empty, ""));
    BOOST_CHECK_EQUAL(empty.CoefficientBound<bertini::complex_dbl>(), 0.0);

    using bertini::node::Variable;
    bertini::System vars_only;
    bertini::VariableGroup vg{Variable::Make("x")};
    vars_only.AddVariableGroup(vg);          // variables, but still no functions
    BOOST_CHECK_NO_THROW(bertini::classic::ClassicInputFile(vars_only, ""));
}

BOOST_AUTO_TEST_CASE(a_full_classic_file_parses_back_into_the_same_system)
{
    // REGRESSION (#396): the emitted file could not be read back -- it failed at line 2 on
    // the CONFIG block, `expected "=" found "tracktype: 0;"`.
    auto sys = TorusSystem();
    auto text = bertini::classic::ClassicInputFile(sys, "");

    bertini::System back;
    BOOST_REQUIRE_NO_THROW(back = bertini::System(text));
    BOOST_CHECK_EQUAL(back.NumTotalFunctions(), 1);
    BOOST_CHECK_EQUAL(back.NumVariables(), 3);

    // The CONFIG section is deliberately NOT compared: `coefficientbound` is estimated by
    // evaluating at RANDOM points, so two emissions of one system differ there.
    auto body = [](std::string const& t){ return t.substr(t.find("INPUT")); };
    BOOST_CHECK_EQUAL(body(text), body(bertini::classic::ClassicInputFile(back, "")));
}

BOOST_AUTO_TEST_CASE(a_bare_input_section_body_still_parses)
{
    // the pre-existing calling convention: unwrapping must be a no-op for a bare body
    bertini::System s("variable_group x, y, z;\nfunction f0;\nf0 = x^2+y^2+z^2-1;\n");
    BOOST_CHECK_EQUAL(s.NumTotalFunctions(), 1);
    BOOST_CHECK_EQUAL(s.NumVariables(), 3);
}

BOOST_AUTO_TEST_CASE(a_commented_classic_file_parses_like_the_uncommented_one)
{
    // #407: comments anywhere in a classic input -- whole lines, the tail of a declaration,
    // and (the trap) a comment that mentions INPUT or END; -- must not reach the grammar
    // or fool the file unwrapping.  Both entry points: a bare body and a full file.
    std::string const clean =
        "variable_group x, y;\nfunction f, g;\nf = x^2 + y^2 - 1;\ng = x - y;\n";
    std::string const commented =
        "% a title line for the whole file\n"
        "variable_group x, y;   % the unknowns\n"
        "% function END; INPUT -- keywords inside a comment mean nothing\n"
        "function f, g;\n"
        "f = x^2 + y^2 - 1; % the circle\n"
        "%g = x + y;\n"
        "g = x - y;   % the line, no newline after this comment";
    bertini::System expected(clean), from_body, from_file;
    BOOST_REQUIRE_NO_THROW(from_body = bertini::System(commented));
    BOOST_CHECK(from_body.IsSame(expected));
    BOOST_CHECK_EQUAL(from_body.NumTotalFunctions(), 2);

    std::string const file =
        "CONFIG % settings\n tracktype: 0; % zero-dimensional\n END; % of CONFIG\n\n"
        "INPUT % the system\n" + commented + "\nEND;\n";
    BOOST_REQUIRE_NO_THROW(from_file = bertini::System(file));
    BOOST_CHECK(from_file.IsSame(expected));
}

BOOST_AUTO_TEST_CASE(power_of_a_sum_reports_its_total_degree_not_the_sum_of_per_variable_degrees)
{
    // REGRESSION (#397): PowerOperator::Degree(VariableGroup) summed the per-variable
    // degrees, which is valid only for a MONOMIAL.  (x+y)^2 has degree 2 in x and 2 in y
    // but TOTAL degree 2 -- it reported 4, and (x^2+y^2+z^2+3)^2 reported 12 instead of 4.
    //
    // Invisible from C++/Python integer powers, which build an IntegerPowerOperator whose
    // group degree was always right; only the classic parser builds the generic
    // PowerOperator.  And invisible in ungrouped Degrees() -- it showed only through
    // Degrees(Variables()), which is what DegreeBound() calls, and DegreeBound feeds AMP.
    struct Case { char const* expr; int total_degree; };
    for (auto const& c : { Case{"x^4", 4}, Case{"(x+y)^2", 2},
                           Case{"(x^2+y^2)^2", 4}, Case{"(x^2+y^2+z^2+3)^2", 4} })
    {
        bertini::System s(std::string("variable_group x, y, z;\nfunction f0;\nf0 = ")
                          + c.expr + ";\n");
        BOOST_CHECK_MESSAGE(s.DegreeBound() == c.total_degree,
            "DegreeBound() for " << c.expr << " was " << s.DegreeBound()
            << ", expected " << c.total_degree);
    }
}

BOOST_AUTO_TEST_CASE(degree_bound_agrees_between_a_built_and_a_parsed_system)
{
    // The consequence that matters: a system round-tripped through classic input must track
    // under the SAME AMP degree bound as the one it was built from.
    auto built = TorusSystem();
    bertini::System parsed(bertini::classic::ClassicInputFile(built, ""));
    BOOST_CHECK_EQUAL(built.DegreeBound(), 4);
    BOOST_CHECK_EQUAL(parsed.DegreeBound(), built.DegreeBound());
}


BOOST_AUTO_TEST_CASE(classic_file_of_a_non_polynomial_system_says_why_the_degree_bound_is_absent)
{
    // Bertini 1 will not go past parsing a non-polynomial input, so this file is for looking at
    // rather than for feeding to it -- "here is what Bertini 1 would eat, if it could".  Writing
    // it must therefore keep working, even though the system has no degree bound and asking for
    // one now throws.  The setting becomes a comment naming the reason.
    using namespace bertini;
    using bertini::node::Variable;

    auto x = Variable::Make("x");
    System s;
    s.AddVariableGroup(VariableGroup{x});
    s.AddFunction(sin(x) - 1);

    BOOST_CHECK(!s.IsPolynomial());
    BOOST_CHECK_THROW(s.DegreeBound(), std::runtime_error);

    std::string text;
    BOOST_REQUIRE_NO_THROW(text = classic::ClassicInputFile(s, ""));
    BOOST_CHECK(text.find("% degreebound:") != std::string::npos);
    BOOST_CHECK(text.find("\ndegreebound:") == std::string::npos);

    // And it still reads back into b2, because our parser strips comments.
    System reparsed;
    BOOST_REQUIRE_NO_THROW(reparsed = System(text));
    BOOST_CHECK_EQUAL(reparsed.NumTotalFunctions(), 1u);
    BOOST_CHECK(!reparsed.IsPolynomial());
}

// b2#441.  The root rule accepts any number of any declaration block in any order and used to
// check nothing, so two mistakes in an input file went unreported: a name declared and never
// defined reached std::map::at and came out as the meaningless "map::at" (an IndexError in
// Python), and a second pathvariable was accepted, quietly overwriting the first.

/// \brief Whether an exception's message mentions each of the given fragments.
bool MessageMentions(std::runtime_error const& e, std::vector<std::string> const& fragments)
{
    std::string const what = e.what();
    for (auto const& f : fragments)
        if (what.find(f) == std::string::npos)
        {
            BOOST_TEST_MESSAGE("message did not mention \"" << f << "\": " << what);
            return false;
        }
    return true;
}


BOOST_AUTO_TEST_CASE(a_function_declared_but_never_defined_says_which_one)
{
    std::string const input =
        "variable_group x;\n"
        "function f, g;\n"
        "f = x^2 - 1;\n";

    BOOST_CHECK_EXCEPTION(bertini::System{input}, std::runtime_error,
        [](std::runtime_error const& e){
            // the name the user forgot, and what it was declared as -- not "map::at"
            return MessageMentions(e, {"g", "function", "declared but never defined"});
        });
}

BOOST_AUTO_TEST_CASE(a_constant_declared_but_never_defined_is_an_error_too)
{
    // This already failed before b2#441 (it fails earlier, in the grammar), so this pins the
    // behaviour rather than changing it: what matters is that it does not reach map::at.
    std::string const no_constant =
        "variable_group x;\n"
        "constant c;\n"
        "function f;\n"
        "f = x^2 - 1;\n";

    BOOST_CHECK_THROW(bertini::System{no_constant}, std::runtime_error);
}

BOOST_AUTO_TEST_CASE(a_parameter_declared_but_never_defined_is_a_parameter_of_the_system)
{
    // Bertini 1 writes a parameter homotopy's parameters this way: declared, with no defining
    // line, their values coming from outside the input.
    std::string const input =
        "variable_group x;\n"
        "parameter p;\n"
        "function f;\n"
        "f = x^2 - p;\n";

    bertini::System const system{input};
    BOOST_REQUIRE_EQUAL(system.NumParameters(), 1u);
    BOOST_CHECK_EQUAL(system.Parameters()[0]->name(), "p");
    BOOST_CHECK(!system.HasEveryParameterValue());
}

BOOST_AUTO_TEST_CASE(declaring_two_path_variables_is_an_error)
{
    std::string const input =
        "variable_group x;\n"
        "pathvariable t;\n"
        "pathvariable s;\n"
        "function f;\n"
        "f = x*t;\n";

    BOOST_CHECK_EXCEPTION(bertini::System{input}, std::runtime_error,
        [](std::runtime_error const& e){
            return MessageMentions(e, {"pathvariable", "exactly one"});
        });
}

BOOST_AUTO_TEST_CASE(one_path_variable_is_still_fine)
{
    std::string const input =
        "variable_group x;\n"
        "pathvariable t;\n"
        "function f;\n"
        "f = x*t;\n";

    bertini::System sys;
    BOOST_REQUIRE_NO_THROW(sys = bertini::System{input});
    BOOST_CHECK(sys.HavePathVariable());
    BOOST_CHECK_EQUAL(sys.NumTotalFunctions(), 1u);
}


// b2#495.  The grammar reserves the constants pi, Pi, e, E, i and I, the declaration keywords, and
// every name already declared.  It used to reserve every name that merely BEGINS with one of them:
// `ex`, `energy`, `pivot` and `Iy` were refused at their declaration, a line `constantly = x;` was
// read as the keyword `constant`, and a subfunction `fx` was read as the definition of a declared
// function `f`.  b2 builds systems with any of these names, so its own classic text did not parse
// back.

/// \brief One kind of declaration, as classic text with the placeholder NAME for the name declared.
struct DeclarationKind
{
    std::string kind;       ///< what is declared, for the failure message
    std::string text;       ///< the input, with NAME where the name goes
    bool declares_variable; ///< whether NAME is a variable the parsed system lists among its variables
};

std::vector<DeclarationKind> EveryDeclarationKind()
{
    return {
        {"variable group",
         "variable_group NAME, x;\nfunction f;\nf = NAME*x - 3/7;\n", true},
        {"homogeneous variable group",
         "hom_variable_group NAME, x;\nfunction f;\nf = NAME^2 - 5*x^2;\n", true},
        {"ungrouped variable",
         "variable NAME;\nfunction f;\nf = NAME^2 - 2/9;\n", true},
        {"path variable",
         "variable_group x;\npathvariable NAME;\nfunction f;\nf = x^2 - NAME*x + 4/11;\n", false},
        {"function",
         "variable_group x;\nfunction NAME, f;\nNAME = x^3 - 6/13;\nf = x - 2;\n", false},
        {"constant",
         "variable_group x;\nconstant NAME;\nfunction f;\nNAME = 0.375;\nf = NAME*x^2 - 1;\n", false},
        {"parameter",
         "variable_group x;\npathvariable t;\nparameter NAME;\nfunction f;\nNAME = t^2;\nf = x - NAME;\n", false},
        {"subfunction",
         "variable_group x;\nfunction f;\nNAME = x^2 + 2/3;\nf = NAME*x - 1;\n", false},
    };
}

std::string WithName(std::string text, std::string const& name)
{
    for (auto at = text.find("NAME"); at != std::string::npos; at = text.find("NAME", at + name.size()))
        text.replace(at, 4, name);
    return text;
}

/// \brief The system's functions at one point, and at one time if it has a path variable.
bertini::Vec<bertini::complex_dbl> EvalAtAPoint(bertini::System & sys)
{
    using bertini::complex_dbl;
    bertini::Vec<complex_dbl> pt(sys.NumVariables());
    for (Eigen::Index i = 0; i < pt.size(); ++i)
        pt(i) = complex_dbl(0.3 + 0.17*i, -0.41 + 0.23*i);
    if (sys.HavePathVariable())
        return sys.Eval(pt, complex_dbl(0.37, -0.11));
    return sys.Eval(pt);
}


BOOST_AUTO_TEST_CASE(names_that_begin_with_a_reserved_word_are_declared_as_every_kind)
{
    // Each begins with a constant (pi, Pi, e, E, i, I), a keyword, or `x` or `f`, which every
    // template declares (`f` as a function, so a subfunction `fx` must not be read as `f`'s
    // definition).  `zz` begins with nothing reserved; it gives the value each must agree with.
    std::vector<std::string> const names = {
        "pivot", "pi0_1", "Pix", "ex", "energy", "eps1", "Eta", "imag", "Iy", "Ivar",
        "variables", "variable_groups", "functional", "constantly", "parameters", "pathvariable2",
        "randomness", "random_reals", "xy", "fx",
        "e" + kAlpha,
    };

    for (auto const& kind : EveryDeclarationKind())
    {
        bertini::System reference{ WithName(kind.text, "zz") };
        auto const expected = EvalAtAPoint(reference);

        for (auto const& name : names)
        {
            BOOST_TEST_CONTEXT(kind.kind << " named " << name)
            {
                bertini::System sys;
                BOOST_REQUIRE_NO_THROW(sys = bertini::System{ WithName(kind.text, name) });
                if (kind.declares_variable)
                    BOOST_CHECK_EQUAL(sys.VariableNameSet().count(name), 1u);
                if (sys.HavePathVariable() && kind.text.find("pathvariable NAME") != std::string::npos)
                    BOOST_CHECK_EQUAL(sys.GetPathVariable()->name(), name);

                auto const got = EvalAtAPoint(sys);
                BOOST_REQUIRE_EQUAL(got.size(), expected.size());
                for (Eigen::Index i = 0; i < got.size(); ++i)
                    BOOST_CHECK_EQUAL(got(i), expected(i));
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(the_reserved_words_themselves_are_still_refused)
{
    // What #495 keeps: a constant or keyword cannot be declared, nor can a name twice.
    for (std::string const name : {"pi", "Pi", "e", "E", "i", "I",
                                   "variable_group", "variable", "function", "constant",
                                   "parameter", "pathvariable", "random", "random_real"})
        BOOST_TEST_CONTEXT("variable named " << name)
            BOOST_CHECK_THROW(bertini::System{ "variable_group " + name + ";\nfunction f;\nf = "
                                               + name + " - 1;\n" }, std::runtime_error);

    BOOST_CHECK_THROW(bertini::System{ "variable_group x, x;\nfunction f;\nf = x - 1;\n" },
                      std::runtime_error);
    BOOST_CHECK_THROW(bertini::System{ "variable_group x, y;\nfunction x;\nx = y - 1;\n" },
                      std::runtime_error);
    // random_y begins with the keyword random, and is declared: the second declaration is refused.
    BOOST_CHECK_THROW(bertini::System{ "variable_group random_y, random_y;\nfunction f;\nf = random_y - 1;\n" },
                      std::runtime_error);
}

// b2#545, ADR-0096.  Classic text is the system in user coordinates.  A homogenized system was
// written with functions that used HOM_VAR_0 and declarations that did not declare it, so its text
// did not parse.  It is now written as it was before homogenizing, and a patch is not written.

/// \brief x^2 + y^2 - c, x*y - 1 and a named subexpression, in one affine group.
bertini::System AffineCircleAndHyperbola()
{
    using namespace bertini;
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    auto r = node::NamedExpression::Make(x*x + y*y, "radius_squared");
    System sys;
    sys.AddVariableGroup(VariableGroup{x, y});
    sys.AddFunction(r - node::Rational::Make(706, 100, 0, 1));
    sys.AddFunction(x*y - node::Complex::Make("0.375") * x - 1);
    return sys;
}


BOOST_AUTO_TEST_CASE(a_homogenized_system_is_written_as_it_was_before_homogenizing)
{
    using namespace bertini;
    System const original = AffineCircleAndHyperbola();
    std::string const text = classic::SystemToClassic(original);

    System homogenized = original;
    homogenized.Homogenize();
    BOOST_CHECK_EQUAL(classic::SystemToClassic(homogenized), text);

    homogenized.AutoPatch();
    std::string const patched_text = classic::SystemToClassic(homogenized);
    BOOST_CHECK_EQUAL(patched_text, text);
    BOOST_CHECK(patched_text.find("HOM_VAR") == std::string::npos);

    System reparsed;
    BOOST_REQUIRE_NO_THROW(reparsed = System{ patched_text });
    BOOST_CHECK_EQUAL(reparsed.NumVariables(), original.NumVariables());
    BOOST_CHECK(!reparsed.IsPatched());

    System original_copy = original;
    auto const a = EvalAtAPoint(original_copy);
    auto const b = EvalAtAPoint(reparsed);
    BOOST_REQUIRE_EQUAL(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i)
        BOOST_CHECK_EQUAL(a(i), b(i));
}

BOOST_AUTO_TEST_CASE(a_patched_projective_group_is_written_without_its_patch)
{
    using namespace bertini;
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    auto z = node::Variable::Make("z");
    System sys;
    sys.AddHomVariableGroup(VariableGroup{x, y, z});
    sys.AddFunction(x*x - node::Rational::Make(5, 3, 0, 1)*y*z);
    sys.AddFunction(x*y + z*z);
    std::string const text = classic::SystemToClassic(sys);

    sys.AutoPatch();
    BOOST_REQUIRE(sys.IsPatched());
    BOOST_CHECK_EQUAL(classic::SystemToClassic(sys), text);

    System reparsed{ text };
    BOOST_CHECK(!reparsed.IsPatched());
    BOOST_CHECK_EQUAL(reparsed.NumTotalFunctions(), 2u);
}

BOOST_AUTO_TEST_CASE(variable_groups_are_written_in_the_order_they_were_declared)
{
    // A projective group declared before an affine one, and an ungrouped variable last: the text
    // used to put every affine group first and leave the ungrouped variable out, so it parsed back
    // with another variable ordering, or not at all.
    using namespace bertini;
    auto a = node::Variable::Make("a");
    auto b = node::Variable::Make("b");
    auto x = node::Variable::Make("x");
    auto u = node::Variable::Make("u");
    System sys;
    sys.AddHomVariableGroup(VariableGroup{a, b});
    sys.AddVariableGroup(VariableGroup{x});
    sys.AddUngroupedVariable(u);
    sys.AddFunction(a*x - b*u);
    sys.AddFunction(a*a - node::Rational::Make(2, 7, 0, 1)*b*b);
    sys.AddFunction(x*u - 3);

    System reparsed{ classic::SystemToClassic(sys) };

    auto names = [](System const& s){
        std::vector<std::string> out;
        for (auto const& v : s.Variables())
            out.push_back(v->name());
        return out;
    };
    auto const expected = names(sys);
    auto const got = names(reparsed);
    BOOST_CHECK_EQUAL_COLLECTIONS(got.begin(), got.end(), expected.begin(), expected.end());

    auto const fa = EvalAtAPoint(sys);
    auto const fb = EvalAtAPoint(reparsed);
    BOOST_REQUIRE_EQUAL(fa.size(), fb.size());
    for (Eigen::Index i = 0; i < fa.size(); ++i)
        BOOST_CHECK_EQUAL(fa(i), fb(i));
}

BOOST_AUTO_TEST_CASE(a_function_added_after_homogenizing_leaves_no_form_in_user_coordinates)
{
    using namespace bertini;
    System sys = AffineCircleAndHyperbola();
    sys.Homogenize();
    sys.AddFunction(node::Variable::Make("x") - 2);
    BOOST_CHECK_THROW(classic::SystemToClassic(sys), InvalidOperation);
    BOOST_CHECK_THROW(sys.NaturalFunctionsInUserCoordinates(), InvalidOperation);
}

// b2#614.  A slice added to a homogenized system is a parameter of it, and its rows in the user's
// coordinates are written from its value (ADR-0113).  So the square system of a witness set of a
// homogenized system -- the system with its slice -- is written in the user's coordinates, parses
// back, and evaluates as the system with the slice added and never homogenized; and its Jacobian in
// the user's coordinates is square.
BOOST_AUTO_TEST_CASE(the_square_system_of_a_homogenized_systems_witness_set_is_written_in_user_coordinates)
{
    using namespace bertini;
    ScopedDefaultPrecision const at_thirty_digits(30);
    auto x = node::Variable::Make("x");
    auto y = node::Variable::Make("y");
    auto z = node::Variable::Make("z");
    VariableGroup const variables{x, y, z};

    // a curve in 3-space, which one linear form cuts to points
    System curve;
    curve.AddVariableGroup(variables);
    curve.AddFunction(x*x + y*z - 2*x + 3);
    curve.AddFunction(x*y - z + 1);

    Mat<complex_mp> coefficients(1, 4);
    coefficients << complex_mp("0.83", "0.21"), complex_mp("-1.37", "0.64"), complex_mp("0.45", "-0.92"), complex_mp("-0.58", "1.13");
    auto const slice = Slice::FromCoefficients(variables, coefficients);

    System square = curve;
    square.Homogenize();
    square.AddSlice(slice);

    std::string text;
    BOOST_REQUIRE_NO_THROW(text = classic::SystemToClassic(square));
    BOOST_CHECK(text.find("HOM_VAR") == std::string::npos);

    System reparsed;
    BOOST_REQUIRE_NO_THROW(reparsed = System{ text });
    System never_homogenized = curve;
    never_homogenized.AddSlice(slice);
    BOOST_REQUIRE_EQUAL(reparsed.NumVariables(), 3u);
    BOOST_REQUIRE_EQUAL(reparsed.NumTotalFunctions(), 3u);

    Vec<complex_mp> point(3);
    point << complex_mp("0.71", "-0.33"), complex_mp("-1.27", "0.58"), complex_mp("0.46", "0.95");
    Vec<complex_mp> const written = reparsed.Eval(point);
    Vec<complex_mp> const expected = never_homogenized.Eval(point);
    for (Eigen::Index i = 0; i < 3; ++i)
        BOOST_CHECK_LT(static_cast<double>(abs(written(i) - expected(i))), 1e-25);

    auto const jacobian = square.SymbolicJacobian(true);
    BOOST_CHECK_EQUAL(jacobian.rows, 3u);
    BOOST_CHECK_EQUAL(jacobian.cols, 3u);
}

// b2#494.  A multiprecision coefficient was written with the fewest digits that read back to it at
// its own precision.  Read back at a higher precision, that decimal is another number.  The exact
// decimal expansion of a binary number is finite, and is what is written now.
// #490: a decimal in an input is the number it says, as Bertini 1 reads it, at every precision.
BOOST_AUTO_TEST_CASE(a_decimal_numeral_is_the_exact_rational_it_names)
{
    using bertini::node::Rational;
    using bertini::mpq_rational;
    BOOST_CHECK(Rational::ExactDecimal("0.37") == mpq_rational(37, 100));
    BOOST_CHECK(Rational::ExactDecimal("0.375") == mpq_rational(3, 8));          // a leading zero is not octal
    BOOST_CHECK(Rational::ExactDecimal("-1.5E+2") == mpq_rational(-150));
    BOOST_CHECK(Rational::ExactDecimal("2e-3") == mpq_rational(1, 500));
    BOOST_CHECK(Rational::ExactDecimal(".5") == mpq_rational(1, 2));
    BOOST_CHECK(Rational::ExactDecimal("7.") == mpq_rational(7));
    BOOST_CHECK(Rational::ExactDecimal("000") == mpq_rational(0));
    BOOST_CHECK(Rational::ExactDecimal("0.1000000000000000055511151231257827021181583404541015625")
                == mpq_rational(1, 10) + mpq_rational(1, boost::multiprecision::pow(bertini::mpz_int(2), 55) * 5));
    for (std::string const bad : {"", "-", ".", "1e", "1e+", "1.2.3", "1x", "e5", "0x10"})
        BOOST_CHECK_THROW(Rational::ExactDecimal(bad), bertini::ParseError);
    // an exponent beyond the limit is refused at once, not computed
    BOOST_CHECK(Rational::ExactDecimal("1e-10000") == mpq_rational(1, boost::multiprecision::pow(bertini::mpz_int(10), 10000)));
    BOOST_CHECK_THROW(Rational::ExactDecimal("1e10001"), bertini::ParseError);
    BOOST_CHECK_THROW(Rational::ExactDecimal("1e-999999999999999999999"), bertini::ParseError);
}

BOOST_AUTO_TEST_CASE(a_parsed_decimal_is_exact_whatever_the_precision_of_the_moment)
{
    using namespace bertini;
    auto const precision_before = DefaultPrecision();
    DefaultPrecision(16);
    System sys("function f; variable_group x; f = 0.37*x - 08 + 2e-3;");
    DefaultPrecision(300);
    Vec<complex_mp> x(1);
    x << complex_mp(1);
    // 37/100 - 8 + 1/500 = -3814/500, exactly, read at 16 digits and evaluated at 300
    complex_mp const value = sys.Eval(x)(0);
    real_mp const exact = real_mp(-3814) / 500;
    BOOST_CHECK(abs(value - complex_mp(exact)) < real_mp("1e-295"));
    DefaultPrecision(precision_before);
}


BOOST_AUTO_TEST_CASE(coefficients_are_written_exactly_and_read_back_exactly_at_a_higher_precision)
{
    using namespace bertini;
    auto const precision_before = DefaultPrecision();

    for (unsigned const digits : {16u, 30u, 50u})
    {
        DefaultPrecision(digits);
        auto x = node::Variable::Make("x");
        System sys;
        sys.AddVariableGroup(VariableGroup{x});
        sys.AddFunction(node::Complex::Make(real_mp(1)/3) * x
                        - node::Complex::Make(sqrt(real_mp(2)), real_mp(-5)/7));
        sys.AddFunction(node::Complex::Make(real_mp(1)/3 * pow(real_mp(10), -40)) * x*x
                        + node::Complex::Make(real_mp(7)/3 * pow(real_mp(10), 40)));
        std::string const text = classic::SystemToClassic(sys);

        // Each number in a system, written exactly, in sorted order.  Exact decimals name their
        // values, so equal lists are equal numbers.  (Whole texts are not compared: the order of
        // the factors in im*I depends on the precision the number was read at.)
        auto numbers = [](System const& s){
            std::string const written = classic::SystemToClassic(s);
            std::regex const number(R"([0-9]+(\.[0-9]*)?(e[-+]?[0-9]+)?)");
            std::vector<std::string> out;
            for (std::sregex_iterator it(written.begin(), written.end(), number), end; it != end; ++it)
                out.push_back(it->str());
            std::sort(out.begin(), out.end());
            return out;
        };

        // the numbers of a system read at the coefficients' own precision ...
        auto const reference = numbers(System{ text });
        BOOST_REQUIRE(!reference.empty());

        // ... and of one read at a higher precision: the same
        for (unsigned const higher : {digits + 1, 2*digits, 100u})
        {
            DefaultPrecision(higher);
            BOOST_TEST_CONTEXT("written at " << digits << " digits, read at " << higher)
            {
                auto const got = numbers(System{ text });
                BOOST_CHECK_EQUAL_COLLECTIONS(got.begin(), got.end(), reference.begin(), reference.end());
            }
        }
    }

    DefaultPrecision(precision_before);
}

// An exponent may carry a plus sign, as Boost and C write large numbers: 1.5e+3 is 1.5e3.  The
// grammar took only a minus, so text holding a large coefficient written with str(0) did not parse.
BOOST_AUTO_TEST_CASE(an_exponent_with_a_plus_sign_parses)
{
    bertini::System with_plus{ "variable_group x;\nfunction f;\nf = x - 1.5e+3 + 2.25E+2*x^2;\n" };
    bertini::System without{ "variable_group x;\nfunction f;\nf = x - 1.5e3 + 2.25e2*x^2;\n" };
    auto const a = EvalAtAPoint(with_plus);
    auto const b = EvalAtAPoint(without);
    BOOST_REQUIRE_EQUAL(a.size(), b.size());
    BOOST_CHECK_EQUAL(a(0), b(0));
}

// b2#545.  A parse error was printed to standard error and raised with the same text, so a caller
// that caught it, to try another reading or to say what it had been doing, still had the message
// on its terminal, once per attempt.  The exception is the only report.
BOOST_AUTO_TEST_CASE(a_parse_error_is_raised_and_not_printed)
{
    std::ostringstream captured;
    auto* const original = std::cerr.rdbuf(captured.rdbuf());

    // what was raised, said in full when the check fails (on macOS CI it once failed with no clue)
    std::string raised = "nothing was raised";
    try
    {
        bertini::System{ "variable_group x;\nfunction f;\nf = x - undeclared;\n" };
    }
    catch (bertini::ParseError const& e)
    {
        raised = std::string("a bertini::ParseError: ") + e.what();
    }
    catch (std::exception const& e)
    {
        raised = std::string("not a bertini::ParseError but a ") + typeid(e).name() + ": " + e.what();
    }
    std::cerr.rdbuf(original);

    BOOST_CHECK_MESSAGE(raised.find("ParseError: [") != std::string::npos && raised.find("parse error") != std::string::npos, raised);
    BOOST_CHECK_EQUAL(captured.str(), "");
}

BOOST_AUTO_TEST_CASE(a_system_with_names_that_begin_with_reserved_words_parses_back_from_its_classic_text)
{
    using namespace bertini;
    auto ex = node::Variable::Make("ex");
    auto iy = node::Variable::Make("Iy");
    auto pix = node::Variable::Make("pix");
    auto pivot = node::NamedExpression::Make(node::Rational::Make(1, 2, 0, 1) * ex, "pivot");
    auto energy = node::NamedExpression::Make(ex*iy - pix, "energy");

    System sys;
    sys.AddVariableGroup(VariableGroup{ex, iy, pix});
    sys.AddFunction(pivot * iy - 1);
    sys.AddFunction(energy + ex);
    sys.AddFunction(pix*pix - node::Rational::Make(3, 7, 0, 1));

    std::string const emitted = classic::SystemToClassic(sys);
    System reparsed;
    BOOST_REQUIRE_NO_THROW(reparsed = System{ emitted });
    BOOST_CHECK(reparsed.VariableNameSet() == sys.VariableNameSet());

    auto const a = EvalAtAPoint(sys);
    auto const b = EvalAtAPoint(reparsed);
    BOOST_REQUIRE_EQUAL(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i)
        BOOST_CHECK_SMALL(abs(a(i) - b(i)), 1e-14);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace classic_parsing_test_tests
