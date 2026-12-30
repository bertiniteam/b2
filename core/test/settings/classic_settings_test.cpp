//This file is part of Bertini 2.
//
//core/test/settings/classic_settings_test.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//core/test/settings/classic_settings_test.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with core/test/settings/classic_settings_test.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2026 by Bertini2 developers
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

// The classic settings: one table of names per config, which the parsers, the writers and the
// check of a CONFIG section's names all read (#613, #680).

#include <boost/test/unit_test.hpp>

#include <bertini2/io/classic_settings.hpp>
#include <bertini2/io/parsing/settings_parsers.hpp>
#include <bertini2/blackbox/global_configs.hpp>

#include <sstream>

namespace classic_settings_test_tests {

using namespace bertini;
using bertini::classic::ClassicNames;
using bertini::classic::ToClassic;
using bertini::classic::ClassicSettingsIn;
using bertini::parsing::classic::FillConfigStruct;

template<typename T, typename List> struct Contains;
template<typename T, typename... Ts> struct Contains<T, bertini::detail::TypeList<Ts...>>
    : std::integral_constant<bool, (std::is_same<T, Ts>::value || ...)> {};

template<typename... Ts>
constexpr bool AllIn(bertini::detail::TypeList<Ts...>)
{
    return (Contains<Ts, classic::ClassicSettingTypes>::value && ...);
}

// Every config the command reads, and the tracker's own, has a table of names: a name that a
// parser reads and no table has would be refused as unknown.
static_assert(AllIn(blackbox::config::Configs::All<complex_dbl>::type{}),
              "a config the bertini2 command parses has no ClassicNames table");
static_assert(Contains<tracking::TrackerConfig, classic::ClassicSettingTypes>::value,
              "the tracker's own config has no ClassicNames table");


std::vector<std::string> Lines(std::string const& text)
{
    std::vector<std::string> lines;
    std::istringstream in(text);
    for (std::string line; std::getline(in, line); )
        lines.push_back(line);
    return lines;
}

std::set<std::string> NamesWritten(std::string const& text)
{
    std::set<std::string> names;
    for (auto const& s : ClassicSettingsIn(text))
        names.insert(s.name);
    return names;
}

/**
Write a config whose every classic setting differs from its default, read the text back, and
write that: the two texts must be the same, line by line, and every line must differ from the
default's.  So every setting written is read back by its parser to the value it had, and the
writer writes every name of its table (but those listed in `not_written`).
*/
template<typename ConfigT>
void CheckRoundTrip(ConfigT const& changed, std::set<std::string> const& not_written = {})
{
    auto const text = ToClassic(changed);
    auto const back = FillConfigStruct<ConfigT>(text);
    BOOST_CHECK_EQUAL(ToClassic(back), text);

    auto const lines = Lines(text);
    auto const default_lines = Lines(ToClassic(ConfigT{}));
    BOOST_REQUIRE_EQUAL(lines.size(), default_lines.size());
    for (std::size_t i = 0; i < lines.size(); ++i)
        BOOST_CHECK_MESSAGE(lines[i] != default_lines[i],
            "the test's value for '" << lines[i] << "' is the default, so it shows nothing");

    std::set<std::string> table(ClassicNames<ConfigT>::all.begin(), ClassicNames<ConfigT>::all.end());
    for (auto const& name : not_written)
        table.erase(name);
    BOOST_CHECK(NamesWritten(text) == table);
}


BOOST_AUTO_TEST_SUITE(classic_settings)

BOOST_AUTO_TEST_CASE(names_are_lowercase_and_one_setting_has_one_name)
{
    std::size_t listed = 0;
    for (auto const& name : classic::KnownClassicSettingNames())
    {
        BOOST_CHECK_EQUAL(name, classic::detail_names::Lower(name));
        ++listed;
    }
    // odepredictor is in two tables, Predictor's and TrackerConfig's, and is one name
    BOOST_CHECK_EQUAL(listed, 57u);
    BOOST_CHECK_EQUAL(ClassicNames<tracking::TrackerConfig>::predictor,
                      ClassicNames<tracking::Predictor>::predictor);
}

BOOST_AUTO_TEST_CASE(every_config_reads_back_what_it_writes)
{
    tracking::TrackerConfig tracker;
    tracker.predictor = tracking::Predictor::HeunEuler;
    tracker.path_truncation_threshold = 2.5e7;
    CheckRoundTrip(tracker);

    tracking::SteppingConfig stepping;
    stepping.max_step_size = mpq_rational(3, 40);
    stepping.step_size_success_factor = mpq_rational(5, 2);
    stepping.step_size_fail_factor = mpq_rational(3, 10);
    stepping.consecutive_successful_steps_before_stepsize_increase = 7;
    stepping.max_num_steps = 12345;
    CheckRoundTrip(stepping);

    tracking::NewtonConfig newton;
    newton.max_num_newton_iterations = 5;
    CheckRoundTrip(newton);

    tracking::AdaptiveMultiplePrecisionConfig amp;
    amp.linear_solve_error_bound = 7.25;
    amp.jacobian_eval_error_bound = 123.5;
    amp.function_eval_error_bound = 0.0625;
    amp.safety_digits_1 = 3;
    amp.safety_digits_2 = -2;
    amp.maximum_precision = 1024;
    amp.max_num_precision_decreases = 7;
    {
        // An auto bound is not written (ADR-0116), and every bound of the default is auto, so the
        // default writes fewer lines than this one and CheckRoundTrip's line-by-line comparison
        // does not apply.  The coefficient and degree bounds are the system's, never written here.
        using N = ClassicNames<tracking::AdaptiveMultiplePrecisionConfig>;
        auto const text = ToClassic(amp);
        BOOST_CHECK_EQUAL(ToClassic(FillConfigStruct<tracking::AdaptiveMultiplePrecisionConfig>(text)), text);
        std::set<std::string> const always{N::safety_digits_1, N::safety_digits_2, N::maximum_precision,
                                           N::max_num_precision_decreases};
        std::set<std::string> stated = always;
        stated.insert({N::linear_solve_error_bound, N::jacobian_eval_error_bound, N::function_eval_error_bound});
        BOOST_CHECK(NamesWritten(text) == stated);
        BOOST_CHECK(NamesWritten(ToClassic(tracking::AdaptiveMultiplePrecisionConfig{})) == always);
        for (auto const& line : Lines(ToClassic(tracking::AdaptiveMultiplePrecisionConfig{})))
            BOOST_CHECK_MESSAGE(text.find(line) == std::string::npos,
                "the test's value for '" << line << "' is the default, so it shows nothing");
    }

    endgame::SecurityConfig security;
    security.level = 1;
    security.max_norm = 1e6;
    CheckRoundTrip(security);

    endgame::EndgameConfig eg;
    eg.sample_factor = mpq_rational(3, 8);
    eg.num_sample_points = 4;
    eg.min_track_time = 1e-90;
    eg.final_tolerance = 1e-13;
    eg.cycle_cutoff_time = 1e-9;
    CheckRoundTrip(eg);

    endgame::PowerSeriesConfig power;
    power.max_cycle_number = 9;
    CheckRoundTrip(power);

    endgame::CauchyConfig cauchy;
    cauchy.ratio_cutoff_time = 1e-12;
    CheckRoundTrip(cauchy);

    endgame::TrackBackConfig track_back;
    track_back.min_cycle = 5;
    track_back.junk_removal_test = false;
    track_back.max_depth_LDT = 4;
    CheckRoundTrip(track_back);

    algorithm::TolerancesConfig tolerances;
    tolerances.newton_before_endgame = 1e-6;
    tolerances.newton_during_endgame = 1e-8;
    CheckRoundTrip(tolerances);

    algorithm::ZeroDimConfig zero_dim;
    zero_dim.initial_precision = 50;
    zero_dim.max_num_crossed_path_resolve_attempts = 4;
    zero_dim.start_time = mpq_rational(2);
    zero_dim.endgame_boundary = mpq_rational(1, 20);
    zero_dim.target_time = mpq_rational(1, 1000);
    zero_dim.path_variable_name = "s";
    zero_dim.endgame = algorithm::Endgame::Cauchy;
    CheckRoundTrip(zero_dim);

    algorithm::MidPathConfig midpath;
    midpath.same_point_tolerance = 1e-4;
    CheckRoundTrip(midpath);

    algorithm::AutoRetrackConfig retrack;
    retrack.midpath_decrease_tolerance_factor = 0.25;
    CheckRoundTrip(retrack);

    algorithm::SharpeningConfig sharpening;
    sharpening.sharpendigits = 20;
    sharpening.function_residual_tolerance = 1e-9;
    sharpening.ratio_tolerance = 0.95;
    CheckRoundTrip(sharpening);

    algorithm::RegenerationConfig regeneration;
    regeneration.remove_infinite_endpoints = false;
    regeneration.slice_newton_before_endgame = 1e-6;
    regeneration.slice_newton_during_endgame = 1e-7;
    regeneration.slice_final_tolerance = 1e-12;
    regeneration.higher_dimension_check = false;
    regeneration.start_level = 2;
    CheckRoundTrip(regeneration);

    algorithm::PostProcessingConfig post;
    post.real_threshold = 1e-7;
    post.endpoint_finite_threshold = 1e6;
    post.same_point_tolerance_multiplier = 100;
    post.condition_number_threshold = 1e9;
    CheckRoundTrip(post);

    algorithm::RandomConfig random;
    random.random_seed = 987654321ul;
    CheckRoundTrip(random);
}

BOOST_AUTO_TEST_CASE(bertini_1s_precision_is_in_bits_and_b2s_in_digits)
{
    using classic::BitsForDigits;
    using classic::DigitsForBits;
    BOOST_CHECK_EQUAL(BitsForDigits(0), 0u);
    BOOST_CHECK_EQUAL(BitsForDigits(1), 4u);       // 2^4 = 16 >= 10
    BOOST_CHECK_EQUAL(BitsForDigits(16), 54u);
    BOOST_CHECK_EQUAL(BitsForDigits(30), 100u);
    BOOST_CHECK_EQUAL(BitsForDigits(60), 200u);
    BOOST_CHECK_EQUAL(DigitsForBits(0), 0u);
    BOOST_CHECK_EQUAL(DigitsForBits(96), 29u);     // Bertini 1's default: 28 digits are only 94 bits
    BOOST_CHECK_EQUAL(DigitsForBits(64), 19u);     // 19 digits are 64 bits
    for (unsigned d = 0; d <= 2000; ++d)
        BOOST_REQUIRE_EQUAL(DigitsForBits(BitsForDigits(d)), d);
    for (unsigned b = 1; b <= 6000; ++b)
    {
        BOOST_REQUIRE_GE(BitsForDigits(DigitsForBits(b)), b);                 // never lowered
        BOOST_REQUIRE_LT(BitsForDigits(DigitsForBits(b) - 1), b);             // by as little as can be
    }
}

BOOST_AUTO_TEST_CASE(the_fixed_precision_is_written_in_bits_and_read_back_in_digits)
{
    tracking::FixedPrecisionConfig fixed;
    BOOST_CHECK_EQUAL(ToClassic(fixed), "");       // unset: the tracker's own
    fixed.precision = 30;
    BOOST_CHECK_EQUAL(ToClassic(fixed), "precision: 100;\n");
    BOOST_CHECK_EQUAL(FillConfigStruct<tracking::FixedPrecisionConfig>("Precision: 100;").precision, 30u);
    BOOST_CHECK_EQUAL(FillConfigStruct<tracking::FixedPrecisionConfig>("mptype: 1;\nprecision: 96;\n").precision, 29u);
    BOOST_CHECK_EQUAL(FillConfigStruct<tracking::FixedPrecisionConfig>("mptype: 1;").precision, 0u);
    BOOST_CHECK(ClassicSettingsIn("MPType: 1; Precision: 96;").size() == 2);
}

BOOST_AUTO_TEST_CASE(the_choices_read_back_what_they_write)
{
    using algorithm::classic::AlgoChoice;
    for (auto c : {AlgoChoice::EvalFunctions, AlgoChoice::ZeroDim, AlgoChoice::NID, AlgoChoice::IsosingularStab})
        BOOST_CHECK(FillConfigStruct<AlgoChoice>(ToClassic(c)) == c);

    using tracking::PrecisionType;
    for (auto p : {PrecisionType::Fixed, PrecisionType::FixedMultiple, PrecisionType::Adaptive})
        BOOST_CHECK(FillConfigStruct<PrecisionType>(ToClassic(p)) == p);
}

BOOST_AUTO_TEST_CASE(each_predictor_number_is_bertini_1s_and_reads_back)
{
    // Bertini 1's numbering: 3 is Heun with Euler for the error estimate, not Heun again.
    using P = tracking::Predictor;
    std::vector<std::pair<int, P>> const numbering{
        {-1, P::Constant}, {0, P::Euler}, {1, P::Heun}, {2, P::RK4}, {3, P::HeunEuler},
        {4, P::RKNorsett34}, {5, P::RKF45}, {6, P::RKCashKarp45}, {7, P::RKDormandPrince56},
        {8, P::RKVerner67}};
    for (auto const& [number, predictor] : numbering)
    {
        auto const text = "odepredictor: " + std::to_string(number) + ";";
        BOOST_CHECK(FillConfigStruct<P>(text) == predictor);
        BOOST_CHECK(FillConfigStruct<tracking::TrackerConfig>(text).predictor == predictor);
        BOOST_CHECK_EQUAL(classic::PredictorToClassic(predictor), number);
    }
}

BOOST_AUTO_TEST_CASE(each_endgame_number_reads_back_and_0_is_the_endgame_off)
{
    // Bertini 1's numbering: 1 power series, 2 Cauchy; 0, the endgame off, is b2's own.
    using E = algorithm::Endgame;
    std::vector<std::pair<int, E>> const numbering{{1, E::PowerSeries}, {2, E::Cauchy}, {0, E::None}};
    for (auto const& [number, endgame] : numbering)
    {
        auto const text = "endgamenum: " + std::to_string(number) + ";";
        BOOST_CHECK(FillConfigStruct<algorithm::ZeroDimConfig>(text).endgame == endgame);

        algorithm::ZeroDimConfig zero_dim;
        zero_dim.endgame = endgame;
        auto const lines = Lines(ToClassic(zero_dim));
        BOOST_CHECK_MESSAGE(std::count(lines.begin(), lines.end(), text) == 1,
                            "the classic text of the endgame does not have the line '" << text << "':\n" << ToClassic(zero_dim));
    }
    BOOST_CHECK_EQUAL(classic::ClassicEndgameNumbers.size(), numbering.size());   // every endgame has a number
}

BOOST_AUTO_TEST_CASE(numbers_are_written_as_text_that_reads_back_to_them)
{
    using W = classic::ClassicSettingsWriter;
    BOOST_CHECK_EQUAL(W::Shortest(0.1), "0.1");
    BOOST_CHECK_EQUAL(W::Shortest(1e-5), "1e-5");
    BOOST_CHECK_EQUAL(W::Shortest(1e6), "1000000");
    BOOST_CHECK_EQUAL(W::Shortest(10), "10");
    BOOST_CHECK_EQUAL(W::Shortest(1e-4), "0.0001");
    BOOST_CHECK_EQUAL(W::Shortest(1e16), "1e16");
    BOOST_CHECK_EQUAL(W::Shortest(123.5), "123.5");
    BOOST_CHECK_EQUAL(W::Shortest(0), "0");
    BOOST_CHECK_EQUAL(W::Shortest(-2.5e-300), "-2.5e-300");
    BOOST_CHECK_EQUAL(W::Shortest(1e100), "1e100");
    BOOST_CHECK_EQUAL(W::Shortest(2.0/3.0), "0.6666666666666666");

    std::string text;
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(1, 10), text));        BOOST_CHECK_EQUAL(text, "0.1");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(1, 100000), text));    BOOST_CHECK_EQUAL(text, "1e-5");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(3, 4000), text));      BOOST_CHECK_EQUAL(text, "0.00075");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(3, 40000), text));     BOOST_CHECK_EQUAL(text, "7.5e-5");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(1, 100000000000), text)); BOOST_CHECK_EQUAL(text, "1e-11");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(-3, 8), text));        BOOST_CHECK_EQUAL(text, "-0.375");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(5, 2), text));         BOOST_CHECK_EQUAL(text, "2.5");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(0), text));            BOOST_CHECK_EQUAL(text, "0");
    BOOST_CHECK(W::FiniteDecimal(mpq_rational(120), text));          BOOST_CHECK_EQUAL(text, "120");
    BOOST_CHECK(!W::FiniteDecimal(mpq_rational(1, 3), text));

    BOOST_CHECK_EQUAL(W::FortyDigits(mpq_rational(1, 3)), "3.333333333333333333333333333333333333333e-1");
    BOOST_CHECK_EQUAL(W::FortyDigits(mpq_rational(2, 3)), "6.666666666666666666666666666666666666667e-1");
    BOOST_CHECK_EQUAL(W::FortyDigits(mpq_rational(-100, 7)), "-1.428571428571428571428571428571428571429e1");
}

BOOST_AUTO_TEST_CASE(a_rational_with_no_finite_decimal_is_written_to_forty_digits_and_says_so)
{
    tracking::SteppingConfig stepping;
    stepping.max_step_size = mpq_rational(1, 3);
    auto const text = ToClassic(stepping);
    BOOST_CHECK(text.find("maxstepsize: 3.333333333333333333333333333333333333333e-1;  % 1/3 exactly") != std::string::npos);

    auto const back = FillConfigStruct<tracking::SteppingConfig>(text).max_step_size;
    BOOST_CHECK(back != mpq_rational(1, 3));
    BOOST_CHECK(abs(back - mpq_rational(1, 3)) < mpq_rational(1, boost::multiprecision::pow(mpz_int(10), 40)));
}


BOOST_AUTO_TEST_CASE(the_settings_a_section_gives_are_read_without_regard_to_case)
{
    auto const settings = ClassicSettingsIn(
        "% a comment, with a name: in it;\n"
        "TrackType: 0;\n  MaxStepSize :0.05 ; % a comment after\n\nODEPredictor: 3;\n");
    BOOST_REQUIRE_EQUAL(settings.size(), 3u);
    BOOST_CHECK_EQUAL(settings[0].name, "tracktype");
    BOOST_CHECK_EQUAL(settings[1].name, "maxstepsize");
    BOOST_CHECK_EQUAL(settings[1].value, "0.05");
    BOOST_CHECK_EQUAL(settings[2].name, "odepredictor");
    BOOST_CHECK(ClassicSettingsIn("").empty());
    BOOST_CHECK(ClassicSettingsIn("  \n % nothing but a comment\n").empty());
}

std::string Refusal(std::string const& config)
{
    try
    {
        ClassicSettingsIn(config);
    }
    catch (ParseError const& e)
    {
        return e.what();
    }
    BOOST_ERROR("no refusal of: " << config);
    return {};
}

BOOST_AUTO_TEST_CASE(a_name_bertini_2_does_not_know_is_refused_and_named)
{
    // #680: the issue's example
    auto const message = Refusal("ParameterHomotopy: 1;\nNoSuchSettingAtAll: 7;\nrandomseed: 5;\n");
    BOOST_CHECK(message.find("2 settings that cannot be used") != std::string::npos);
    BOOST_CHECK(message.find("'NoSuchSettingAtAll' is not a setting Bertini 2 knows.") != std::string::npos);
    BOOST_CHECK(message.find("'ParameterHomotopy' is not a setting Bertini 2 knows.  The bertini2 command does not run parameter homotopies") != std::string::npos);
    BOOST_CHECK(message.find("randomseed") == std::string::npos);

    BOOST_CHECK(Refusal("UserHomotopy: 1;").find("does not run a homotopy of your own") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(a_misspelled_name_is_refused_with_the_names_close_to_it)
{
    BOOST_CHECK(Refusal("MaxStepSise: 0.1;").find("Did you mean 'maxstepsize'?") != std::string::npos);
    BOOST_CHECK(Refusal("tracktolbeforeg: 1e-6;").find("Did you mean 'tracktolbeforeeg'?") != std::string::npos);
    BOOST_CHECK(Refusal("finaltoll: 1e-11;").find("Did you mean 'finaltol'?") != std::string::npos);
    BOOST_CHECK(Refusal("slicetolbeforeg: 1e-6;").find("Did you mean 'slicetolbeforeeg'?") != std::string::npos);
    BOOST_CHECK(Refusal("AMPSafetyDigits: 2;").find("Did you mean one of 'ampsafetydigits1', 'ampsafetydigits2'?") != std::string::npos);
    BOOST_CHECK(Refusal("NoSuchSettingAtAll: 7;").find("Did you mean") == std::string::npos);
}

BOOST_AUTO_TEST_CASE(text_that_is_not_a_setting_is_refused)
{
    BOOST_CHECK(Refusal("tracktype 0;").find("'tracktype 0' is not a setting: a setting is written `name: value;`.") != std::string::npos);
    // the parsers read a setting up to its ';', so one without it would vanish
    BOOST_CHECK(Refusal("tracktype: 0;\nmaxstepsize: 0.05").find("'maxstepsize: 0.05' does not end with ';'") != std::string::npos);
}

// A section's adaptive-precision settings replace the solver's, and the rest stay as the solver has
// them.  phi and psi are worked out from the coefficient and degree bounds, so a section that gives
// either bound makes them auto again (ADR-0116), unless it gives them too.
BOOST_AUTO_TEST_CASE(given_adaptive_precision_settings_replace_the_solvers)
{
    using AMP = tracking::AdaptiveMultiplePrecisionConfig;
    AMP solvers;
    solvers.coefficient_bound = 10;
    solvers.degree_bound = 3;
    solvers.SetErrorBoundsFromDegreeAndCoefficient();
    solvers.linear_solve_error_bound = 4;

    // nothing given: nothing changes
    {
        AMP a = solvers;
        classic::PutGivenSettings(a, FillConfigStruct<AMP>(""), {});
        BOOST_CHECK_EQUAL(ToClassic(a), ToClassic(solvers));
        BOOST_CHECK_EQUAL(a.coefficient_bound.StatedValue(), 10);
        BOOST_CHECK_EQUAL(a.jacobian_eval_error_bound.StatedValue(), 3 * 2 * 10);
    }
    // a bound given: phi and psi become auto, to follow it
    {
        std::string const config = "degreebound: 7; ampmaxprec: 500;";
        AMP a = solvers;
        classic::PutGivenSettings(a, FillConfigStruct<AMP>(config), ClassicSettingsIn(config));
        BOOST_CHECK_EQUAL(a.degree_bound.StatedValue(), 7);
        BOOST_CHECK_EQUAL(a.coefficient_bound.StatedValue(), 10);
        BOOST_CHECK(a.jacobian_eval_error_bound.IsAuto());
        BOOST_CHECK(a.function_eval_error_bound.IsAuto());
        BOOST_CHECK_EQUAL(a.linear_solve_error_bound.StatedValue(), 4);
        BOOST_CHECK_EQUAL(a.maximum_precision, 500u);
        BOOST_CHECK_EQUAL(a.safety_digits_1, solvers.safety_digits_1);
    }
    // a bound and phi given: phi as given, psi auto
    {
        std::string const config = "coefficientbound: 2; phi: 9.5; AMPSafetyDigits2: 4;";
        AMP a = solvers;
        classic::PutGivenSettings(a, FillConfigStruct<AMP>(config), ClassicSettingsIn(config));
        BOOST_CHECK_EQUAL(a.jacobian_eval_error_bound.StatedValue(), 9.5);
        BOOST_CHECK(a.function_eval_error_bound.IsAuto());
        BOOST_CHECK_EQUAL(a.safety_digits_2, 4);
    }
    // a solver whose bounds are all auto keeps them so, but those a section gives
    {
        std::string const config = "epsilon: 12;";
        AMP a;
        classic::PutGivenSettings(a, FillConfigStruct<AMP>(config), ClassicSettingsIn(config));
        BOOST_CHECK_EQUAL(a.linear_solve_error_bound.StatedValue(), 12);
        BOOST_CHECK(a.coefficient_bound.IsAuto());
        BOOST_CHECK(a.degree_bound.IsAuto());
        BOOST_CHECK(a.jacobian_eval_error_bound.IsAuto());
        BOOST_CHECK(a.function_eval_error_bound.IsAuto());
    }
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace classic_settings_test_tests
