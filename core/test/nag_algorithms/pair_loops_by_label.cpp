//This file is part of Bertini 2.
//
//test/nag_algorithms/pair_loops_by_label.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//test/nag_algorithms/pair_loops_by_label.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with test/nag_algorithms/pair_loops_by_label.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) 2015 - 2027 by Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file test/nag_algorithms/pair_loops_by_label.cpp  Tests that the midpath check and the grouping of
same points, which walk only the pairs of one label, return what the double loop over every pair that
skips the pairs of different labels returned, element for element.
*/

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

// This file's helpers and tests, in a namespace of their own so that test files can share a
// translation unit (unity batches, ADR-0106).
namespace pair_loops_by_label_tests {

using bertini::complex_dbl;
using bertini::Vec;
using bertini::NumErrorT;
using bertini::SuccessCode;
using bertini::algorithm::CrossedPath;
using bertini::algorithm::MidpathConfig;
using bertini::algorithm::SolnCont;
using MetadataT = bertini::algorithm::ZeroDimMetaData<complex_dbl>;

// The start points of the paths, with the one function of a start system the check calls.
struct GivenStartPoints
{
    std::vector<Vec<complex_dbl>> points;

    template<typename ComplexT>
    Vec<ComplexT> StartPoint(unsigned long long index) const
    {
        return points[index].template cast<ComplexT>();
    }
};


// The midpath check as it was before it gathered the paths by homotopy: every pair is walked, and a pair
// along different homotopies is skipped when it is reached.
template<typename ComplexT, typename StartSystemT>
std::vector<CrossedPath> MidpathCheckWalkingEveryPair(SolnCont<Vec<ComplexT>> const& boundary_points,
                                                      SolnCont<bertini::algorithm::ZeroDimMetaData<ComplexT>> const& metadata,
                                                      StartSystemT const& start_system,
                                                      MidpathConfig const& settings,
                                                      std::vector<std::size_t> const& homotopy_of_path)
{
    using PathIndT = CrossedPath::PathIndT;
    auto const& same_point_tolerance = settings.same_point_tolerance;
    auto const took_part = [&metadata](PathIndT ii)
    {
        return metadata[ii].pre_endgame.success_code == SuccessCode::Success;
    };

    std::vector<CrossedPath> crossed_paths;
    const bertini::algorithm::PointsInDouble in_double(boundary_points.size(), [&boundary_points, &took_part](std::size_t ii)
        { return took_part(ii) ? &boundary_points[ii] : nullptr; });

    for (PathIndT ii = 0; ii < boundary_points.size(); ++ii)
    {
        if (!took_part(ii))
            continue;
        const Vec<ComplexT>& solution_ii = boundary_points[ii];
        const auto start_ii = start_system.template StartPoint<ComplexT>(ii);
        const auto norm_ii = solution_ii.template lpNorm<Eigen::Infinity>();
        const double screen_threshold = static_cast<double>(same_point_tolerance) * in_double.Norm(ii);
        for (PathIndT jj = ii+1; jj < boundary_points.size(); ++jj)
        {
            if (!took_part(jj))
                continue;
            if (!homotopy_of_path.empty() && homotopy_of_path[ii] != homotopy_of_path[jj])
                continue;
            if (in_double.CertainlyFartherThan(ii, jj, screen_threshold))
                continue;
            const Vec<ComplexT> diff_sol = boundary_points[ii] - boundary_points[jj];
            if ((diff_sol.template lpNorm<Eigen::Infinity>()/norm_ii) < same_point_tolerance)
            {
                bool i_already_stored = false;
                bool j_already_stored = false;
                const auto start_jj = start_system.template StartPoint<ComplexT>(jj);
                auto diff_start = start_ii - start_jj;
                bool same_start = (diff_start.template lpNorm<Eigen::Infinity>()
                                   <= same_point_tolerance * start_ii.template lpNorm<Eigen::Infinity>());
                for (auto& v : crossed_paths)
                {
                    if (v.Index() == ii)
                    {
                        i_already_stored = true;
                        v.NoteCrossing(same_start);
                    }
                    if (v.Index() == jj)
                    {
                        j_already_stored = true;
                        v.NoteCrossing(same_start);
                    }
                }
                if (!i_already_stored)
                    crossed_paths.push_back(CrossedPath(ii, same_start));
                if (!j_already_stored)
                    crossed_paths.push_back(CrossedPath(jj, same_start));
            }
        }
    }
    return crossed_paths;
}


// The grouping of same points as it was before it gathered the points by set.
template<typename ComplexT>
std::vector<std::size_t> GroupingWalkingEveryPair(std::vector<Vec<ComplexT>> const& points,
                                                  std::vector<char> const& eligible,
                                                  NumErrorT tol,
                                                  std::vector<std::size_t> const& set_of_point)
{
    std::vector<std::size_t> parent(points.size());
    for (std::size_t ii = 0; ii < parent.size(); ++ii)
        parent[ii] = ii;

    std::vector<NumErrorT> scale(points.size(), 1);
    for (std::size_t ii = 0; ii < points.size(); ++ii)
        if (eligible[ii])
            scale[ii] = std::max(NumErrorT(1), static_cast<NumErrorT>(points[ii].template lpNorm<Eigen::Infinity>()));

    auto find_root = [&parent](std::size_t ii)
    {
        while (parent[ii] != ii)
            ii = parent[ii] = parent[parent[ii]];
        return ii;
    };

    const bertini::algorithm::PointsInDouble in_double(points.size(), [&points, &eligible](std::size_t ii)
        { return eligible[ii] ? &points[ii] : nullptr; });

    for (std::size_t ii = 0; ii < points.size(); ++ii)
    {
        if (!eligible[ii]) continue;
        for (std::size_t jj = ii+1; jj < points.size(); ++jj)
        {
            if (!eligible[jj]) continue;
            if (!set_of_point.empty() && set_of_point[ii] != set_of_point[jj]) continue;
            if (in_double.CertainlyFartherThan(ii, jj, static_cast<double>(tol * std::max(scale[ii], scale[jj]))))
                continue;
            if (static_cast<NumErrorT>((points[ii] - points[jj]).template lpNorm<Eigen::Infinity>())
                    < tol * std::max(scale[ii], scale[jj]))
            {
                auto const a = find_root(ii);
                auto const b = find_root(jj);
                parent[std::max(a,b)] = std::min(a,b);
            }
        }
    }

    for (std::size_t ii = 0; ii < parent.size(); ++ii)
        parent[ii] = find_root(ii);
    return parent;
}


// Points in the plane C^2 made to be compared at a relative tolerance: clusters of points much closer
// than the tolerance, chains in which each point is near the next and the ends are not near each
// other, exact duplicates of earlier points, and lone points.  Shuffled, so the members of a cluster
// are scattered among the indices.
std::vector<Vec<complex_dbl>> PointsWithClustersChainsAndDuplicates(std::mt19937_64& generator,
                                                                    std::size_t count, double tolerance)
{
    std::uniform_real_distribution<double> coordinate(-1, 1);
    std::uniform_int_distribution<int> kind(0, 3);
    auto random_point = [&]()
    {
        Vec<complex_dbl> point(2);
        point << complex_dbl(coordinate(generator), coordinate(generator)),
                 complex_dbl(coordinate(generator), coordinate(generator));
        return point;
    };

    std::vector<Vec<complex_dbl>> points;
    while (points.size() < count)
    {
        switch (kind(generator))
        {
            case 0: // a cluster of three, each within a hundredth of the tolerance of its center
            {
                auto const center = random_point();
                for (int member = 0; member < 3; ++member)
                    points.push_back(center + random_point() * (tolerance / 100));
                break;
            }
            case 1: // a chain of four, each 0.6 of the tolerance from the next along one coordinate
            {
                auto point = random_point();
                auto const size = point.lpNorm<Eigen::Infinity>();
                for (int link = 0; link < 4; ++link)
                {
                    points.push_back(point);
                    point(0) += complex_dbl(0.6 * tolerance * size, 0);
                }
                break;
            }
            case 2: // an exact copy of an earlier point
                if (!points.empty())
                    points.push_back(points[std::uniform_int_distribution<std::size_t>(0, points.size()-1)(generator)]);
                break;
            default:
                points.push_back(random_point());
        }
    }
    points.resize(count);
    std::shuffle(points.begin(), points.end(), generator);
    return points;
}


// Labels drawn from a few values, or from all 64-bit numbers, which only compare.
std::vector<std::size_t> RandomLabels(std::mt19937_64& generator, std::size_t count, std::size_t num_labels)
{
    std::vector<std::uint64_t> values(num_labels);
    for (auto& value : values)
        value = generator();
    std::uniform_int_distribution<std::size_t> which(0, num_labels - 1);
    std::vector<std::size_t> labels(count);
    for (auto& label : labels)
        label = static_cast<std::size_t>(values[which(generator)]);
    return labels;
}


void CheckTheSameCrossedPaths(std::vector<CrossedPath> const& found, std::vector<CrossedPath> const& expected)
{
    BOOST_REQUIRE_EQUAL(found.size(), expected.size());
    for (std::size_t ii = 0; ii < found.size(); ++ii)
    {
        BOOST_CHECK_EQUAL(found[ii].Index(), expected[ii].Index());
        BOOST_CHECK_EQUAL(found[ii].IsToBeTrackedAgain(), expected[ii].IsToBeTrackedAgain());
    }
}


BOOST_AUTO_TEST_SUITE(pair_loops_walk_only_the_pairs_of_one_label)


// The crossed paths, their order and their verdicts are those of the double loop over every pair, for
// labels drawn from a few values and from many, and for no labels.
BOOST_AUTO_TEST_CASE(the_midpath_check_finds_what_walking_every_pair_finds_in_the_same_order)
{
    std::mt19937_64 generator(20270101);
    MidpathConfig settings;
    settings.same_point_tolerance = NumErrorT(1)/NumErrorT(1000000);
    double const tolerance = 1e-6;

    std::size_t total_crossed = 0;
    for (std::size_t num_labels : {1, 3, 7, 40})
    {
        for (int trial = 0; trial < 4; ++trial)
        {
            std::size_t const count = 240;
            auto const points = PointsWithClustersChainsAndDuplicates(generator, count, tolerance);
            SolnCont<Vec<complex_dbl>> boundary(points.begin(), points.end());

            // a tenth of the tracks failed; a third of the paths share a start point with an earlier one
            SolnCont<MetadataT> metadata(count);
            GivenStartPoints starts;
            std::uniform_real_distribution<double> uniform(0, 1);
            for (std::size_t ii = 0; ii < count; ++ii)
            {
                metadata[ii].pre_endgame.success_code = uniform(generator) < 0.1 ? SuccessCode::MinStepSizeReached : SuccessCode::Success;
                if (ii > 0 && uniform(generator) < 1.0/3)
                    starts.points.push_back(starts.points[std::uniform_int_distribution<std::size_t>(0, ii-1)(generator)]);
                else
                {
                    Vec<complex_dbl> start(2);
                    start << complex_dbl(uniform(generator), uniform(generator)), complex_dbl(uniform(generator), uniform(generator));
                    starts.points.push_back(start);
                }
            }

            auto const labels = RandomLabels(generator, count, num_labels);
            auto const expected = MidpathCheckWalkingEveryPair(boundary, metadata, starts, settings, labels);
            CheckTheSameCrossedPaths(bertini::algorithm::PostProcessMidpath(boundary, metadata, starts, settings, labels), expected);
            total_crossed += expected.size();

            auto const expected_with_no_labels = MidpathCheckWalkingEveryPair(boundary, metadata, starts, settings, {});
            CheckTheSameCrossedPaths(bertini::algorithm::PostProcessMidpath(boundary, metadata, starts, settings), expected_with_no_labels);
        }
    }
    // the data must give the check something to find
    BOOST_CHECK_GT(total_crossed, 100u);
}


// The representative of every point is that of the double loop over every pair, for labels drawn from
// a few values and from many, and for no labels.
BOOST_AUTO_TEST_CASE(the_grouping_finds_what_walking_every_pair_finds)
{
    std::mt19937_64 generator(1202);
    NumErrorT const tol = NumErrorT(1)/NumErrorT(1000000);
    double const tolerance = 1e-6;

    std::size_t total_grouped = 0;
    for (std::size_t num_labels : {1, 3, 7, 40})
    {
        for (int trial = 0; trial < 4; ++trial)
        {
            std::size_t const count = 240;
            auto const points = PointsWithClustersChainsAndDuplicates(generator, count, tolerance);
            std::vector<char> eligible(count);
            std::uniform_real_distribution<double> uniform(0, 1);
            for (auto& is_eligible : eligible)
                is_eligible = uniform(generator) < 0.9;

            auto const labels = RandomLabels(generator, count, num_labels);
            auto const expected = GroupingWalkingEveryPair(points, eligible, tol, labels);
            auto const found = bertini::algorithm::GroupSamePoints(points, eligible, tol, labels);
            BOOST_CHECK_EQUAL_COLLECTIONS(found.begin(), found.end(), expected.begin(), expected.end());
            for (std::size_t ii = 0; ii < count; ++ii)
                total_grouped += expected[ii] != ii;

            auto const expected_with_no_labels = GroupingWalkingEveryPair(points, eligible, tol, {});
            auto const found_with_no_labels = bertini::algorithm::GroupSamePoints(points, eligible, tol);
            BOOST_CHECK_EQUAL_COLLECTIONS(found_with_no_labels.begin(), found_with_no_labels.end(),
                                          expected_with_no_labels.begin(), expected_with_no_labels.end());
        }
    }
    BOOST_CHECK_GT(total_grouped, 100u);
}


// A hundred thousand paths at one point, each with its own label: nothing is the same as anything
// else.  Walking every pair would be five billion steps; walking the pairs of one label is none.
BOOST_AUTO_TEST_CASE(paths_each_with_a_label_of_their_own_are_compared_with_nothing)
{
    std::size_t const count = 100000;
    Vec<complex_dbl> point(2);
    point << complex_dbl(0.25, -0.5), complex_dbl(0.75, 0.125);

    std::vector<std::size_t> labels(count);
    for (std::size_t ii = 0; ii < count; ++ii)
        labels[ii] = ii;

    std::vector<Vec<complex_dbl>> points(count, point);
    auto const representatives = bertini::algorithm::GroupSamePoints(points, std::vector<char>(count, 1),
                                                                     NumErrorT(1)/NumErrorT(1000000), labels);
    for (std::size_t ii = 0; ii < count; ++ii)
        BOOST_REQUIRE_EQUAL(representatives[ii], ii);

    SolnCont<Vec<complex_dbl>> boundary(count, point);
    SolnCont<MetadataT> metadata(count);
    GivenStartPoints starts;
    for (std::size_t ii = 0; ii < count; ++ii)
    {
        metadata[ii].pre_endgame.success_code = SuccessCode::Success;
        Vec<complex_dbl> start(2);
        start << complex_dbl(double(ii), 0), complex_dbl(0, 1);
        starts.points.push_back(start);
    }
    BOOST_CHECK(bertini::algorithm::PostProcessMidpath(boundary, metadata, starts, MidpathConfig(), labels).empty());
}


BOOST_AUTO_TEST_SUITE_END()

} // namespace pair_loops_by_label_tests
