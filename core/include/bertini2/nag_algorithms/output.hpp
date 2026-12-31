//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/output.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/output.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/output.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.


/**
\file bertini2/nag_algorithms/output.hpp

\brief Provides some outputting classes for printing results of running algorithms

You can also provide your own, that's the point of these policies.
*/

#pragma once

#include "bertini2/nag_algorithms/zero_dim_solve.hpp"
#include "bertini2/io/generators.hpp"


namespace bertini {
namespace algorithm {
namespace output {

/**
\brief Prints data from algorithms
*/
template <typename AlgoT>
struct Outputter
{ };


template <typename ...T>
struct Classic
{};


/**
\brief Writes a solver's results in the classic Bertini output format.

A collection of static formatting helpers, each writing one section of classic
Bertini output (main data, raw data, solution lists, the systems, per-endpoint
metadata) to a stream.  The solutions and their metadata are read from a solve's result,
and the systems from the solver that made it.  ZeroDimSolver reuses this verbatim via its
HomotopySolver base.
*/
template <typename TrackerT, typename SystemT>
struct Classic <HomotopySolver<TrackerT,SystemT>>
{
    using ZDT = HomotopySolver<TrackerT,SystemT>;  ///< The solver type whose results are formatted.
    using ResultT = ZeroDimResult<typename ZDT::BaseComplexT>;  ///< The type of result that solver returns.
    using PathT = typename ResultT::PathView;                   ///< One path of such a result.
    using MetaDataT = ZeroDimMetaData<typename ZDT::BaseComplexT>;  ///< What is known of one path of such a result.

    /// \brief Write both the main-data and raw-data sections.
    template <typename OutT>
    static
    void All(OutT & out, ZDT const& zd, ResultT const& result)
    {
        out << "\n\n\n MAINDATA \n\n\n";
        MainData(out, zd, result);

        out << "\n\n\n RAWDATA \n\n\n";
        RawData(out, zd, result);
    }


    /// \brief Write the human-readable "main data" section (variables, endpoints, and systems).
    template <typename OutT>
    static
    void MainData(OutT & out, ZDT const& zd, ResultT const& result)
    {
        NumVariables(out, zd);
        Variables(out, zd,"\n\n");

        for (auto const& path : result.Paths())
        {
            // only successful endgames have a final approximation to report
            if (path.Metadata().endgame.success_code != SuccessCode::Success)
                continue;

            EndPointMDFull(path, out);
            EndPoint(path, out, "\n\n");
        }

        out << "\n\n";
        TargetSystem(out,zd,"\n\n");

        StartSystem(out,zd,"\n\n");

        Homotopy(out,zd,"\n\n");
    }

    /// \brief Write the "raw data" section (per-endpoint raw metadata and the target system).
    template <typename OutT>
    static
    void RawData(OutT & out, ZDT const& zd, ResultT const& result)
    {
        NumVariables(out, zd,"\n\n");
        for (auto const& path : result.Paths())
        {
            // only successful endgames have a final approximation to report
            if (path.Metadata().endgame.success_code != SuccessCode::Success)
                continue;
            EndPointMDRaw(path, out, "\n\n");
        }

        out << "\n\n";
        TargetSystem(out,zd,"\n\n");
    }


    // --- Bertini 1.7 machine-readable solution files -------------------------------------
    //
    // These mirror the classic solution-file format so that tooling written against Bertini 1.7
    // reads Bertini 2's output unchanged: the first line is the solution count, then each
    // solution is a block of NumVariables coordinate lines ("re im", scientific), blocks
    // separated by a blank line.  Byte-for-byte equality with Bertini 1 is neither sought nor
    // possible (different implementations and RNG); the contract is *machine-readable* parity.
    // Coordinates are in user (dehomogenized) coordinates, as Bertini 1 reports them.

    // Write a count-led list of solution points (each a Vec): "<count>\n\n" then, per point,
    // the coordinate lines followed by a blank-line separator.
    /// \brief Write a count-led, blank-line-separated list of solution points (Bertini 1.7 format).
    template <typename OutT, typename SolListT>
    static void SolutionList(OutT & out, SolListT const& sols)
    {
        out << sols.size() << "\n\n";
        for (auto const& v : sols)
        {
            generators::Classic::generate(boost::spirit::ostream_iterator(out), v);
            out << "\n";
        }
    }

    /**
    \brief The endpoints, in the user's coordinates and in path order, of the paths that ended at a
    solution and whose metadata \p keeps keeps.

    The list has one point for each path, as Bertini 1's solution files do, so a solution of
    multiplicity m is in it m times.
    */
    template <typename KeepT>
    static SolnCont<Vec<typename ZDT::BaseComplexT>> EndpointsAtSolutions(ResultT const& result, KeepT keeps)
    {
        SolnCont<Vec<typename ZDT::BaseComplexT>> endpoints;
        for (auto const& path : result.Paths())
            if (path.EndedAtASolution() && keeps(path.Metadata()))
                endpoints.push_back(path.Endpoint());
        return endpoints;
    }

    /// \brief Write the finite solutions as a classic solution list: the endpoint of each path that ended at a solution.
    template <typename OutT>
    static void FiniteSolutions(OutT & out, ZDT const&, ResultT const& result)
    {
        SolutionList(out, EndpointsAtSolutions(result, [](MetaDataT const&){ return true; }));
    }

    /// \brief Write the real finite solutions as a classic solution list.
    template <typename OutT>
    static void RealFiniteSolutions(OutT & out, ZDT const&, ResultT const& result)
    {
        SolutionList(out, EndpointsAtSolutions(result, [](MetaDataT const& metadata){ return metadata.endpoint.is_real; }));
    }

    /// \brief Write the nonsingular solutions as a classic solution list.
    template <typename OutT>
    static void NonsingularSolutions(OutT & out, ZDT const&, ResultT const& result)
    {
        SolutionList(out, EndpointsAtSolutions(result, [](MetaDataT const& metadata){ return !metadata.solution.is_singular; }));
    }

    /// \brief Write the singular solutions as a classic solution list.
    template <typename OutT>
    static void SingularSolutions(OutT & out, ZDT const&, ResultT const& result)
    {
        SolutionList(out, EndpointsAtSolutions(result, [](MetaDataT const& metadata){ return metadata.solution.is_singular; }));
    }

    // raw_solutions: every successful endpoint, each preceded by its path number (Bertini 1 lists
    // the raw endpoints before finite/infinite classification, tagged by path).  An endpoint at
    // infinity has no user coordinates, and is left out; main_data has its projective point.
    /// \brief Write every successful raw endpoint that has user coordinates, each tagged by its path number (Bertini 1 order).
    template <typename OutT>
    static void RawSolutions(OutT & out, ZDT const&, ResultT const& result)
    {
        auto const paths = result.Paths();
        auto const is_written = [](PathT const& path)
        {
            return path.Metadata().endgame.success_code == SuccessCode::Success && path.HasEndpoint();
        };

        std::size_t count{0};
        for (auto const& path : paths)
            if (is_written(path))
                ++count;

        out << count << "\n\n";
        for (auto const& path : paths)
        {
            if (!is_written(path))
                continue;
            out << path.Metadata().path_index << "\n";
            generators::Classic::generate(boost::spirit::ostream_iterator(out), path.Endpoint());
            out << "\n";
        }
    }


    /// \brief Write the number of variables in the target system.
    template <typename OutT>
    static
    void NumVariables(OutT & out, ZDT const& zd, std::string const& additional = "\n")
    {
        const auto& sys = zd.TargetSystem();
        out << sys.NumVariables() << additional;
    }


    /// \brief Write the names of the target system's variables, in order.
    template <typename OutT>
    static
    void Variables(OutT & out, ZDT const& zd, std::string const& additional = "\n")
    {
        const auto& sys = zd.TargetSystem();
        const auto& vars = sys.VariableOrdering();
        for (const auto& x : vars)
            out << *x << ' ';
        out << additional;
    }


    /// \brief Write the target system.
    template <typename OutT>
    static
    void TargetSystem(OutT & out, ZDT const& zd, std::string const& additional = "\n")
    {
        out << zd.TargetSystem() << additional;
    }

    /// \brief Write the start system, when the solver has one.  A solver whose solves are each
    /// given their start points has none to write once a solve is over.
    template <typename OutT>
    static
    void StartSystem(OutT & out, ZDT const& zd, std::string const& additional = "\n")
    {
        if (zd.HasStartSystem())
            out << zd.StartSystem() << additional;
    }

    /// \brief Write the homotopy.
    template <typename OutT>
    static
    void Homotopy(OutT & out, ZDT const& zd, std::string const& additional = "\n")
    {
        out << zd.Homotopy() << additional;
    }

    /**
    \brief The cycle number as Bertini 1's output files give it, where the field is always a number.
    \param data A path's metadata.
    \return Its cycle number, or 0 when the endgame estimated none.
    */
    template <typename MetaDataT>
    static
    unsigned CycleNumberField(MetaDataT const& data)
    {
        return data.endgame.cycle_number.value_or(0);
    }

    /// \brief Write one path's endpoint in internal (homogeneous) coordinates.
    template <typename OutT>
    static
    void EndPoint(PathT const& path, OutT & out, std::string const& additional = "")
    {
        generators::Classic::generate(boost::spirit::ostream_iterator(out), path.EndpointInternalCoordinates());
        out << additional;
    }

    /// \brief Write one path's full metadata block (main-data form).
    template <typename OutT>
    static
    void EndPointMDFull(PathT const& path, OutT & out, std::string const& additional = "\n")
    {
        const auto& data = path.Metadata();
        // Bertini 1's main_data gives a path number and then a solution number.  b2 stores every
        // result at its path's index, so the two are the same, and the path index is written twice.
        out << data.path_index << '\n'
            << data.path_index << '\n'
            << data.endgame.condition_number_internal_coords << '\n'
            << data.endgame.function_residual << '\n'
            << data.endgame.newton_residual << '\n';
        generators::Classic::generate(boost::spirit::ostream_iterator(out), data.LatestTimeUsed());
        out << '\n' << data.MaxPrecisionUsed() << '\n';

        generators::Classic::generate(boost::spirit::ostream_iterator(out), data.TimeOfFirstPrecIncrease());
        out << '\n' << data.endgame.accuracy_estimate_internal_coords << '\n'
            << data.endgame.accuracy_estimate_user_coords << '\n'
            << CycleNumberField(data) << '\n'
            << data.solution.multiplicity << '\n'
            << data.pre_endgame.success_code << ' ' << data.endgame.success_code << '\n';
        out << additional;
    }



    /// \brief Write one path's metadata block (raw-data form).
    template <typename OutT>
    static
    void EndPointMDRaw(PathT const& path, OutT & out, std::string const& additional = "\n")
    {
        const auto& pt = path.EndpointInternalCoordinates();
        const auto& data = path.Metadata();
        out << data.path_index << '\n'
            << Precision(pt) << '\n';
        EndPoint(path, out);
        out << data.endgame.function_residual << '\n'
            << data.endgame.condition_number_internal_coords << '\n'
            << data.endgame.newton_residual << '\n';
        generators::Classic::generate(boost::spirit::ostream_iterator(out), data.LatestTimeUsed());
        out << '\n' << data.endgame.accuracy_estimate_internal_coords << '\n';
        generators::Classic::generate(boost::spirit::ostream_iterator(out), data.TimeOfFirstPrecIncrease());
        out << '\n' << CycleNumberField(data) << '\n'
            << data.endgame.success_code << '\n'
            << additional;
    }


};


// ZeroDimSolver is-a HomotopySolver, so it reuses the engine's classic output verbatim: the static
// methods take a HomotopySolver const&, to which a ZeroDimSolver const& binds (public derivation).
template <typename TrackerT, typename SystemT>
struct Classic <ZeroDimSolver<TrackerT,SystemT>> : Classic <HomotopySolver<TrackerT,SystemT>>
{};


/// \brief Extracts the nonsingular (multiplicity-one) solutions from a solve's result.
struct NonsingularSolutions
{

    /// \brief Collect the user-coordinate points of every successful, multiplicity-one solution.
    template<typename ComplexT>
    static
    auto Extract(ZeroDimResult<ComplexT> const& result)
    {
        SampCont<ComplexT> solns;

        for (auto const& path : result.Paths())
        {
            const auto& d = path.Metadata();
            if (d.endgame.success_code == SuccessCode::Success &&
                d.solution.multiplicity==1 &&
                path.HasEndpoint())   // an endpoint at infinity has no user coordinates
            {
                solns.push_back(path.Endpoint());
            }
        }

        return solns;
    }
};


/// \brief Extracts all solutions from a solve's result.
struct AllSolutions
{

    /// \brief Collect every path's endpoint in the user's coordinates, in path order: an empty
    /// point for a path that has none (PathView::HasEndpoint).
    template<typename ComplexT>
    static
    auto Extract(ZeroDimResult<ComplexT> const& result)
    {
        SampCont<ComplexT> solns;

        for (auto const& path : result.Paths())
            solns.push_back(path.HasEndpoint() ? path.Endpoint() : Vec<ComplexT>());

        return solns;
    }
};


} // namespace output
} // namespace algorithm
} // namespace bertini
