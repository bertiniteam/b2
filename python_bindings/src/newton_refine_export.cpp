//This file is part of Bertini 2.
//
//python/newton_refine_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/newton_refine_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/newton_refine_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

#include "newton_refine_export.hpp"

#include "bertini2/nag_algorithms/newton_refine.hpp"
#include "bertini2/records/refinement_recording.hpp"
#include "bertini2/system/system.hpp"

namespace bertini {
namespace python {

namespace {

// (point, code, achieved, iterations, step_norms, precision, function_residual, least_squares, run id): the raw
// material of bertini.NewtonRefineResult.  The time is taken by value (ADR-0001).
template <typename ComplexT>
boost::python::tuple NewtonRefineAndRecord(bertini::System const& sys, Vec<ComplexT> const& start, double tolerance,
                            unsigned max_iterations, ComplexT time, std::string const& directory,
                            std::string const& start_ref)
{
    auto const result = bertini::algorithm::NewtonRefine(sys, start, tolerance, max_iterations, time);
    std::string run;
    if (!directory.empty())
        run = records::RecordRefinement(*records::RecordsDirectory::Shared(directory), sys, start, tolerance,
                                        max_iterations, time, result,
                                        start_ref.empty() ? boost::json::object{}
                                                          : boost::json::parse(start_ref).as_object());
    boost::python::list step_norms;
    for (auto const s : result.step_norms)
        step_norms.append(s);
    return boost::python::make_tuple(result.point, result.code, result.achieved, result.iterations,
                                     step_norms, result.precision, result.function_residual,
                                     result.least_squares, run);
}

} // namespace


void ExportNewtonRefine()
{
    using boost::python::arg;
    char const* const doc =
        "Refine `start` against a system (Newton when square, Gauss-Newton when overdetermined), and "
        "record it in `directory` unless that is empty.  Returns (point, code, achieved, iterations, "
        "step_norms, precision, function_residual, least_squares, run id).  bertini.newton_refine "
        "and a tracker's newton_refine call this, and turn the tuple into a NewtonRefineResult.";
    boost::python::def("newton_refine", &NewtonRefineAndRecord<complex_dbl>,
        (arg("system"), arg("start"), arg("tolerance"), arg("max_iterations"), arg("time"),
         arg("directory") = "", arg("start_ref") = ""), doc);
    boost::python::def("newton_refine", &NewtonRefineAndRecord<complex_mp>,
        (arg("system"), arg("start"), arg("tolerance"), arg("max_iterations"), arg("time"),
         arg("directory") = "", arg("start_ref") = ""), doc);
}

} // namespace python
} // namespace bertini
