//This file is part of Bertini 2.
//
//python/krawczyk_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/krawczyk_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/krawczyk_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin eau claire

#include "krawczyk_export.hpp"

#include "bertini2/nag_algorithms/krawczyk.hpp"
#include "bertini2/system/system.hpp"

namespace bertini {
namespace python {

namespace {

boost::python::tuple AsTuple(bertini::algorithm::KrawczykResult<complex_iv_mp> const& result)
{
    return boost::python::make_tuple(result.verdict, result.image, result.contraction_bound, result.code, result.undecided_due_to_branch_cut);
}

// Every argument is read-only and none is a scalar, so ADR-0001's hazard (a writable Ref beside a
// const& scalar) does not arise; the box that comes back is returned, never written through a Ref.
boost::python::tuple KrawczykCustomary(bertini::System const& sys, Vec<complex_iv_mp> const& box)
{
    return AsTuple(bertini::algorithm::Krawczyk(sys, box));
}

boost::python::tuple KrawczykInDoubleCustomary(bertini::System const& sys, Vec<complex_iv_mp> const& box)
{
    return AsTuple(bertini::algorithm::KrawczykInDouble(sys, box));
}

boost::python::tuple KrawczykSupplied(bertini::System const& sys,
                                      Vec<complex_iv_mp> const& box,
                                      Vec<complex_mp> const& center,
                                      Mat<complex_mp> const& Y)
{
    return AsTuple(bertini::algorithm::Krawczyk(sys, box, center, Y));
}

} // namespace


void ExportKrawczyk()
{
    using namespace boost::python;

    scope module_scope;
    object interval_module = module_scope.attr("interval");
    scope interval_scope = interval_module;

    enum_<bertini::algorithm::KrawczykVerdict>("KrawczykVerdict",
            "What one Krawczyk test proves about a box.  UniqueRoot: the box holds exactly one root of "
            "the system, a regular one.  NoRoot: the box holds no root.  Undecided: nothing is proved.")
        .value("UniqueRoot", bertini::algorithm::KrawczykVerdict::UniqueRoot)
        .value("NoRoot", bertini::algorithm::KrawczykVerdict::NoRoot)
        .value("Undecided", bertini::algorithm::KrawczykVerdict::Undecided);

    def("krawczyk", &KrawczykCustomary,
        (arg("system"), arg("box")),
        "krawczyk(system, box) -> (verdict, image, contraction_bound, code, undecided_due_to_branch_cut)\n\n"
        "The Krawczyk test of a box, with the midpoint of the box as the center and the inverse of\n"
        "the Jacobian there, computed in point arithmetic, as the matrix.\n\n"
        "Returns (KrawczykVerdict, the Krawczyk operator's box as an array of complex_iv_mp, an upper\n"
        "bound for sqrt(2) * ||1 - Y JF(box)|| as a real_mp, SuccessCode, and whether the test stopped\n"
        "because the box meets a branch cut of the system).");

    def("krawczyk_in_double", &KrawczykInDoubleCustomary,
        (arg("system"), arg("box")),
        "krawczyk_in_double(system, box) -> (verdict, image, contraction_bound, code, undecided_due_to_branch_cut)\n\n"
        "The Krawczyk test of a box of complex_iv_mp, carried out in double precision interval\n"
        "arithmetic.  The box is rounded outward to doubles and tested; UniqueRoot is returned only\n"
        "when the image, enclosed in multiprecision, lies in the box that was handed in, so the\n"
        "verdict is about that box.  Undecided says double precision did not decide (the box is too\n"
        "small for it, or the system uses a function the double intervals lack), and the\n"
        "multiprecision test of the same box may.\n\n"
        "Returns the same five things as krawczyk, the image as an array of complex_iv_mp.");

    def("krawczyk", &KrawczykSupplied,
        (arg("system"), arg("box"), arg("center"), arg("Y")),
        "krawczyk(system, box, center, Y) -> (verdict, image, contraction_bound, code, undecided_due_to_branch_cut)\n\n"
        "As the two-argument form, with the center (a point of the box) and the matrix Y supplied.");
}

} // namespace python
} // namespace bertini
