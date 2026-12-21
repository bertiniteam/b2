//This file is part of Bertini 2.
//
//python/interval_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/interval_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/interval_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/interval_export.cpp:  the multiprecision interval types (bertiniteam/b2#412), exposed
//  as bertini.interval: the scalar classes real_iv_mp and complex_iv_mp, their numpy dtypes, and
//  the ufunc loops that make sense for a set of numbers.
//
//  What is deliberately absent:
//    * any conversion of an interval to a number (float(), complex(), int(), a numpy cast to a
//      point dtype).  An interval is a set; `mid` is how to pick a point from it, and it is a
//      choice the caller makes.
//    * ordering (<, >, np.sort, np.maximum, ...).  Two intervals that overlap are not ordered.
//    * an implicit conversion from anything.  Every construction is spelled out.

#include "interval_export.hpp"

#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>

#include <complex>
#include <sstream>
#include <string>

namespace bertini{
    namespace python{

        namespace {

            template<typename T> using Vec = Eigen::Matrix<T, Eigen::Dynamic, 1>;
            template<typename T> using Mat = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

            using bertini::real_iv_mp;
            using bertini::complex_iv_mp;
            using bertini::mpz_int;
            using bertini::mpq_rational;


            // Pickle through the types' own Boost.Serialization, which writes Arb's exact text for
            // a ball: value and precision come back exactly.
            template<typename T>
            struct IntervalPickle : boost::python::pickle_suite
            {
                static boost::python::object getstate(T const& v)
                {
                    std::ostringstream oss;
                    {
                        boost::archive::text_oarchive oa(oss);
                        oa << v;
                    }
                    return boost::python::str(oss.str());
                }

                static void setstate(T& v, boost::python::object state)
                {
                    std::string s = boost::python::extract<std::string>(state)();
                    std::istringstream iss(s);
                    boost::archive::text_iarchive ia(iss);
                    ia >> v;
                }
            };


            template<typename T>
            std::string AsText(T const& x)
            {
                std::ostringstream out;
                out << x;
                return out.str();
            }

            // Raise a Python TypeError.  The return never happens; it gives the lambdas a type.
            boost::python::object RaiseTypeError(char const* message)
            {
                PyErr_SetString(PyExc_TypeError, message);
                boost::python::throw_error_already_set();
                return boost::python::object();
            }

            char const* const no_number =
                "an interval is a set of numbers, not a number, so it does not convert to one.  "
                "Take .mid for its midpoint (a choice among its points), or .lower / .upper of a real interval.";


            char const* const no_ordering =
                "intervals have no ordering: two that overlap are neither less nor greater.  "
                "Ask overlaps(), contains(), or compare .lower and .upper of real intervals.";


            // ---- ufunc loop bodies the interval types need of their own ----

            struct op_interval_absolute
            {
                template <typename T> static real_iv_mp apply(T const& x) { return abs(x); }
            };

            struct op_interval_is_finite
            {
                template <typename T> static bool apply(T const& x) { return is_finite(x); }
            };

            struct op_interval_conjugate
            {
                static real_iv_mp apply(real_iv_mp const& x) { return x; }
                static complex_iv_mp apply(complex_iv_mp const& x) { return conj(x); }
            };


            // The numpy ufuncs defined for an interval dtype: the field operations, matmul, and
            // the few unary ones that mean something for a set.  Every loop is one of the guarded
            // loops of eigenpy_interaction.hpp, so an output slot is written through slot_write
            // (numpy may hand a loop a slot that bitwise-aliases another's limbs).
            //
            // `equal` / `not_equal` carry the scalar meaning: certainly equal (the same single
            // point) and its negation.  No ordering loop is registered.
            template <typename Scalar>
            void RegisterIntervalUfuncs()
            {
                namespace ei = eigenpy::internal;

                const int type_code = eigenpy::Register::getTypeCode<Scalar>();
                const int bool_code = eigenpy::Register::getTypeCode<bool>();
                const int real_code = eigenpy::Register::getTypeCode<real_iv_mp>();

                PyObject *numpy_str = PyUnicode_FromString("numpy");
                PyObject *numpy = PyImport_Import(numpy_str);
                Py_DECREF(numpy_str);

                import_ufunc();

                auto unary = [&](char const* name, PyUFuncGenericFunction loop, int out_code)
                {
                    int types[2] = {type_code, out_code};
                    eigenpy::registerGuardedLoop(numpy, name, type_code, loop, types, 2);
                };
                auto binary = [&](char const* name, PyUFuncGenericFunction loop, int out_code)
                {
                    int types[3] = {type_code, type_code, out_code};
                    eigenpy::registerGuardedLoop(numpy, name, type_code, loop, types, 3);
                };

                {
                    int types[3] = {type_code, type_code, type_code};
                    eigenpy::registerGuardedLoop(numpy, "matmul", type_code,
                                                 &ei::guarded_gufunc_matrix_multiply<Scalar>, types, 3);
                }

                binary("add",      &ei::guarded_binary_op<Scalar, ei::op_add>,      type_code);
                binary("subtract", &ei::guarded_binary_op<Scalar, ei::op_subtract>, type_code);
                binary("multiply", &ei::guarded_binary_op<Scalar, ei::op_multiply>, type_code);
                binary("divide",   &ei::guarded_binary_op<Scalar, ei::op_divide>,   type_code);

                binary("equal",     &ei::guarded_compare_op<Scalar, ei::op_equal>,     bool_code);
                binary("not_equal", &ei::guarded_compare_op<Scalar, ei::op_not_equal>, bool_code);

                unary("negative",  &ei::guarded_unary_op<Scalar, ei::op_negative>, type_code);
                unary("positive",  &ei::guarded_unary_op<Scalar, ei::op_positive>, type_code);
                unary("square",    &ei::guarded_unary_op<Scalar, ei::op_square>,   type_code);
                unary("conjugate", &ei::guarded_unary_op<Scalar, op_interval_conjugate>, type_code);

                unary("absolute", &ei::guarded_unary_op_out<Scalar, real_iv_mp, op_interval_absolute>, real_code);
                unary("isfinite", &ei::guarded_unary_op_out<Scalar, bool, op_interval_is_finite>,      bool_code);

                Py_DECREF(numpy);
            }


            // Register T as a numpy dtype with the same hardening the mpfr dtypes have (see
            // eigenpy_interaction.hpp): a zeroed slot before every setitem, the guarded dot
            // product, and the copyswap that survives an in-place byteswap request.
            template <typename T>
            void RegisterIntervalDtype()
            {
                eigenpy::registerNewType<T>();
                eigenpy::HardenSetitem<T>();
                eigenpy::HardenDotfunc<T>();
                eigenpy::HardenCopyswap<T>();
            }

            template <typename T>
            void RegisterEigenConverters()
            {
                eigenpy::EigenToPyConverter<Vec<T>>::registration();
                eigenpy::EigenToPyConverter<Mat<T>>::registration();
                eigenpy::EigenFromPyConverter<Vec<T>>::registration();
                eigenpy::EigenFromPyConverter<Mat<T>>::registration();
            }


            // What the two classes share: pickling, precision, text, the refusals, arithmetic
            // with their own type and with exact scalars, and the queries.
            template <typename T, typename PyClass>
            void DefineShared(PyClass& cl)
            {
                cl
                .def_pickle(IntervalPickle<T>())

                .add_property("precision",
                    +[](T const& x) { return x.precision(); },
                    +[](T& x, unsigned digits) { x.precision(digits); },
                    "The working precision, in decimal digits: what later operations on this interval round to (outward).  Setting it does not round the interval, which stays exactly as it is.")

                .def("__str__", &AsText<T>, (arg("self")))
                .def("__repr__", &AsText<T>, (arg("self")))

                // Once the dtype is registered the class inherits from numpy.generic, whose own
                // float()/complex()/int()/byteswap reach for casts or a payload layout this type
                // does not have and crash (issues #348, #389).  Each is defined here, to refuse.
                .def("__float__", +[](T const&) -> double { RaiseTypeError(no_number); return 0.0; }, (arg("self")), "raises TypeError: an interval does not convert to a number.")
                .def("__complex__", +[](T const&) -> std::complex<double> { RaiseTypeError(no_number); return {}; }, (arg("self")), "raises TypeError: an interval does not convert to a number.")
                .def("__int__", +[](T const&) { return RaiseTypeError(no_number); }, (arg("self")), "raises TypeError: an interval does not convert to a number.")
                .def("byteswap", +[](T const&, bool) { return RaiseTypeError("an interval has no byte order to swap"); }, (arg("self"), arg("inplace")=false), "raises TypeError: the value is a handle to digits held elsewhere, so it has no byte order.")

                .def(self + self)
                .def(self - self)
                .def(self * self)
                .def(self / self)
                .def(self += self)
                .def(self -= self)
                .def(self *= self)
                .def(self /= self)
                .def(-self)

                .def(self + other<long>())
                .def(other<long>() + self)
                .def(self - other<long>())
                .def(other<long>() - self)
                .def(self * other<long>())
                .def(other<long>() * self)
                .def(self / other<long>())
                .def(other<long>() / self)

                .def(self + other<mpz_int>())
                .def(other<mpz_int>() + self)
                .def(self - other<mpz_int>())
                .def(other<mpz_int>() - self)
                .def(self * other<mpz_int>())
                .def(other<mpz_int>() * self)
                .def(self / other<mpz_int>())
                .def(other<mpz_int>() / self)

                .def(self + other<mpq_rational>())
                .def(other<mpq_rational>() + self)
                .def(self - other<mpq_rational>())
                .def(other<mpq_rational>() - self)
                .def(self * other<mpq_rational>())
                .def(other<mpq_rational>() * self)
                .def(self / other<mpq_rational>())
                .def(other<mpq_rational>() / self)

                .def("__pow__", +[](T const& x, long n) { return pow(x, n); }, (arg("self"), arg("exponent")), "An integer power.")

                .def(self == self)
                .def(self != self)
                // against an integer too: without these, `x == 3` falls through to numpy's
                // default and is False even when x is exactly 3
                .def("__eq__", +[](T const& x, long n) { return x == T(n); }, (arg("self"), arg("other")), "Certainly equal to an integer: the interval is exactly that point.")
                .def("__ne__", +[](T const& x, long n) { return x != T(n); }, (arg("self"), arg("other")), "Not certainly equal to an integer.")

                // The ordering operators are defined in order to refuse.  Left undefined, the
                // class inherits numpy.generic's, which look for a `less` loop this dtype does
                // not have and recurse into themselves until the stack overflows.
                .def("__lt__", +[](T const&, boost::python::object const&) { return RaiseTypeError(no_ordering); }, (arg("self"), arg("other")), "raises TypeError: intervals have no ordering.")
                .def("__le__", +[](T const&, boost::python::object const&) { return RaiseTypeError(no_ordering); }, (arg("self"), arg("other")), "raises TypeError: intervals have no ordering.")
                .def("__gt__", +[](T const&, boost::python::object const&) { return RaiseTypeError(no_ordering); }, (arg("self"), arg("other")), "raises TypeError: intervals have no ordering.")
                .def("__ge__", +[](T const&, boost::python::object const&) { return RaiseTypeError(no_ordering); }, (arg("self"), arg("other")), "raises TypeError: intervals have no ordering.")

                .def("contains_interior", +[](T const& outer, T const& inner) { return contains_interior(outer, inner); }, (arg("self"), arg("inner")),
                    "Whether `inner` lies in the interior of this interval: contained, and touching no edge.  This is the containment the Krawczyk test asks for.")
                .def("overlaps", +[](T const& a, T const& b) { return overlaps(a, b); }, (arg("self"), arg("other")),
                    "Whether the two intervals share a point: whether they could be the same number.")
                .def("is_finite", +[](T const& x) { return is_finite(x); }, (arg("self")),
                    "Whether the interval is bounded.  One that is not came from an operation that could not be bounded (a quotient by an interval containing zero, a logarithm across its branch cut); it contains every value and so says nothing.")
                .def("is_exact", +[](T const& x) { return is_exact(x); }, (arg("self")),
                    "Whether the interval is a single point.")
                .def("identical", +[](T const& a, T const& b) { return identical(a, b); }, (arg("self"), arg("other")),
                    "Whether the two intervals are the same set: the same midpoint and the same radius.  (== asks something else: whether both are the same single point.)")
                ;
            }


            void ExposeRealInterval()
            {
                using T = real_iv_mp;

                // Constructor overloads are tried last-registered first.  The float one is
                // registered first so that a Python int reaches the exact integer one.
                class_<T> cl("real_iv_mp",
                    "A real interval at any precision: a set of real numbers, held as a midpoint and a radius (a ball of FLINT's Arb).\n\n"
                    "Every operation returns an interval containing the exact result for every point of its operands.  "
                    "Points (integers, real_mp, a float) are held exactly; a decimal string or a rational is enclosed.  "
                    "There is no ordering and no conversion to a number.  == means certainly equal: both the same single point.",
                    init<>((arg("self")), "The exact zero."));
                cl
                .def(init<double>((arg("self"), arg("value")), "The point a float is, exactly.  With caution: the float 0.1 is not one tenth, so this interval does not contain one tenth.  Use a string to enclose a decimal."))
                .def(init<mpq_rational>((arg("self"), arg("value")), "An interval containing a rational, at the default precision."))
                .def(init<mpq_rational, unsigned>((arg("self"), arg("value"), arg("precision")), "An interval containing a rational, at the given precision (decimal digits)."))
                .def(init<std::string>((arg("self"), arg("value")), "An interval containing the number a decimal string names, at the default precision.  The way to enclose a decimal like 0.1."))
                .def(init<std::string, unsigned>((arg("self"), arg("value"), arg("precision")), "An interval containing the number a decimal string names, at the given precision (decimal digits)."))
                .def(init<real_mp, real_mp>((arg("self"), arg("lower"), arg("upper")), "The interval from `lower` to `upper`, both held exactly."))
                .def(init<real_mp>((arg("self"), arg("value")), "The point a real_mp is, exactly, at its precision."))
                .def(init<mpz_int>((arg("self"), arg("value")), "An integer, exactly."))
                .def(init<T>((arg("self"), arg("value")), "A copy."))
                .def(init<long>((arg("self"), arg("value")), "An integer, exactly."))
                ;

                DefineShared<T>(cl);

                cl
                .add_property("mid", +[](T const& x) { return mid(x); }, "The midpoint, exactly, as a real_mp.")
                .add_property("rad", +[](T const& x) { return rad(x); }, "The radius, exactly, as a real_mp.")
                .add_property("lower", +[](T const& x) { return lower(x); }, "The lower bound, exactly, as a real_mp.")
                .add_property("upper", +[](T const& x) { return upper(x); }, "The upper bound, exactly, as a real_mp.")

                .def("contains", +[](T const& outer, mpq_rational const& q) { return contains(outer, q); }, (arg("self"), arg("value")), "Whether the interval contains a rational.")
                .def("contains", +[](T const& outer, real_mp const& x) { return contains(outer, x); }, (arg("self"), arg("value")), "Whether the interval contains a number.")
                .def("contains", +[](T const& outer, T const& inner) { return contains(outer, inner); }, (arg("self"), arg("value")), "Whether the interval contains another interval, edges allowed.")
                ;

                RegisterIntervalDtype<T>();

                // casts before ufunc loops (see the note in mpfr_export.cpp's ExposeFloat)
                eigenpy::registerCast<long, T>(true);
                eigenpy::registerCast<int, T>(true);
                eigenpy::registerCast<int64_t, T>(true);
                eigenpy::registerCast<real_mp, T>(true);     // a point, exactly
                eigenpy::registerCast<double, T>(false);     // exact too, but 0.1 is not one tenth: ask for it

                RegisterIntervalUfuncs<T>();
                RegisterEigenConverters<T>();
            }


            void ExposeComplexInterval()
            {
                using T = complex_iv_mp;

                class_<T> cl("complex_iv_mp",
                    "A complex interval at any precision: a box in the complex plane, a real interval for the real part and one for the imaginary part (FLINT's Arb).\n\n"
                    "Every operation returns a box containing the exact result for every point of its operands.  "
                    "Points (integers, real_mp, complex_mp, a float or a complex) are held exactly; decimal strings and rationals are enclosed.  "
                    "There is no ordering and no conversion to a number.  == means certainly equal: both the same single point.",
                    init<>((arg("self")), "The exact zero."));
                cl
                .def("__init__", boost::python::make_constructor(+[](std::complex<double> z) { return std::make_shared<T>(z); }, boost::python::default_call_policies(), (arg("value"))), "The point a Python complex is, exactly.  With caution: 0.1 is not one tenth.")
                .def(init<double>((arg("self"), arg("real")), "The point a float is, exactly, with zero imaginary part.  With caution: the float 0.1 is not one tenth.  Use strings to enclose a decimal."))
                .def(init<mpq_rational>((arg("self"), arg("real")), "A box containing a rational, with zero imaginary part, at the default precision."))
                .def(init<mpq_rational, unsigned>((arg("self"), arg("real"), arg("precision")), "A box containing a rational, with zero imaginary part, at the given precision (decimal digits)."))
                .def(init<std::string, std::string>((arg("self"), arg("real"), arg("imag")), "A box containing the complex number two decimal strings name, at the default precision."))
                .def(init<std::string, std::string, unsigned>((arg("self"), arg("real"), arg("imag"), arg("precision")), "A box containing the complex number two decimal strings name, at the given precision (decimal digits)."))
                .def(init<complex_mp>((arg("self"), arg("value")), "The point a complex_mp is, exactly, at its precision."))
                .def(init<real_mp>((arg("self"), arg("real")), "The point a real_mp is, exactly, with zero imaginary part."))
                .def(init<real_iv_mp, real_iv_mp>((arg("self"), arg("real"), arg("imag")), "The box with the given real and imaginary intervals."))
                .def(init<real_iv_mp>((arg("self"), arg("real")), "A real interval, with zero imaginary part."))
                .def(init<mpz_int>((arg("self"), arg("real")), "An integer, exactly."))
                .def(init<T>((arg("self"), arg("value")), "A copy."))
                .def(init<long>((arg("self"), arg("real")), "An integer, exactly."))
                ;

                DefineShared<T>(cl);

                cl
                .def(self + other<real_iv_mp>())
                .def(other<real_iv_mp>() + self)
                .def(self - other<real_iv_mp>())
                .def(other<real_iv_mp>() - self)
                .def(self * other<real_iv_mp>())
                .def(other<real_iv_mp>() * self)
                .def(self / other<real_iv_mp>())
                .def(other<real_iv_mp>() / self)

                .add_property("real", +[](T const& z) { return z.real(); }, "The real part, a real_iv_mp.")
                .add_property("imag", +[](T const& z) { return z.imag(); }, "The imaginary part, a real_iv_mp.")
                .add_property("mid", +[](T const& z) { return mid(z); }, "The midpoint of the box, exactly, as a complex_mp.")

                .def("contains", +[](T const& outer, mpq_rational const& q) { return contains(outer, q); }, (arg("self"), arg("value")), "Whether the box contains a rational.")
                .def("contains", +[](T const& outer, complex_mp const& z) { return contains(outer, z); }, (arg("self"), arg("value")), "Whether the box contains a number.")
                .def("contains", +[](T const& outer, real_iv_mp const& inner) { return contains(outer, T(inner)); }, (arg("self"), arg("value")), "Whether the box contains a real interval.")
                .def("contains", +[](T const& outer, T const& inner) { return contains(outer, inner); }, (arg("self"), arg("value")), "Whether the box contains another box, edges allowed.")
                ;

                RegisterIntervalDtype<T>();

                // casts before ufunc loops (see the note in mpfr_export.cpp's ExposeFloat)
                eigenpy::registerCast<long, T>(true);
                eigenpy::registerCast<int, T>(true);
                eigenpy::registerCast<int64_t, T>(true);
                eigenpy::registerCast<real_mp, T>(true);       // a point, exactly
                eigenpy::registerCast<complex_mp, T>(true);    // a point, exactly, both parts
                eigenpy::registerCast<real_iv_mp, T>(true);    // zero imaginary part
                eigenpy::registerCast<double, T>(false);       // exact too, but 0.1 is not one tenth: ask for it
                eigenpy::registerCast<std::complex<double>, T>(false);

                RegisterIntervalUfuncs<T>();
                RegisterEigenConverters<T>();
            }


            template <typename T>
            void ExposeElementaryFunctions()
            {
                def("abs",  +[](T const& x) { return abs(x); },  (arg("x")), "An interval containing the absolute value (the modulus, for a complex box) of every point of x.  Always a real interval.");
                def("sqrt", +[](T const& x) { return sqrt(x); }, (arg("x")), "An interval containing the principal square root of every point of x.  Not finite for a real interval reaching below zero; wide for a complex box across the branch cut.");
                def("exp",  +[](T const& x) { return exp(x); },  (arg("x")), "An interval containing the exponential of every point of x.");
                def("log",  +[](T const& x) { return log(x); },  (arg("x")), "An interval containing the principal logarithm of every point of x.  Not finite for a real interval reaching zero or below; wide for a complex box across the branch cut.");
                def("sin",  +[](T const& x) { return sin(x); },  (arg("x")), "An interval containing the sine of every point of x.");
                def("cos",  +[](T const& x) { return cos(x); },  (arg("x")), "An interval containing the cosine of every point of x.");
                def("tan",  +[](T const& x) { return tan(x); },  (arg("x")), "An interval containing the tangent of every point of x.");
            }

        } // namespace


        void ExportInterval()
        {
            scope current_scope;
            std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
            new_submodule_name.append(".interval");
            object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
            current_scope.attr("interval") = new_submodule;
            scope new_submodule_scope = new_submodule;
            new_submodule_scope.attr("__doc__") = "Multiprecision interval types: real_iv_mp and complex_iv_mp.";

            // real first: the complex class takes real intervals, and its numpy casts name the real dtype
            ExposeRealInterval();
            ExposeComplexInterval();

            // complex first, so that a real interval reaches the real overload (last registered is tried first)
            ExposeElementaryFunctions<complex_iv_mp>();
            ExposeElementaryFunctions<real_iv_mp>();
        }

    } //namespace python
} // namespace bertini
