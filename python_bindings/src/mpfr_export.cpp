//This file is part of Bertini 2.
//
//python/mpfr_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/mpfr_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/mpfr_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/mpfr_export.cpp:  Source file for exposing all multiprecision data types, those from boost and bertini::complex.





#include "mpfr_export.hpp"
#include "python_int.hpp"
#include "matrix_to_numpy.hpp"
#include "bertini2/eigen_extensions.hpp"   // bertini::IsDistinct (issue #304)

#include <limits>
#include <sstream>
#include <type_traits>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>



namespace bertini{
    namespace python{

        template<typename T>
        template<typename PyClass>
        void PrecisionVisitor<T>::visit(PyClass& cl) const
        {
            cl.add_property("precision",
                get_prec, set_prec,
                "get/set the precision of this variable-precision number, in digits.  remember, the system knows not where your number came from, so upsampling will NOT add more correct digits.");
        }

        template<typename T>
        template<typename PyClass>
        void RealStrVisitor<T>::visit(PyClass& cl) const
        {
            cl
            .def("__str__", &RealStrVisitor::__str__, (arg("self")))
            .def("__repr__", &RealStrVisitor::__repr__, (arg("self")))
            ;
        }

        template<typename T>
        template<typename PyClass>
        void EqualitySelfVisitor<T>::visit(PyClass& cl) const
        {
            cl
            .def(self == self)
            .def(self != self)
            ;
        }

        template<typename T, typename S>
        template<typename PyClass>
        void EqualityVisitor<T,S>::visit(PyClass& cl) const
        {
            cl
            .def(self == other<S>())
            .def(self != other<S>())

            .def(other<S>() == self)
            .def(other<S>() != self)
            ;
        }


        template<typename T, typename S>
        template<typename PyClass>
        void RingVisitor<T,S>::visit(PyClass& cl) const
        {
            cl
            .def("__add__",&RingVisitor::__add__, "addition")
            .def("__iadd__",&RingVisitor::__iadd__, "addition")
            .def("__radd__",&RingVisitor::__radd__, "addition")

            .def("__sub__",&RingVisitor::__sub__, "subtraction")
            .def("__isub__",&RingVisitor::__isub__, "subtraction")
            .def("__rsub__",&RingVisitor::__rsub__, "subtraction")

            .def("__mul__",&RingVisitor::__mul__, "multiplication")
            .def("__imul__",&RingVisitor::__imul__, "multiplication")
            .def("__rmul__",&RingVisitor::__rmul__, "multiplication")
            ;
        }


        template<typename T>
        template<typename PyClass>
        void RingSelfVisitor<T>::visit(PyClass& cl) const
        {
            cl

            .def("__add__",&RingSelfVisitor::__add__, "addition")
            .def("__iadd__",&RingSelfVisitor::__iadd__, "in-place addition")

            .def("__sub__",&RingSelfVisitor::__sub__, "subtraction")
            .def("__isub__",&RingSelfVisitor::__isub__, "in-place subtraction")

            .def("__mul__",&RingSelfVisitor::__mul__, "multiplication")
            .def("__imul__",&RingSelfVisitor::__imul__, "in-place multiplication")

            .def("__neg__",&RingSelfVisitor::__neg__, "negation")
            ;


        }


        template<typename T>
        template<typename PyClass>
        void RealFreeVisitor<T>::visit(PyClass& /*cl*/) const
        {
            def("abs", &RealFreeVisitor::__abs__, (arg("val")), "absolute value"); // free
        }



        template<typename T, typename S>
        template<typename PyClass>
        void FieldVisitor<T,S>::visit(PyClass& cl) const
        {
            cl
            .def("__div__",&FieldVisitor::__div__)
            .def("__idiv__",&FieldVisitor::__idiv__)
            .def("__rdiv__",&FieldVisitor::__rdiv__)

            .def("__truediv__",&FieldVisitor::__div__)
            .def("__itruediv__",&FieldVisitor::__idiv__)
            .def("__rtruediv__",&FieldVisitor::__rdiv__)
            .def(RingVisitor<T,S>())
            ;
        }


        template<typename T>
        template<typename PyClass>
        void FieldSelfVisitor<T>::visit(PyClass& cl) const
        {
            cl
            .def("__div__",&FieldSelfVisitor::div, "division")
            .def("__idiv__",&FieldSelfVisitor::idiv, "division")

            .def("__truediv__",&FieldSelfVisitor::div, "division")
            .def("__itruediv__",&FieldSelfVisitor::idiv, "division")

            .def(RingSelfVisitor<T>())
            ;
        }

        template<typename T, typename S>
        template<typename PyClass>
        void PowVisitor<T,S>::visit(PyClass& cl) const
        {
            cl
            .def("__pow__",&PowVisitor::__pow__)
            ;
        }

        template<typename T, typename S>
        template<typename PyClass>
        void GreatLessVisitor<T,S>::visit(PyClass& cl) const
        {
            cl
            .def(self < other<S>())
            .def(self <= other<S>())
            .def(self > other<S>())
            .def(self >= other<S>())

            .def(other<S>() < self)
            .def(other<S>() <= self)
            .def(other<S>() > self)
            .def(other<S>() >= self)
            ;
        }

        template<typename T>
        template<typename PyClass>
        void GreatLessSelfVisitor<T>::visit(PyClass& cl) const
        {
            cl
            .def(self < self)
            .def(self <= self)
            .def(self > self)
            .def(self >= self)
            ;
        }


        template<typename T>
        template<typename PyClass>
        void TranscendentalVisitor<T>::visit(PyClass& /*cl*/) const
        {
            def("exp", &TranscendentalVisitor::__exp__, (arg("val")), "exponential, base e");
            def("log", &TranscendentalVisitor::__log__, (arg("val")), "natural log");
            def("sqrt", &TranscendentalVisitor::__sqrt__, (arg("val")), "square root");

            def("sin", &TranscendentalVisitor::__sin__, (arg("val")), "sine");
            def("cos", &TranscendentalVisitor::__cos__, (arg("val")), "cosine");
            def("tan", &TranscendentalVisitor::__tan__, (arg("val")), "tangent");

            def("asin", &TranscendentalVisitor::__asin__, (arg("val")), "arcsine");
            def("acos", &TranscendentalVisitor::__acos__, (arg("val")), "arccosine");
            def("atan", &TranscendentalVisitor::__atan__, (arg("val")), "arctangent");

            def("sinh", &TranscendentalVisitor::__sinh__, (arg("val")), "hyperbolic sine");
            def("cosh", &TranscendentalVisitor::__cosh__, (arg("val")), "hyperbolic cosine");
            def("tanh", &TranscendentalVisitor::__tanh__, (arg("val")), "hyperbolic tangent");

            def("asinh",&TranscendentalVisitor::__asinh__, (arg("val")), "hyperbolic arcsine");
            def("acosh",&TranscendentalVisitor::__acosh__, (arg("val")), "hyperbolic arccosine");
            def("atanh",&TranscendentalVisitor::__atanh__, (arg("val")), "hyperbolic arctangent");
        }


        template<typename T>
        template<class PyClass>
        void ComplexVisitor<T>::visit(PyClass& cl) const
        {
            // MPFRFloatBaseVisitor<T>().visit(cl);

            cl
            .add_property("real", &ComplexVisitor::get_real, &ComplexVisitor::set_real,"the real part of the complex number")
            .add_property("imag", &ComplexVisitor::get_imag, &ComplexVisitor::set_imag,"the imaginary part of the complex number")

            .def("__str__", &ComplexVisitor::__str__, (arg("self")), "convert to string")
            .def("__repr__", &ComplexVisitor::__repr__, (arg("self")), "convert to string")
            ;


            // these complex-specific functions are free in python
            using boost::multiprecision::real;
            using boost::multiprecision::imag;

            real_mp (*reeeal)(const T&) = &boost::multiprecision::real;
            // regression note: this was `&boost::multiprecision::real` (copy-paste),
            // so mp.imag(z) returned the REAL part.
            real_mp (*imaaag)(const T&) = &boost::multiprecision::imag;
            def("real",reeeal, (arg("val")), "get the real part"); //,return_value_policy<copy_const_reference>()
            def("imag",imaaag, (arg("val")), "get the imaginary part"); //,return_value_policy<copy_const_reference>()

            // array overloads: numpy's .real/.imag ndarray attributes (and np.real /
            // np.imag / np.angle) return silently WRONG values for legacy user
            // dtypes -- numpy does not know complex_mp is complex-like, so .real
            // returns the complex values themselves and .imag returns zeros.  These
            // element-wise overloads are the sanctioned array component accessors.
            def("real", +[](Vec<T> const& v) {
                Vec<real_mp> r(v.size());
                for (Eigen::Index i = 0; i < v.size(); ++i)
                    r(i) = v(i).real();
                return r;
            }, (arg("val")), "get the real parts of an array of complex numbers, as an array of real_mp");
            def("imag", +[](Vec<T> const& v) {
                Vec<real_mp> r(v.size());
                for (Eigen::Index i = 0; i < v.size(); ++i)
                    r(i) = v(i).imag();
                return r;
            }, (arg("val")), "get the imaginary parts of an array of complex numbers, as an array of real_mp");

            // and then a few more free functions
            // def("abs2",&T::abs2);

            complex_mp (*pooolar)(const real_mp&,const real_mp&) = &boost::multiprecision::polar;

            def("polar",pooolar, "construct from polar form");
            // def("norm",&T::norm);

            T (*conjjj)(const T&) = +[](const T& x) -> T { return boost::multiprecision::conj(x); };
            def("conj",conjjj, "complex conjugate");

            real_mp (*aaaarg)(const T&) = &boost::multiprecision::arg;
            def("arg",aaaarg, "the argument, or the angle from 0.  beware the branch cut.");
            // array overload: the np.angle replacement (np.angle goes through the
            // broken .imag/.real ndarray attributes -- see the note at real/imag).
            def("arg", +[](Vec<T> const& v) {
                Vec<real_mp> r(v.size());
                for (Eigen::Index i = 0; i < v.size(); ++i)
                    r(i) = boost::multiprecision::arg(v(i));
                return r;
            }, (arg("val")), "the arguments (angles from 0) of an array of complex numbers, as an array of real_mp.  beware the branch cut.");

            // def("square",&square);
            // def("cube",&cube);
            // def("inverse", &inverse);

            def("abs", &ComplexVisitor::__abs__, "the magnitude of a complex number"); // free
        }



#define IMPLICITLY_CONVERTIBLE(T1,T2) \
  boost::python::implicitly_convertible<T1,T2>();



        // A read-only view of a point: eigenpy maps a contiguous numpy array of the matching dtype
        // in place, where a Vec<T> const& would copy every entry -- for multiprecision numbers, an
        // allocation each, which was most of a distance's cost (#670).
        template <typename T>
        using PointRef = Eigen::Ref<const Vec<T>>;

        // The point measures for one number type T: norm_inf, relative_distance, is_distinct_up_to (#670).
        template <typename T>
        void ExportPointMeasures(std::string const& kind)
        {
            def("norm_inf",
                +[](PointRef<T> p) -> double { return bertini::InfinityNorm(p); },
                (arg("p")),
                ("The infinity norm of a " + kind + " point, ``max_i |p_i|``, as a float (#670).  Multiprecision "
                 "entries are measured from their parts rounded to doubles, so nothing is allocated; the "
                 "result is accurate to a double.").c_str());
            def("relative_distance",
                +[](PointRef<T> p, PointRef<T> q) -> double { return bertini::RelativeDistance(p, q); },
                (arg("p"), arg("q")),
                ("The distance between two " + kind + " points relative to their size, "
                 "``max_i |p_i - q_i| / max(1, norm_inf(p), norm_inf(q))``, as a float (#670): absolute for points "
                 "of size up to 1, relative beyond, and symmetric in p and q.  It is the measure the "
                 "zero-dimensional solve groups its endpoints by.  A multiprecision difference is taken at the "
                 "higher of the two numbers' precisions, never the default.  Raises InvalidArgument for points "
                 "of different lengths.").c_str());
            def("is_distinct_up_to",
                +[](PointRef<T> p, PointRef<T> q, double tol) -> bool { return bertini::IsDistinct(p, q, tol); },
                (arg("p"), arg("q"), arg("tol")),
                ("True if two " + kind + " points differ by more than tol relative to their size, "
                 "relative_distance(p, q) > tol; False if they are the same to within it (#304).  The "
                 "tolerance is relative since #670; it was absolute, ``max_i |p_i - q_i| > tol``.  Points of "
                 "different lengths are distinct.").c_str());
        }

        void ExposeFreeNumFns()
        {
            unsigned (*def_prec1)() = &bertini::DefaultPrecision;
            void (*def_prec2)(unsigned) = &bertini::DefaultPrecision;

            // Seed thread_default_precision on the interpreter thread so that
            // boost::python const& extractors don't construct mpfr temporaries
            // at precision 0 on Boost >= 1.87 (which aborts inside mpfr_init2).
            // Read the static default directly; fall back to 50 (Boost's library
            // default) in case the getter itself delegates to the unset thread-local.
            {
                auto p = real_mp::default_precision();
                if (p == 0) p = 50;
                real_mp::thread_default_precision(p);
                complex_mp::thread_default_precision(p);
            }

            def("default_precision", def_prec1, "get the default precision for variable-precision numbers.  is digits, not bits.");
            def("default_precision", def_prec2, "set the default precision for variable-precision numbers.  should be a positive number.  is digits, not bits.");

            def("max_precision_allowed", +[]() { return bertini::MaxPrecisionAllowed(); },
                "The ceiling adaptive precision will climb to, in digits.  A constant a value must "
                "be created at if it is to stay usable all the way up: a multiprecision node caps "
                "at its creation precision, so one minted at the working precision would pin a "
                "path there.");

            // A constant, not a function: a function by this name would read as switching to
            // double precision.  The core's DoublePrecision() is its one source.
            scope().attr("DOUBLE_PRECISION_DIGITS") = bertini::DoublePrecision();

            // Points compared as the solve compares its endpoints (#304, #670): norm_inf, relative_distance
            // and is_distinct_up_to, each a single core call returning a double or a bool, for the four
            // number types.  Points are taken by const& (read-only), so the ADR-0001 writable-Ref +
            // adjacent-scalar hazard does not apply.  Registered in order, so the last overload tried
            // first is complex_mp's, which the python layer's coercion of lists produces.
            ExportPointMeasures<double>("real-double");
            ExportPointMeasures<std::complex<double>>("complex-double");
            ExportPointMeasures<real_mp>("real multiprecision");
            ExportPointMeasures<complex_mp>("complex multiprecision");

            // -- precision of whole vectors / matrices -----------------------------------------
            // precision(A) reads; at_precision(A, digits) is a NEW array, every entry rounded to
            // `digits`.  eigenpy marshals mp arrays by copy, so nothing written to an argument would
            // reach the caller's numpy buffer: the in-place bertini.precision(A, digits) is
            // A[...] = at_precision(A, digits), in Python.
            def("precision", +[](Vec<complex_mp> const& v){ return bertini::Precision(v); },
                (arg("container")), "The precision, in digits, of a vector of complex_mp.");
            def("precision", +[](Mat<complex_mp> const& v){ return bertini::Precision(v); },
                (arg("container")), "The precision, in digits, of a matrix of complex_mp.");
            def("precision", +[](Vec<real_mp> const& v){ return bertini::Precision(v); },
                (arg("container")), "The precision, in digits, of a vector of real_mp.");
            def("precision", +[](Mat<real_mp> const& v){ return bertini::Precision(v); },
                (arg("container")), "The precision, in digits, of a matrix of real_mp.");
            def("at_precision", +[](Vec<complex_mp> const& v, unsigned prec){ return Vec<complex_mp>(bertini::AtPrecision(v, prec)); },
                (arg("container"), arg("digits")),
                "A copy of the complex_mp vector with every entry rounded to `digits` of precision.");
            def("at_precision", +[](Mat<complex_mp> const& v, unsigned prec){ return Mat<complex_mp>(bertini::AtPrecision(v, prec)); },
                (arg("container"), arg("digits")),
                "A copy of the complex_mp matrix with every entry rounded to `digits` of precision.");
            def("at_precision", +[](Vec<real_mp> const& v, unsigned prec){ return Vec<real_mp>(bertini::AtPrecision(v, prec)); },
                (arg("container"), arg("digits")),
                "A copy of the real_mp vector with every entry rounded to `digits` of precision.");
            def("at_precision", +[](Mat<real_mp> const& v, unsigned prec){ return Mat<real_mp>(bertini::AtPrecision(v, prec)); },
                (arg("container"), arg("digits")),
                "A copy of the real_mp matrix with every entry rounded to `digits` of precision.");
        }





        namespace {

            // A python int is arbitrary precision, so an exact conversion does not go through
            // a C integer, which would cap the value at 64 bits.  The digits are read by GMP and
            // handed to Python as bytes (PythonIntFromMpz), not by PyLong_FromString: CPython
            // refuses to read an int from more than 4300 decimal digits.  Any fractional part has
            // already been removed by the caller; this trims a trailing ".0" left by fixed-point
            // formatting.
            boost::python::object PythonIntFromDigits(std::string digits)
            {
                auto const point = digits.find('.');
                if (point != std::string::npos)
                    digits.erase(point);

                return PythonIntFromMpz(mpz_int(digits));
            }

            // Truncate toward zero, as python's int() does for a float, and refuse the two
            // values python refuses -- with the same exception types it uses.
            boost::python::object PythonIntTruncating(real_mp const& x)
            {
                if (boost::multiprecision::isnan(x))
                {
                    PyErr_SetString(PyExc_ValueError, "cannot convert float NaN to integer");
                    boost::python::throw_error_already_set();
                }

                if (boost::multiprecision::isinf(x))
                {
                    PyErr_SetString(PyExc_OverflowError, "cannot convert float infinity to integer");
                    boost::python::throw_error_already_set();
                }

                return PythonIntFromDigits(real_mp(boost::multiprecision::trunc(x)).str(0, std::ios_base::fixed));
            }

            // python raises OverflowError when an exact integer or rational is too big for a
            // double, rather than handing back an infinity; match it.
            template <typename T>
            double PythonFloatOrOverflow(T const& value)
            {
                double const as_double = value.template convert_to<double>();
                if (std::isinf(as_double))
                {
                    PyErr_SetString(PyExc_OverflowError, "value too large to convert to float");
                    boost::python::throw_error_already_set();
                }

                return as_double;
            }

        }


        /// Whether `o` is an instance of numpy's `name` (e.g. "floating"), which no typed overload takes.
        inline bool IsNumpy(boost::python::object const& o, char const* name)
        {
            const boost::python::object numpy_type = boost::python::import("numpy").attr(name);
            return PyObject_IsInstance(o.ptr(), numpy_type.ptr()) == 1;
        }


        /**
        \brief Arithmetic and comparison of a multiprecision number with a Python int of any size.

        The other visitors take an int as a C `int`, which a Python int of 2**31 or more overflows
        (OverflowError), and int_mp and rational_mp had no arithmetic with an int at all.  Defined
        after them, these overloads are tried first for a Python int, which is the only thing a
        `long_` matches.  An int that fits a C `int` takes the operation it always took, so no
        result changes; a larger one is an `mpz_int`, exactly.  Comparisons are the exact mixed
        comparisons of the number type, never a rounding of the int.

        \tparam T The number type.
        \tparam Field Whether T divides (all but int_mp).
        \tparam Ordered Whether T is ordered (all but complex_mp).
        \tparam Pow Whether T has `**` with an integer exponent (all four do).
        */
        template<typename T, bool Field, bool Ordered, bool Pow>
        class PythonIntVisitor: public def_visitor<PythonIntVisitor<T, Field, Ordered, Pow>>
        {
            friend class ::boost::python::def_visitor_access;
            using Int = boost::python::long_;

            /// Whether `n` fits a C `int`, and its value if it does.
            static bool FitsInt(Int const& n, int& value)
            {
                int overflow = 0;
                const long long v = PyLong_AsLongLongAndOverflow(n.ptr(), &overflow);
                if (!overflow && v == -1 && PyErr_Occurred())
                    boost::python::throw_error_already_set();
                if (overflow || v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max())
                    return false;
                value = static_cast<int>(v);
                return true;
            }

            /// `f` applied to `n`, as a C `int` when it fits and as an `mpz_int` otherwise.
            template<typename F>
            static auto WithInt(Int const& n, F&& f) -> decltype(f(0))
            {
                int small = 0;
                if (FitsInt(n, small))
                    return f(small);
                return f(MpzFromPythonInt(n));
            }

            static T Add(T const& a, Int const& n) { return WithInt(n, [&](auto i) { return T(a + i); }); }    ///< a + n
            static T RAdd(T const& a, Int const& n) { return WithInt(n, [&](auto i) { return T(i + a); }); }   ///< n + a
            // the in-place forms return a new value and leave a alone, as Python's numbers do
            static T IAdd(T const& a, Int const& n) { return Add(a, n); }                                       ///< a += n
            static T Sub(T const& a, Int const& n) { return WithInt(n, [&](auto i) { return T(a - i); }); }    ///< a - n
            static T RSub(T const& a, Int const& n) { return WithInt(n, [&](auto i) { return T(i - a); }); }   ///< n - a
            static T ISub(T const& a, Int const& n) { return Sub(a, n); }                                       ///< a -= n
            static T Mul(T const& a, Int const& n) { return WithInt(n, [&](auto i) { return T(a * i); }); }    ///< a * n
            static T RMul(T const& a, Int const& n) { return WithInt(n, [&](auto i) { return T(i * a); }); }   ///< n * a
            static T IMul(T const& a, Int const& n) { return Mul(a, n); }                                       ///< a *= n
            static T Div(T const& a, Int const& n) { return WithInt(n, [&](auto i) { RefuseExactZeroDivisor<T>(i); return T(a / i); }); }  ///< a / n
            static T RDiv(T const& a, Int const& n) { return WithInt(n, [&](auto i) { RefuseExactZeroDivisor<T>(a); return T(i / a); }); } ///< n / a
            static T IDiv(T const& a, Int const& n) { return Div(a, n); }                                       ///< a /= n

            /**
            \brief Compare a with n exactly, and say whether the comparison `holds` of the sign of a - n.

            boost's mixed comparison of a floating-point number with an `mpz_int` rounds the integer
            to the current precision first, so real_mp(2**70) == 2**70 + 1 at 16 digits; MPFR's
            `mpfr_cmp_z` compares exactly.  A NaN compares false with everything (`mpfr_cmp_z`
            would call it equal).  A complex number is compared through its real part, and only
            when its imaginary part is zero (the caller asks only for equality).
            */
            template<typename I, typename Holds>
            static bool CompareTo(T const& a, I const& i, Holds holds)
            {
                {
                    if constexpr (std::is_same<T, real_mp>::value || std::is_same<T, complex_mp>::value)
                    {
                        mpfr_srcptr re;
                        if constexpr (std::is_same<T, complex_mp>::value)
                        {
                            if (!(a.imag() == 0))
                                return holds(1) && holds(-1);     // unequal and unordered: only != holds
                            re = mpc_realref(a.backend().data());
                        }
                        else
                            re = a.backend().data();
                        if (mpfr_nan_p(re))
                            return holds(1) && holds(-1);
                        if constexpr (std::is_same<I, int>::value)
                            return holds(mpfr_cmp_si(re, i));
                        else
                            return holds(mpfr_cmp_z(re, i.backend().data()));
                    }
                    else
                        return holds(a < i ? -1 : (a > i ? 1 : 0));   // mpz and mpq compare exactly
                }
            }

            /// Compare a with the Python int n exactly; see CompareTo.
            template<typename Holds>
            static bool Compare(T const& a, Int const& n, Holds holds)
            {
                return WithInt(n, [&](auto i) { return CompareTo(a, i, holds); });
            }

            // Against an int_mp, exactly too: boost's comparison of a real_mp or complex_mp with an
            // mpz_int rounded the integer, as with a Python int.
            static bool EqZ(T const& a, mpz_int const& z) { return CompareTo(a, z, [](int c) { return c == 0; }); } ///< a == z, exactly
            static bool NeZ(T const& a, mpz_int const& z) { return !EqZ(a, z); }                                   ///< a != z, exactly
            static bool LtZ(T const& a, mpz_int const& z) { return CompareTo(a, z, [](int c) { return c < 0; }); }  ///< a < z, exactly
            static bool LeZ(T const& a, mpz_int const& z) { return CompareTo(a, z, [](int c) { return c <= 0; }); } ///< a <= z, exactly
            static bool GtZ(T const& a, mpz_int const& z) { return CompareTo(a, z, [](int c) { return c > 0; }); }  ///< a > z, exactly
            static bool GeZ(T const& a, mpz_int const& z) { return CompareTo(a, z, [](int c) { return c >= 0; }); } ///< a >= z, exactly

            /// Complex numbers have no order: without this, `complex_mp(2) < 3` fell into numpy's
            /// dispatch and recursed until the stack overflowed (ADR-0082's rule for numpy dtypes).
            static bool Unordered(T const&, boost::python::object const&)
            {
                PyErr_SetString(PyExc_TypeError, "complex numbers have no order: compare their real parts, or their absolute values");
                boost::python::throw_error_already_set();
                return false;
            }

            static bool Eq(T const& a, Int const& n) { return Compare(a, n, [](int c) { return c == 0; }); } ///< a == n, exactly
            static bool Ne(T const& a, Int const& n) { return !Eq(a, n); }                                   ///< a != n, exactly
            static bool Lt(T const& a, Int const& n) { return Compare(a, n, [](int c) { return c < 0; }); }  ///< a < n, exactly
            static bool Le(T const& a, Int const& n) { return Compare(a, n, [](int c) { return c <= 0; }); } ///< a <= n, exactly
            static bool Gt(T const& a, Int const& n) { return Compare(a, n, [](int c) { return c > 0; }); }  ///< a > n, exactly
            static bool Ge(T const& a, Int const& n) { return Compare(a, n, [](int c) { return c >= 0; }); } ///< a >= n, exactly

            /**
            \brief a ** n: a C `int` exponent as before; a larger one exactly, through MPFR's and MPC's
            integer powers.  Rounding the exponent to the current precision first would lose its
            low bits, and with them its parity: real_mp(-1) ** (2**70 + 1) would be +1.  An int_mp
            refuses a negative exponent (not an integer) and one past a C int (no memory holds it).
            */
            static T PowInt(T const& a, Int const& n)
            {
                using std::pow;
                using boost::multiprecision::pow;
                int small = 0;
                const bool fits = FitsInt(n, small);
                if constexpr (std::is_same<T, mpq_rational>::value)
                {
                    // exact: the numerator and the denominator raised separately; a negative power
                    // is the reciprocal, so zero refuses it
                    if (!fits)
                    {
                        PyErr_SetString(PyExc_OverflowError, "a rational_mp exponent must fit a C int; the power would not fit in memory");
                        boost::python::throw_error_already_set();
                    }
                    if (small < 0)
                        RefuseExactZeroDivisor<T>(a);
                    const unsigned k = static_cast<unsigned>(small < 0 ? -static_cast<long long>(small) : small);
                    const mpz_int num = pow(mpz_int(numerator(a)), k), den = pow(mpz_int(denominator(a)), k);
                    return small < 0 ? T(den, num) : T(num, den);
                }
                else if constexpr (std::is_same<T, mpz_int>::value)
                {
                    if (fits && small < 0)
                        RefuseNegativeIntegerPower();
                    if (!fits)
                    {
                        PyErr_SetString(PyExc_OverflowError, "an int_mp exponent must fit a C int; the power would not fit in memory");
                        boost::python::throw_error_already_set();
                    }
                    return T(pow(a, static_cast<unsigned>(small)));
                }
                else
                {
                    if (fits)
                        return T(pow(a, small));
                    const mpz_int e = MpzFromPythonInt(n);
                    T result(a);      // at a's precision, as every other operation on a
                    if constexpr (std::is_same<T, real_mp>::value)
                        mpfr_pow_z(result.backend().data(), a.backend().data(), e.backend().data(), MPFR_RNDN);
                    else
                        mpc_pow_z(result.backend().data(), a.backend().data(), e.backend().data(), MPC_RNDNN);
                    return result;
                }
            }

        public:
            /// Define the operators on the class.
            /// \param cl The class being exposed.
            template<class PyClass>
            void visit(PyClass& cl) const
            {
                cl
                .def("__add__", &Add).def("__radd__", &RAdd).def("__iadd__", &IAdd)
                .def("__sub__", &Sub).def("__rsub__", &RSub).def("__isub__", &ISub)
                .def("__mul__", &Mul).def("__rmul__", &RMul).def("__imul__", &IMul)
                .def("__eq__", &Eq).def("__ne__", &Ne)
                ;
                if constexpr (Field)
                    cl.def("__truediv__", &Div).def("__rtruediv__", &RDiv).def("__itruediv__", &IDiv);
                if constexpr (Ordered)
                    cl.def("__lt__", &Lt).def("__le__", &Le).def("__gt__", &Gt).def("__ge__", &Ge);
                if constexpr (Pow)
                    cl.def("__pow__", &PowInt);
                if constexpr (std::is_same<T, real_mp>::value || std::is_same<T, complex_mp>::value)
                    cl.def("__eq__", &EqZ).def("__ne__", &NeZ);
                if constexpr (std::is_same<T, real_mp>::value)
                    cl.def("__lt__", &LtZ).def("__le__", &LeZ).def("__gt__", &GtZ).def("__ge__", &GeZ);
                if constexpr (std::is_same<T, complex_mp>::value)      // last: tried first, for every operand
                    cl.def("__lt__", &Unordered).def("__le__", &Unordered).def("__gt__", &Unordered).def("__ge__", &Unordered);
            }
        };


        void ExposeInt()
        {
            using T = mpz_int;

            class_<mpz_int>("int_mp", init<>("Default Construct an arbitrary-precision integer"))
            .def(init<int>((arg("self"),arg("val")),"Construct an arbitrary-precision integer from an integer."))
            .def(init<T>((arg("self"),arg("val")),"Construct an arbitrary-precision integer from another."))
            .def(init<std::string>((arg("self"),arg("val")),"Construct an arbitrary-precision integer from a string of digits."))
            // A Python int of any size, exactly.  Registered last, so it is tried first: the
            // C-int constructor above refuses anything past 2^31 with an OverflowError, which is
            // an odd thing for an arbitrary-precision integer to say.
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& n) { return std::make_shared<T>(MpzFromPythonInt(n)); }, boost::python::default_call_policies(), (arg("val"))), "Construct an arbitrary-precision integer from a Python int of any size, exactly.")

            .def("__int__", +[](T const& n) { return PythonIntFromMpz(n); }, (arg("self")), "convert to a python int.  exact, regardless of how many digits it has: a python int is arbitrary precision too.")
            .def("__index__", +[](T const& n) { return PythonIntFromMpz(n); }, (arg("self")), "use as a sequence index or a slice bound, as any other integer.")
            .def("__float__", +[](T const& n) { return PythonFloatOrOverflow(n); }, (arg("self")), "convert to a python float.  truncates to double precision, losing digits beyond the 16th, and raises OverflowError for a value too big for a double.")
            // without this, python's default applies and every value is true, zero included
            .def("__bool__", +[](T const& n) { return n != T(0); }, (arg("self")), "false for zero, true otherwise, as for any other number.")

            .def(RealStrVisitor<T>())
            .def(RingSelfVisitor<T>())
            .def(PowVisitor<T,int>())
            .def(GreatLessSelfVisitor<T>())
            .def(GreatLessVisitor<T,int>())

            .def(EqualitySelfVisitor<T>())
            .def(EqualityVisitor<T, int>())

            .def(RealFreeVisitor<T>())
            .def(PythonIntVisitor<T, false, true, true>())     // last: tried first for a Python int
            ;
        }





        // Pickle a rational through its own exact spelling: str() gives "num/den" (or "n" for a
        // whole number) and the string constructor reads it back, so the round trip is exact by
        // construction.  Needed because a rational is a member of a config struct
        // (EndgameConfig::sample_factor), and a settings bundle is a plain picklable Python
        // value -- carrying one from solver to solver, or to disk, is the point of it.
        struct RationalStringPickle : boost::python::pickle_suite
        {
            static boost::python::tuple getinitargs(mpq_rational const& v)
            {
                return boost::python::make_tuple(v.str());
            }
        };

        void ExposeRational()
        {
            using T = mpq_rational;

            class_<mpq_rational>("rational_mp", init<>("Default Construct an arbitrary-precision rational number"))
            .def(init<int>((arg("self"),arg("val")),"Construct an arbitrary-precision rational number from an integer."))
            .def(init<int, int>((arg("self"),arg("numerator"), arg("denominator")),"Construct an arbitrary-precision rational number from a pair of integers."))
            .def(init<mpz_int>((arg("self"),arg("val")),"Construct an arbitrary-precision rational number from an arbitrary-precision integer."))
            .def(init<mpz_int,mpz_int>((arg("self"),arg("numerator"),arg("denominator")),"Construct an arbitrary-precision rational number from a pair of arbitrary-precision integers."))
            .def(init<std::string>((arg("self"),arg("val")),"Construct an arbitrary-precision rational number from a string, e.g. '1/3'."))
            .def_pickle(RationalStringPickle())
            .def(init<mpq_rational>((arg("self"),arg("val")),"Construct an arbitrary-precision rational number from an arbitrary-precision integer."))
            // Python ints of any size, exactly.  Registered last, so they are tried first: the
            // C-int constructors above refuse anything past 2^31 with an OverflowError.
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& n) { return std::make_shared<T>(MpzFromPythonInt(n)); }, boost::python::default_call_policies(), (arg("val"))), "Construct an arbitrary-precision rational number from a Python int of any size, exactly.")
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& n, boost::python::long_ const& d) { return std::make_shared<T>(MpzFromPythonInt(n), MpzFromPythonInt(d)); }, boost::python::default_call_policies(), (arg("numerator"), arg("denominator"))), "Construct an arbitrary-precision rational number from a pair of Python ints of any size, exactly.")

            .def("__float__", +[](T const& q) { return PythonFloatOrOverflow(q); }, (arg("self")), "convert to a python float.  truncates to double precision, so 1/3 comes back as the nearest double, and raises OverflowError for a value too big for a double.")
            // integer division of a boost rational's parts truncates toward zero, which is
            // what python's int() does to a Fraction
            .def("__int__", +[](T const& q) { return PythonIntFromMpz(mpz_int(numerator(q) / denominator(q))); }, (arg("self")), "convert to a python int, truncating toward zero.")
            // without this, python's default applies and every value is true, zero included
            .def("__bool__", +[](T const& q) { return q != T(0); }, (arg("self")), "false for zero, true otherwise, as for any other number.")

            .def(RealStrVisitor<T>())
            .def(FieldSelfVisitor<T>())
            .def(FieldVisitor<T, mpz_int>())
            // .def(PowVisitor<T,int>()) // deliberately commented out...
                                         // pow(Q,Z) not defined...
            .def(GreatLessSelfVisitor<T>())
            .def(GreatLessVisitor<T,int>())
            .def(GreatLessVisitor<T,mpz_int>())

            .def(EqualitySelfVisitor<T>())
            .def(EqualityVisitor<T, int>())
            .def(EqualityVisitor<T, mpz_int>())

            .def(RealFreeVisitor<T>())
            .def(PythonIntVisitor<T, true, true, true>())      // last: tried first for a Python int
            ;
        }




        // Pickle support backed by Boost.Serialization (defined for the mpfr backends in
        // mpfr_extensions.hpp).  Captures value AND precision exactly, so the multiprecision numbers
        // round-trip faithfully through pickle / copy / deepcopy.
        template<typename T>
        struct BoostArchivePickle : boost::python::pickle_suite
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

        void ExposeFloat()
        {
            using T = real_mp;

            class_<T>("real_mp", init<>("Default Construct a variable-precision float"))
            .def_pickle(BoostArchivePickle<T>())
            // The last resort, defined first so it is tried last: a numpy integer exactly, a numpy
            // float as real_mp(float) takes a float, and anything else refused in a sentence rather
            // than with Boost.Python's list of C++ signatures.
            .def("__init__", boost::python::make_constructor(+[](boost::python::object const& o) {
                    mpz_int n;
                    if (IndexValue(o, n))
                        return std::make_shared<T>(n);
                    if (IsNumpy(o, "floating"))
                        return std::make_shared<T>(boost::python::extract<double>(o.attr("__float__")())());
                    RefuseConstructorArgument("real_mp", "an int, a float, a string, or a multiprecision number", o);
                }, boost::python::default_call_policies(), (arg("val"))),
                "Construct from a numpy integer (exactly) or a numpy float (its binary value).")
            // Registered first, so it is tried last: Boost.Python tries overloads newest first,
            // and an int must reach the integer constructors, never pass through a double.
            .def(init<double>((arg("self"),arg("val")),"Construct a variable-precision float from a Python float: the double's binary value, 0.1 being 0.1000000000000000055511151..., at the current precision (rounded only if that is below 16 digits).  For a decimal, use a string: real_mp('0.1') is the decimal rounded at the current precision."))
            .def(init<std::string>((arg("self"),arg("val")),"Construct a variable-precision float from a string.  The best way."))
            .def(init<std::string, unsigned>((arg("self"),arg("val"),arg("precision")),"Construct a variable-precision float from a string at a chosen precision (decimal digits), whatever the current default precision is.  This is what repr() of a multiprecision constant emits, so eval(repr(x)) rebuilds x exactly."))
            .def(init<long int>((arg("self"),arg("val")),"Construct a variable-precision float from a regular old integer."))
            .def(init<T>((arg("self"),arg("val")),"Construct a variable-precision float from another."))

            .def(init<mpz_int>((arg("self"),arg("val")),"Construct an variable-precision float from an arbitrary-precision integer."))
            // Registered after the others, so it is tried first for a Python int: the C `long`
            // and `int` overloads refused one of 2**31 or more with an OverflowError.
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& n) { return std::make_shared<T>(MpzFromPythonInt(n)); }, boost::python::default_call_policies(), (arg("val"))), "Construct a variable-precision float from a Python int of any size, at the current precision.")

            // without an explicit __float__, CPython's float()/complex() fall into the
            // numpy user-dtype dispatch and recurse until the C stack overflows (SIGSEGV)
            .def("__float__", +[](T const& x) { return x.convert_to<double>(); }, (arg("self")), "convert to a python float.  truncates to double precision, losing digits beyond the 16th -- for full precision, use strings.")
            // numpy.generic, which this type inherits from once its dtype is registered,
            // supplies an __int__ that reaches for a cast function to int64 nobody
            // registered, and segfaults (issue #389)
            .def("__int__", +[](T const& x) { return PythonIntTruncating(x); }, (arg("self")), "convert to a python int, truncating toward zero.  exact, regardless of how many digits are before the point.")
            // numpy.generic's byteswap reads the scalar's payload at the offset numpy
            // uses for its own scalars, which is not where Boost.Python keeps this one,
            // and aborts inside mpfr on the garbage it finds (issue #389)
            .def("byteswap", +[](T const&, bool) -> boost::python::object { PyErr_SetString(PyExc_TypeError, "a multiprecision value has no byte order to swap"); boost::python::throw_error_already_set(); return boost::python::object(); }, (arg("self"), arg("inplace")=false), "raises TypeError: the value is a handle to digits held elsewhere, so it has no byte order.")

            .def(RealStrVisitor<T>())
            .def(PrecisionVisitor<T>())

            .def(FieldSelfVisitor<T>())

            .def(FieldVisitor<T, int>())
            .def(FieldVisitor<T, mpz_int>())
            .def(FieldVisitor<T, mpq_rational>())

            .def(PowVisitor<T,T>())
            .def(PowVisitor<T,int>())
            .def(TranscendentalVisitor<T>())

            .def(GreatLessSelfVisitor<T>())
            .def(GreatLessVisitor<T,int>())
            .def(GreatLessVisitor<T,double>())

            .def(EqualitySelfVisitor<T>())
            .def(EqualityVisitor<T, int>())
            .def(EqualityVisitor<T, mpz_int>())

            .def(RealFreeVisitor<T>())
            .def(PythonIntVisitor<T, true, true, true>())      // last: tried first for a Python int
            ;


            eigenpy::registerNewType<T>();
            eigenpy::HardenSetitem<T>(); // zero slots before assignment — see eigenpy_interaction.hpp & ADR-0003
            eigenpy::HardenDotfunc<T>(); // np.dot/np.inner guard — see eigenpy_interaction.hpp
            eigenpy::HardenCompare<T>();   // element compare slot: np.sort/argsort/searchsorted
            eigenpy::HardenArgMinMax<T>(); // argmax/argmin slots
            eigenpy::HardenCopyswap<T>();  // null src on in-place byteswap — see eigenpy_interaction.hpp

            // casts must be registered BEFORE the ufunc loops: registering the
            // mixed mp-vs-double ordering loops makes numpy query the mp<->double
            // casts, and a cast first registered after it has been queried is
            // ignored (numpy RuntimeWarning "registered/modified ... after the
            // cast had been used").

            // you can convert from integer types with no fear
            eigenpy::registerCast<long,T>(true);
            eigenpy::registerCast<int,T>(true);
            eigenpy::registerCast<int64_t,T>(true);

            // but you can never convert TO integer types.  so these are commented out.
            // eigenpy::registerCast<T,long>(true);
            // eigenpy::registerCast<T,int>(true);
            // eigenpy::registerCast<T,int64_t>(true);

            // unsafe.  so the argument is false.
            // you can ask for the conversions, but you probably shouldn't.
            // both directions are scary.
            eigenpy::registerCast<T,double>(false);
            eigenpy::registerCast<double,T>(false);
            // explicit down-conversion arr.astype(complex) — unsafe, you consciously truncate
            eigenpy::registerCast<T,std::complex<double>>(false);

            // guarded loops (real type — orderings included, plus the mp-vs-double
            // tolerance orderings); eigenpy's registerCommonUfunc loops read input
            // slots unguarded and crash on never-written np.zeros/np.empty slots.
            eigenpy::registerGuardedUfunct<T, true>();


            IMPLICITLY_CONVERTIBLE(int,T);
            IMPLICITLY_CONVERTIBLE(long,T);
            IMPLICITLY_CONVERTIBLE(int64_t,T);

            // do not allow implicit conversion, because it is a potential source of problems.
            // because 0.1 as a float64 does NOT convert to 0.1 as a variable precision number.
            // the user should use strings to guarantee matching.
            // that is, leave commented-out.  silviana, 2026.04.14
            // IMPLICITLY_CONVERTIBLE(double,T);


            eigenpy::EigenToPyConverter<Vec<T>>::registration();
            bertini::python::RegisterMatrixToNumpy<T>();   // matrices stay 2-D (#566, ADR-0104)
            eigenpy::EigenFromPyConverter<Vec<T>>::registration();
            eigenpy::EigenFromPyConverter<Mat<T>>::registration();
        }

        size_t get_default_align(){return EIGENPY_DEFAULT_ALIGN_BYTES;}


        void ExposeComplex()
        {

            using T = bertini::complex_mp;

            class_<T>("complex_mp", init<>())
            .def_pickle(BoostArchivePickle<T>())
            // The last resort, defined first so it is tried last; see real_mp's.
            .def("__init__", boost::python::make_constructor(+[](boost::python::object const& o) {
                    mpz_int n;
                    if (IndexValue(o, n))
                        return std::make_shared<T>(real_mp(n));
                    if (IsNumpy(o, "floating"))
                        return std::make_shared<T>(boost::python::extract<double>(o.attr("__float__")())());
                    if (IsNumpy(o, "complexfloating"))
                        return std::make_shared<T>(boost::python::extract<double>(o.attr("real").attr("__float__")())(), boost::python::extract<double>(o.attr("imag").attr("__float__")())());
                    RefuseConstructorArgument("complex_mp", "an int, a float, a complex, a string, or a multiprecision number, or a pair of them", o);
                }, boost::python::default_call_policies(), (arg("value"))),
                "Construct from a numpy integer (exactly) or a numpy float or complex (its binary value).")
            // The two-argument last resort, likewise: each part an int of any kind (exactly), a float,
            // or a real_mp; anything else refused in a sentence.
            .def("__init__", boost::python::make_constructor(+[](boost::python::object const& re, boost::python::object const& im) {
                    auto part = [&](boost::python::object const& o) -> real_mp {
                        mpz_int n;
                        if (!PyFloat_Check(o.ptr()) && IndexValue(o, n))
                            return real_mp(n);
                        if (PyFloat_Check(o.ptr()) || IsNumpy(o, "floating"))
                            return real_mp(boost::python::extract<double>(o.attr("__float__")())());
                        boost::python::extract<real_mp> as_real(o);
                        if (as_real.check())
                            return as_real();
                        RefuseConstructorArgument("complex_mp", "a real and an imaginary part, each an int, a float, a string, or a real_mp", o);
                    };
                    return std::make_shared<T>(part(re), part(im));
                }, boost::python::default_call_policies(), (arg("real"), arg("imag"))),
                "Construct from two parts, each a numpy or Python integer (exactly), a float, or a real_mp.")
            .def(init<double>((arg("self"),arg("real")),"Construct variable-precision complex number from a double, with 0 imaginary part. do this with caution, as 0.1 is not what you think it is -- there's noise at the end.")) // this should probably be made an explicit constructor rather than implicit
            .def(init<real_mp>((arg("self"),arg("real")),"Construct variable-precision complex number from a variable-precision float, with 0 imaginary part"))
            .def(init<std::string>((arg("self"),arg("real")),"Construct variable-precision complex number from a string, with 0 imaginary part"))
            .def(init<real_mp,real_mp>((arg("self"),arg("real"),arg("imag")),"Construct variable-precision complex number from a pair of variable-precision floats"))
            .def(init<double, double>((arg("self"),arg("real"),arg("imag")),"Construct variable-precision complex number from a pair of doubles.  do this with caution, as 0.1 is not what you think it is -- there's noise at the end.")) // this should probably be made an explicit constructor rather than implicit
            .def(init<std::string, real_mp>((arg("self"),arg("real"),arg("imag")),"Construct variable-precision complex number from a string and a variable-precision float"))
            .def(init<real_mp, std::string>((arg("self"),arg("real"),arg("imag")),"Construct variable-precision complex number from a variable-precision float and a string"))
            .def(init<std::string, std::string>((arg("self"),arg("real"),arg("imag")),"Construct variable-precision complex number from a pair of strings.  the best way to construct one and be sure you have padded with zeros to the end, in the current working precision"))
            // a Python complex is exactly a pair of doubles, so accept it wherever a pair of
            // doubles is accepted (issue #348 fallout: complex_mp(0.5+0.25j) raised a raw
            // converter ArgumentError while complex_mp(0.5, 0.25) worked)
            .def("__init__", boost::python::make_constructor(+[](std::complex<double> z) { return std::make_shared<T>(z.real(), z.imag()); }, boost::python::default_call_policies(), (arg("value"))), "Construct variable-precision complex number from a python complex.  do this with caution, as 0.1 is not what you think it is -- there's noise at the end.")

            .def(init<T>((arg("self"),arg("value")),"Construct variable-precision complex number from another one"))

            .def(init<mpz_int>((arg("self"),arg("real")),"Construct variable-precision complex number from an arbitrary-precision integer, with 0 imaginary part"))
            .def(init<mpz_int, mpz_int>((arg("self"),arg("real"),arg("imag")),"Construct variable-precision complex number from a pair of arbitrary-precision integers"))
            // Registered after the others, so they are tried first for Python ints, which reached
            // the double overloads and failed with an OverflowError from 2**31 on.
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& n) { return std::make_shared<T>(real_mp(MpzFromPythonInt(n))); }, boost::python::default_call_policies(), (arg("real"))), "Construct variable-precision complex number from a Python int of any size, with 0 imaginary part, at the current precision.")
            // an int beside a float reached the (double, double) overload, which rounded the int
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& re, double im) { return std::make_shared<T>(real_mp(MpzFromPythonInt(re)), real_mp(im)); }, boost::python::default_call_policies(), (arg("real"), arg("imag"))), "Construct variable-precision complex number from a Python int of any size and a float, at the current precision.")
            .def("__init__", boost::python::make_constructor(+[](double re, boost::python::long_ const& im) { return std::make_shared<T>(real_mp(re), real_mp(MpzFromPythonInt(im))); }, boost::python::default_call_policies(), (arg("real"), arg("imag"))), "Construct variable-precision complex number from a float and a Python int of any size, at the current precision.")
            // after the mixed pairs, so it is tried first for two ints: Boost.Python's double converter
            // takes an int too, and a mixed pair tried first would round one of them
            .def("__init__", boost::python::make_constructor(+[](boost::python::long_ const& re, boost::python::long_ const& im) { return std::make_shared<T>(real_mp(MpzFromPythonInt(re)), real_mp(MpzFromPythonInt(im))); }, boost::python::default_call_policies(), (arg("real"), arg("imag"))), "Construct variable-precision complex number from a pair of Python ints of any size, at the current precision.")

            // without an explicit __complex__, CPython's complex() falls into the
            // numpy user-dtype dispatch and recurses until the C stack overflows (SIGSEGV)
            .def("__complex__", +[](T const& z) { return std::complex<double>(z.real().convert_to<double>(), z.imag().convert_to<double>()); }, (arg("self")), "convert to a python complex.  truncates to double precision, losing digits beyond the 16th -- for full precision, use strings.")
            // raise the TypeError ourselves; the slot-less fallback path crashes the same way
            .def("__float__", +[](T const&) -> double { PyErr_SetString(PyExc_TypeError, "can't convert Complex to float; use complex(), or .real/.imag"); boost::python::throw_error_already_set(); return 0.0; }, (arg("self")), "raises TypeError, as for python complex")
            // likewise int(): the inherited numpy.generic one segfaults (issue #389)
            .def("__int__", +[](T const&) -> boost::python::object { PyErr_SetString(PyExc_TypeError, "can't convert Complex to int; use complex(), or .real/.imag"); boost::python::throw_error_already_set(); return boost::python::object(); }, (arg("self")), "raises TypeError, as for python complex")
            // and byteswap, which reads the scalar's payload where numpy keeps its own
            // and aborts inside mpc on the garbage it finds (issue #389)
            .def("byteswap", +[](T const&, bool) -> boost::python::object { PyErr_SetString(PyExc_TypeError, "a multiprecision value has no byte order to swap"); boost::python::throw_error_already_set(); return boost::python::object(); }, (arg("self"), arg("inplace")=false), "raises TypeError: the value is a handle to digits held elsewhere, so it has no byte order.")

            .def(ComplexVisitor<T>())

            .def(FieldSelfVisitor<T>())

            .def(FieldVisitor<T, mpz_int>())
            .def(FieldVisitor<T, mpq_rational>())
            .def(FieldVisitor<T, real_mp>())

            .def(FieldVisitor<T, int>())

            .def(PowVisitor<T,T>())
            .def(PowVisitor<T,int>())
            .def(PowVisitor<T,real_mp>())

            .def(TranscendentalVisitor<T>())

            .def(PrecisionVisitor<T>())

            .def(EqualitySelfVisitor<T>())
            .def(EqualityVisitor<T, real_mp>())
            .def(EqualityVisitor<T, int>())
            .def(PythonIntVisitor<T, true, false, true>())     // last: tried first for a Python int
            ;


            eigenpy::registerNewType<T>();
            eigenpy::HardenSetitem<T>(); // zero slots before assignment — see eigenpy_interaction.hpp & ADR-0003
            eigenpy::HardenDotfunc<T>(); // np.dot/np.inner guard — see eigenpy_interaction.hpp
            eigenpy::HardenCopyswap<T>();  // null src on in-place byteswap — see eigenpy_interaction.hpp

            // casts before ufunc loops — see the note in ExposeFloat.

            // you can safely convert from integer types to Complex's, there's no loss possible
            eigenpy::registerCast<long,T>(true);
            eigenpy::registerCast<int,T>(true);
            eigenpy::registerCast<int64_t,T>(true);

            // you can never convert TO integer types from Complex, so these are commented out.
            // do not comment them in.
            // eigenpy::registerCast<T,long>(false);
            // eigenpy::registerCast<T,int>(false);
            // eigenpy::registerCast<T,int64_t>(false);

            // these conversions are unsafe.  you can, but you probably shouldn't
            eigenpy::registerCast<T,double>(false);
            eigenpy::registerCast<double,T>(false);
            // complex128 -> complex_mp, as double -> complex_mp: arr.astype(complex_mp) keeps each
            // double's binary value, at the current precision (eigenpy::cast specialization in
            // eigenpy_interaction.hpp).  Unsafe, like the double cast.
            eigenpy::registerCast<std::complex<double>,T>(false);
            // explicit down-conversion arr.astype(complex) — unsafe, you consciously truncate
            eigenpy::registerCast<T,std::complex<double>>(false);

            // it's ok to convert from variable precision Float to Complex, that's ok!
            eigenpy::registerCast<real_mp,T>(true);

            eigenpy::registerUfunct_without_comparitors<T>();
            eigenpy::RegisterComplexParts<T, real_mp>(); // ndarray .real / .imag (#307, ADR-0122)

            IMPLICITLY_CONVERTIBLE(int,T);
            IMPLICITLY_CONVERTIBLE(long,T);
            IMPLICITLY_CONVERTIBLE(int64_t,T);

            // this is a general python conversion, not an eigenpy conversion.  it's ok to convert from reals to complexes.
            IMPLICITLY_CONVERTIBLE(real_mp,T);

            // BUT!!
            // do not allow implicit conversion, because it is a potential source of problems.
            // because 0.1 as a float64 does NOT convert to 0.1 as a variable precision number.
            // the user should use strings to guarantee matching.
            // that is, leave commented-out.  silviana, 2026.04.14
            // IMPLICITLY_CONVERTIBLE(double,T);

            eigenpy::EigenToPyConverter<Vec<T>>::registration();
            bertini::python::RegisterMatrixToNumpy<T>();   // matrices stay 2-D (#566, ADR-0104)
            eigenpy::EigenFromPyConverter<Vec<T>>::registration();
            eigenpy::EigenFromPyConverter<Mat<T>>::registration();

            eigenpy::exposeType<T>();
            eigenpy::exposeType<T, Eigen::RowMajor>();

            // the precision get/set free functions (vectors & matrices, complex & real) live in
            // ExposeFreeNumFns, so they are registered once rather than per scalar type.

            boost::python::def("default_align_bytes", &get_default_align);

        }

        void ExportMpfr()
        {
            scope current_scope;
            std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
            new_submodule_name.append(".multiprec");
            object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
            current_scope.attr("multiprec") = new_submodule;
            scope new_submodule_scope = new_submodule;



            ExposeInt();
            ExposeFloat();
            ExposeRational();
            ExposeComplex();

            ExposeFreeNumFns();
        };


#undef IMPLICITLY_CONVERTIBLE

    } //namespace python
} // namespace bertini
