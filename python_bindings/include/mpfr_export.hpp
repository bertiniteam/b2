//This file is part of Bertini 2.
//
//python/mpfr_export.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/mpfr_export.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/mpfr_export.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.
//

//  python/mpfr_export.hpp:  Header file for exposing all multiprecision data types, those from boost and bertini::complex.

#pragma once
#ifndef BERTINI_PYTHON_MPFR_EXPORT_HPP
#define BERTINI_PYTHON_MPFR_EXPORT_HPP

#include <type_traits>

#include "python_common.hpp"
#include "eigenpy_interaction.hpp"

namespace bertini{
    namespace python{

        using namespace boost::python;


        void ExportMpfr();

        /**
         \brief Exposes  precision
        */
        /// Raise Python's ZeroDivisionError when T is an exact rational and `divisor` is zero: GMP's
        /// "Division by zero" reached Python as a RuntimeError.  A floating-point T divides by zero
        /// as MPFR does, to an infinity.
        template<typename T, typename D>
        inline void RefuseExactZeroDivisor(D const& divisor)
        {
            if constexpr (std::is_same<T, mpq_rational>::value)
                if (divisor == 0)
                {
                    PyErr_SetString(PyExc_ZeroDivisionError, "division by zero");
                    boost::python::throw_error_already_set();
                }
        }

        /// Raise the ValueError for a negative power of an int_mp, which is not an integer.
        inline void RefuseNegativeIntegerPower()
        {
            PyErr_SetString(PyExc_ValueError, "a negative power of an int_mp is not an integer: "
                            "write rational_mp(n) ** -k for the exact fraction");
            boost::python::throw_error_already_set();
        }


        template<typename T>
        class PrecisionVisitor: public def_visitor<PrecisionVisitor<T>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;
        private:

            unsigned (T::*get_prec)() const= &T::precision; // return type needs to be PrecT
            void (T::*set_prec)(unsigned) = &T::precision;
        };



        /**
         \brief Exposes str, repr, and precision
        */
        template<typename T>
        class RealStrVisitor: public def_visitor<RealStrVisitor<T>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;
        private:

            static std::string __str__(const object& obj)
            {
                std::ostringstream oss;
                T self=extract<T>(obj)();
                std::stringstream ss;
                ss << self;
                return ss.str();
            };

            static std::string __repr__(const object& obj)
            {
                std::ostringstream oss;
                T self=extract<T>(obj)();
                std::stringstream ss;
                ss << self.str(0,std::ios::scientific);
                return ss.str();
            };
        };



        /**
         \brief Exposes == and != for homogeneous comparison
        */
        template<typename T>
        class EqualitySelfVisitor: public def_visitor<EqualitySelfVisitor<T>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;
        private:
        };

        /**
         \brief Exposes == and != for inhomogeneous comparison
        */
        template<typename T, typename S>
        class EqualityVisitor: public def_visitor<EqualityVisitor<T,S>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;
        private:
        };

        /**
         \brief Exposes +, - and *
        */
        template<typename T, typename S>
        class RingVisitor: public def_visitor<RingVisitor<T, S> >
        {
            static_assert(!std::is_same<T,S>::value, "RingVisitor is to define T-S operations.  for T-T operations, use RingSelfVisitor");
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;


        private:
            static T __add__(const T& a, const S& b){ return a+b; };
            static T __radd__(const T& b, const S& a){ return a+b; };
            static T __iadd__(const T& a, const S& b){ return a+b; };   // a new value: see the note at RingSelfVisitor

            static T __sub__(const T& a, const S& b){ return a-b; };
            static T __rsub__(const T& b, const S& a){ return a-b; };
            static T __isub__(const T& a, const S& b){ return a-b; };

            static T __mul__(const T& a, const S& b){ return a*b; };
            static T __rmul__(const T& b, const S& a){ return a*b; };
            static T __imul__(const T& a, const S& b){ return a*b; };
        }; // RingVisitor

        /**
         \brief Exposes +, - and *
        */
        template<typename T>
        class RingSelfVisitor: public def_visitor<RingSelfVisitor<T> >
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;


        private:
            static T __add__(const T& a, const T& b){ return a+b; };
            // The in-place operators return a new value and leave the old one alone, as Python's numbers
            // do: they changed the value in place, so after b = a; a += 1, b had changed too, and a
            // number used as a dictionary key changed under it.
            static T __iadd__(const T& a, const T& b){ return a+b; };

            static T __sub__(const T& a, const T& b){ return a-b; };
            static T __isub__(const T& a, const T& b){ return a-b; };

            static T __mul__(const T& a, const T& b){ return a*b; };
            static T __imul__(const T& a, const T& b){ return a*b; };

            static T __neg__(const T& a){ return -a; };
        }; // RingSelfVisitor

        /**
         \brief Exposes +, - and *
        */
        template<typename T>
        class RealFreeVisitor: public def_visitor<RealFreeVisitor<T> >
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;


        private:
            static T __abs__(T const& x){ return abs(x);}
        }; // RingSelfVisitor



        /**
         \brief Exposes +,-,*,/
        */
        template<typename T, typename S>
        class FieldVisitor: public def_visitor<FieldVisitor<T, S> >
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;


        private:
            static T __div__(const T& a, const S& b){ RefuseExactZeroDivisor<T>(b); return a/b; };
            static T __rdiv__(const T& b, const S& a){ RefuseExactZeroDivisor<T>(b); return a/b; };
            static T __idiv__(const T& a, const S& b){ RefuseExactZeroDivisor<T>(b); return a/b; };
        }; // FieldVisitor

        template<typename T>
        class FieldSelfVisitor: public def_visitor<FieldSelfVisitor<T> >
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;


        private:
            static T div(const T& a, const T& b){ RefuseExactZeroDivisor<T>(b); return a/b; };
            static T idiv(const T& a, const T& b){ RefuseExactZeroDivisor<T>(b); return T(a/b); };
        }; // FieldSelfVisitor



        template<typename T, typename S>
        class PowVisitor: public def_visitor<PowVisitor<T,S>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:
            // NOTE: for the PowVisitor<T,int> instantiation this emits a single
            // -Wsign-conversion (int->unsigned) warning. It is left intentionally:
            // the natural pow(a,b) is correct for every (T,S) instantiation here,
            // including negative integer exponents (e.g. a**-2). Forcing the
            // exponent to unsigned silences the warning but breaks negative
            // exponents; promoting it to T fails to compile for the complex T.
            static T __pow__(const T& a, const S& b)
            {
                // an int_mp's power takes an unsigned exponent: a negative one wrapped around to a
                // huge power and killed the interpreter (SIGSEGV)
                if constexpr (std::is_same<T, mpz_int>::value && std::is_integral<S>::value)
                    if (b < 0)
                        RefuseNegativeIntegerPower();
                using std::pow; using boost::multiprecision::pow; return pow(a,b);
            };
        };


        template<typename T, typename S>
        class GreatLessVisitor: public def_visitor<GreatLessVisitor<T,S>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:

        };


        template<typename T>
        class GreatLessSelfVisitor: public def_visitor<GreatLessSelfVisitor<T>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:

        };



        template<typename T>
        class TranscendentalVisitor: public def_visitor<TranscendentalVisitor<T>>
        {
            friend class ::boost::python::def_visitor_access;
        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

        private:

            static T __log__(T const& x){ return log(x);}
            static T __exp__(T const& x){ return exp(x);}
            static T __sqrt__(T const& x){ return sqrt(x);}

            static T __sin__(T const& x){ return sin(x);}
            static T __cos__(T const& x){ return cos(x);}
            static T __tan__(T const& x){ return tan(x);}

            static T __asin__(T const& x){ return asin(x);}
            static T __acos__(T const& x){ return acos(x);}
            static T __atan__(T const& x){ return atan(x);}

            static T __sinh__(T const& x){ return sinh(x);}
            static T __cosh__(T const& x){ return cosh(x);}
            static T __tanh__(T const& x){ return tanh(x);}

            static T __asinh__(T const& x){ return asinh(x);}
            static T __acosh__(T const& x){ return acosh(x);}
            static T __atanh__(T const& x){ return atanh(x);}
        };

        /**
         \brief Exposes complex-specific things
         */
        template<typename T>
        class ComplexVisitor: public def_visitor<ComplexVisitor<T>>
        {
            friend class ::boost::python::def_visitor_access;

        public:
            template<class PyClass>
            void visit(PyClass& cl) const;

            using RealT = typename NumTraits<T>::Real;

        private:
            static void set_real(T &c, real_mp const& r) { c.real(r);}
            static RealT get_real(T const&c) { return c.real();}

            static void set_imag(T &c, RealT const& r) { c.imag(r);}
            static RealT get_imag(T const&c) { return c.imag();}

            static RealT __abs__(T const& x){ return abs(x);}


            static std::string __str__(const object& obj)
            {
                std::ostringstream oss;
                T self=extract<T>(obj)();
                std::stringstream ss;
                ss << self;
                return ss.str();
            }

            static std::string __repr__(const object& obj)
            {
                std::ostringstream oss;
                T self=extract<T>(obj)();
                std::stringstream ss;
                ss << "(" << real(self).str(0,std::ios::scientific) << ", " << imag(self).str(0,std::ios::scientific) << ")";
                return ss.str();
            }

        };


    }
}



#endif
