//This file is part of Bertini 2.
//
//python/symbol_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/symbol_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/symbol_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/symbol_export.cpp:  Source file for exposing symbol nodes to python.




#include <stdio.h>

#include "symbol_export.hpp"
#include "python_int.hpp"



namespace bertini{
    namespace python{

        template<typename NodeBaseT>
        template<class PyClass>
        void NamedSymbolVisitor<NodeBaseT>::visit(PyClass& cl) const
        {
            cl
            .add_property("name",
                make_function(getname, return_value_policy<copy_const_reference>()),
                setname)
            ;
        }


        template<typename NodeBaseT>
        template<class PyClass>
        void RationalVisitor<NodeBaseT>::visit(PyClass& cl) const
        {
            cl
            .def("rand",        &NodeBaseT::template Rand<16>)
            .def("rand_real",   &NodeBaseT::template RandReal<16>)
            .staticmethod("rand")
            .staticmethod("rand_real")
            ;
        }




        template<typename NodeBaseT>
        template<class PyClass>
        void VariableVisitor<NodeBaseT>::visit(PyClass& /*cl*/) const
        {
            // Variables no longer carry a value: evaluation is through the SLP (System.eval /
            // Node.eval), so there is no longer a set_current_value to bind.
        }


        template<typename NodeBaseT>
        template<class PyClass>
        void DifferentialVisitor<NodeBaseT>::visit(PyClass& cl) const
        {
            cl
            // shared_ptr<Variable const> has no registered python class; cast away const
            // and return by value so the conversion (and downcast) machinery applies
            .def("get_variable", +[](NodeBaseT const& d) { return std::const_pointer_cast<Variable>(d.GetVariable()); }, (arg("self")), "the variable this differential is with respect to")
            ;
        }




        void ExportSymbols()
        {
            scope current_scope;
            std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
            new_submodule_name.append(".symbol");
            object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
            current_scope.attr("symbol") = new_submodule;

            scope new_submodule_scope = new_submodule;


            // Symbol class
            class_<Symbol, boost::noncopyable, bases<Node>, std::shared_ptr<Symbol> >("AbstractSymbol", no_init)
            ;

            // NamedSymbol class
            class_<NamedSymbol, boost::noncopyable, bases<Symbol>, std::shared_ptr<NamedSymbol> >("AbstractNamedSymbol", no_init)
            .def(NamedSymbolVisitor<NamedSymbol>())
            ;

            // Number class
            class_<Number, boost::noncopyable, bases<Symbol>, std::shared_ptr<Number> >("AbstractNumber", no_init)
            ;

            // Complex class -- a complex-number literal node (NOT a real "float"): it stores a full
            // arbitrary-precision complex value; a real literal is the zero-imaginary special case.
            // Construct from one argument (the real part, or a multiprec value) or two (real, imag).
            // Prefer Integer/Rational for exact coefficients -- they are faster and need no stored sample.
            class_<Complex, bases<Number>, std::shared_ptr<Complex> >("Complex",
                "A complex-number literal node in an expression tree.  Holds a full arbitrary-precision "
                "complex value (a real literal is just zero imaginary part).  Build it as Complex(real) "
                "or Complex(real, imag) from exact strings/multiprec values; prefer Integer or Rational "
                "for exact non-irrational coefficients.", no_init)
            .def("__init__", make_constructor(&Complex::template Make<real_mp const&, real_mp const&>))
            .def("__init__", make_constructor(&Complex::template Make<std::string const&>))
            .def("__init__", make_constructor(&Complex::template Make<std::string const&, std::string const&>))
            .def("__init__", make_constructor(&Complex::template Make<std::string const&, std::string const&, unsigned const&>),
                "Complex(real, imag, precision): the literal at a chosen precision (decimal digits), whatever the current default precision is -- what repr() of a complex constant emits, so eval(repr(c)) rebuilds c exactly.")
            .def("__init__", make_constructor(&Complex::template Make<complex_mp const&>))
            // Python ints of any size: they reached the real_mp pair through a C int and overflowed
            .def("__init__", make_constructor(+[](boost::python::long_ const& re) { return Complex::template Make<real_mp const&, real_mp const&>(real_mp(MpzFromPythonInt(re)), real_mp(0)); }))
            .def("__init__", make_constructor(+[](boost::python::long_ const& re, boost::python::long_ const& im) { return Complex::template Make<real_mp const&, real_mp const&>(real_mp(MpzFromPythonInt(re)), real_mp(MpzFromPythonInt(im))); }))
            .def("value", &Complex::GetValue, return_value_policy<copy_const_reference>(), "the literal value this node represents, at its stored (highest) precision")
            ;


            // Pi class
            // no longer a NamedSymbol in C++ (it's a Number + the Named capability),
            // so .name is bound directly rather than inherited from AbstractNamedSymbol
            class_<special_number::Pi, bases<Number>, std::shared_ptr<special_number::Pi> >("Pi", no_init)
            .def("__init__", make_constructor(&special_number::Pi::template Make<>))
            .def(NamedSymbolVisitor<special_number::Pi>())
            ;


            // E class
            class_<special_number::E, bases<Number>, std::shared_ptr<special_number::E> >("E", no_init)
            .def("__init__", make_constructor(&special_number::E::template Make<>))
            .def(NamedSymbolVisitor<special_number::E>())
            ;


            // Integer class
            class_<Integer, bases<Number>, std::shared_ptr<Integer> >("Integer",no_init)
            // The last resort, defined first so it is tried last: a numpy integer exactly, and
            // anything else refused in a sentence.
            .def("__init__", make_constructor(+[](boost::python::object const& o) {
                    mpz_int n;
                    if (!IndexValue(o, n))
                        RefuseConstructorArgument("Integer", "an int or a string of digits", o);
                    return Integer::template Make<mpz_int const&>(n);
                }))
            .def("__init__", make_constructor(&Integer::template Make<int const&>))
            .def("__init__", make_constructor(&Integer::template Make<mpz_int const&>))
            .def("__init__", make_constructor(&Integer::template Make<std::string const&>))
            // Registered after the others, so it is tried first for a Python int, which reached
            // the C `int` constructor and overflowed from 2**31 on (#638).
            .def("__init__", make_constructor(+[](boost::python::long_ const& n) { return Integer::template Make<mpz_int const&>(MpzFromPythonInt(n)); }))
            .def("value", &Integer::GetValue, return_value_policy<copy_const_reference>(), "the literal value this node represents")
            ;


            // Rational class
            class_<Rational, bases<Number>, std::shared_ptr<Rational> >("Rational", no_init)
            .def("__init__", make_constructor(&Rational::template Make<int const&>))
            .def("__init__", make_constructor(&Rational::template Make<int const&, int const&, int const&, int const&>))
            .def("__init__", make_constructor(&Rational::template Make<std::string const&>))
            .def("__init__", make_constructor(&Rational::template Make<std::string const&, std::string const&>))
            .def("__init__", make_constructor(&Rational::template Make<mpq_rational const&, mpq_rational const&>))
            // a Python int of any size, as for Integer (#638): tried before the C `int` constructor
            .def("__init__", make_constructor(+[](boost::python::long_ const& a, boost::python::long_ const& b, boost::python::long_ const& c, boost::python::long_ const& d) {
                    const mpz_int re_den = MpzFromPythonInt(b), im_den = MpzFromPythonInt(d);
                    if (re_den == 0 || im_den == 0)
                    {
                        PyErr_SetString(PyExc_ZeroDivisionError, "a Rational's denominators must not be zero");
                        boost::python::throw_error_already_set();
                    }
                    return Rational::template Make<mpq_rational const&, mpq_rational const&>(mpq_rational(MpzFromPythonInt(a), re_den), mpq_rational(MpzFromPythonInt(c), im_den));
                }))
            .def("__init__", make_constructor(+[](boost::python::long_ const& n) { return Rational::template Make<mpq_rational const&, mpq_rational const&>(mpq_rational(MpzFromPythonInt(n)), mpq_rational(0)); }))
            .def(RationalVisitor<Rational>())
            .def("from_decimal", &Rational::FromDecimal, (arg("text")),
                "The Rational a decimal numeral names, exactly: from_decimal('0.37') is 37/100, as the "
                "classic parser reads it.  Raises ParseError (a ValueError) for text that is not a "
                "decimal numeral, or whose exponent is beyond 10000.")
            .staticmethod("from_decimal")
            .def("value_real", &Rational::GetValueReal, return_value_policy<copy_const_reference>(), "the real part of the literal value this node represents")
            .def("value_imag", &Rational::GetValueImag, return_value_policy<copy_const_reference>(), "the imaginary part of the literal value this node represents")
            ;


            // Variable class
            class_<Variable, bases<NamedSymbol>, std::shared_ptr<Variable> >("Variable", no_init)
            .def("__init__", make_constructor(&Variable::template Make< std::string const& >))
            .def(VariableVisitor<Variable>())
            ;


            // Differential class
            class_<Differential, bases<NamedSymbol>,std::shared_ptr<node::Differential> >("Differential", no_init)
            .def("__init__", make_constructor(Differential::template Make<std::shared_ptr<Variable> const&,std::string const&>))
            .def(DifferentialVisitor<Differential>())
            ;

        };


    } //namespace python
} // namespace bertini
