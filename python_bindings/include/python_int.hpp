//This file is part of Bertini 2.
//
//python/python_int.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/python_int.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/python_int.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/python_int.hpp:  a Python int of any size as a GMP integer, exactly.

#pragma once
#ifndef BERTINI_PYTHON_INT_HPP
#define BERTINI_PYTHON_INT_HPP

#include "python_common.hpp"

#include <gmp.h>

#include <string>

namespace bertini{
    namespace python{

        /**
        \brief The GMP integer a Python int is, exactly, whatever its size.

        A Python int has no fixed size, and a constructor bound as taking a C `int` or `long`
        refuses one that does not fit (`OverflowError`).  A constructor that takes a
        `boost::python::long_` and calls this accepts them all.

        An int that fits a machine word is converted directly.  A larger one goes through its
        bytes (`int.to_bytes`, then `mpz_import`), not through its decimal digits: producing the
        digits is quadratic in their number, and CPython refuses to produce more than 4300 of them
        (`sys.set_int_max_str_digits`).

        \param n A Python int (a bool is one).
        \return The same integer.
        */
        inline bertini::mpz_int MpzFromPythonInt(boost::python::long_ const& n)
        {
            int overflow = 0;
            const long long small = PyLong_AsLongLongAndOverflow(n.ptr(), &overflow);
            if (!overflow)
            {
                if (small == -1 && PyErr_Occurred())
                    boost::python::throw_error_already_set();
                return bertini::mpz_int(small);
            }

            const bool negative = overflow < 0;
            const boost::python::object magnitude = negative
                ? boost::python::object(boost::python::handle<>(PyNumber_Negative(n.ptr())))
                : boost::python::object(n);
            const Py_ssize_t num_bits = boost::python::extract<Py_ssize_t>(magnitude.attr("bit_length")());
            const boost::python::object bytes = magnitude.attr("to_bytes")((num_bits + 7) / 8, "little");

            char* data = nullptr;
            Py_ssize_t size = 0;
            if (PyBytes_AsStringAndSize(bytes.ptr(), &data, &size) != 0)
                boost::python::throw_error_already_set();

            bertini::mpz_int result;
            // least significant byte first, one byte per word, no nail bits
            mpz_import(result.backend().data(), static_cast<size_t>(size), -1, 1, 0, 0, data);
            return negative ? bertini::mpz_int(-result) : result;
        }


        /**
        \brief Whether `o` is an integer of any kind Python knows (an int, a bool, a numpy integer:
        anything with `__index__`), and if so its value, exactly.

        A constructor's last-resort overload uses it, so that a numpy integer, which no typed
        overload takes, is read exactly rather than refused or passed through a double.

        \param o The object.
        \param[out] value Its value, when it is an integer.
        \return Whether it is.
        */
        inline bool IndexValue(boost::python::object const& o, bertini::mpz_int& value)
        {
            if (!PyIndex_Check(o.ptr()))
                return false;
            const boost::python::long_ as_int{boost::python::handle<>(PyNumber_Index(o.ptr()))};
            value = MpzFromPythonInt(as_int);
            return true;
        }


        /**
        \brief Raise the TypeError a constructor gives for an argument it cannot take, in a sentence.

        Without a last-resort overload, Boost.Python answers with its list of C++ signatures.

        \param type The class being constructed, as Python spells it.
        \param takes What it takes, as a phrase ("an int, a float, a string, or ...").
        \param o The argument it was given.
        */
        [[noreturn]] inline void RefuseConstructorArgument(char const* type, char const* takes, boost::python::object const& o)
        {
            const std::string given = boost::python::extract<std::string>(o.attr("__class__").attr("__name__"));
            PyErr_SetString(PyExc_TypeError, (std::string(type) + "() takes " + takes + ", not a " + given).c_str());
            boost::python::throw_error_already_set();
            throw;   // unreachable: throw_error_already_set throws
        }


        /**
        \brief The Python int a GMP integer is, exactly, whatever its size.

        The other direction of MpzFromPythonInt, and for the same reasons through the bytes
        (`mpz_export`, then `int.from_bytes`) when the value does not fit a machine word: CPython
        refuses to read an int from more than 4300 decimal digits.

        \param n The integer.
        \return A Python int equal to it.
        */
        inline boost::python::object PythonIntFromMpz(bertini::mpz_int const& n)
        {
            mpz_srcptr z = n.backend().data();
            if (mpz_fits_slong_p(z))
                return boost::python::object(boost::python::handle<>(PyLong_FromLong(mpz_get_si(z))));

            // the magnitude, least significant byte first
            std::string bytes((mpz_sizeinbase(z, 2) + 7) / 8, '\0');
            size_t written = 0;
            mpz_export(&bytes[0], &written, -1, 1, 0, 0, z);

            const boost::python::object int_type(boost::python::handle<>(boost::python::borrowed(reinterpret_cast<PyObject*>(&PyLong_Type))));
            const boost::python::object as_bytes(boost::python::handle<>(PyBytes_FromStringAndSize(bytes.data(), static_cast<Py_ssize_t>(written))));
            const boost::python::object magnitude = int_type.attr("from_bytes")(as_bytes, "little");
            if (mpz_sgn(z) < 0)
                return boost::python::object(boost::python::handle<>(PyNumber_Negative(magnitude.ptr())));
            return magnitude;
        }

    }
}

#endif
