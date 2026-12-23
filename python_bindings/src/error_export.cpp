//This file is part of Bertini 2.
//
//python/error_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/error_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/error_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/error_export.cpp:  b2's exception types as Python exception classes (ADR-0093).

#include "error_export.hpp"

#include <bertini2/common/error.hpp>
#include <bertini2/detail/observable.hpp>
#include <boost/python/exception_translator.hpp>

#include <string>
#include <vector>

namespace bertini{
    namespace python{

namespace {

struct ErrorClass
{
    bool (*is_a)(Error const&);
    PyObject* python_class;     // kept for the life of the process
};

// The derived types; what is none of them is the base.
std::vector<ErrorClass>& ErrorClasses()
{
    static std::vector<ErrorClass> classes;
    return classes;
}

PyObject* base_class = nullptr;

// Named as part of `bertini`, where users find it, and where unpickling an error looks for it.
PyObject* MakeClass(char const* name, char const* doc, PyObject* bases)
{
    PyObject* const made = PyErr_NewExceptionWithDoc((std::string("bertini.") + name).c_str(), doc, bases, nullptr);
    if (!made)
        throw_error_already_set();
    scope().attr(name) = object(handle<>(borrowed(made)));
    return made;
}

// Also a `builtin`, the exception Python code would expect; null for none.
template<typename ErrorT>
void ExportError(char const* name, PyObject* builtin, char const* doc)
{
    handle<> const bases(builtin ? PyTuple_Pack(2, base_class, builtin) : PyTuple_Pack(1, base_class));
    ErrorClasses().push_back({[](Error const& e){ return dynamic_cast<ErrorT const*>(&e) != nullptr; },
                              MakeClass(name, doc, bases.get())});
}

void Raise(Error const& e)
{
    for (auto const& c : ErrorClasses())
        if (c.is_a(e))
        {
            PyErr_SetString(c.python_class, e.what());
            return;
        }
    PyErr_SetString(base_class, e.what());
}

} // namespace


void ExportErrors()
{
    base_class = MakeClass("Error",
        "The base of every exception class of bertini's own.  A RuntimeError.  An index outside its "
        "range is an IndexError instead.", PyExc_RuntimeError);

    ExportError<InvalidArgument>("InvalidArgument", PyExc_ValueError,
        "An argument cannot be right, such as a point of the wrong size: pass a different one.  "
        "Also a ValueError.");
    ExportError<InvalidOperation>("InvalidOperation", nullptr,
        "The arguments are fine, but this object does not allow this call in the state it is in, "
        "such as patching a system that is not homogenized: do something else to the object first, "
        "or use another.");
    ExportError<UnsuitableSystem>("UnsuitableSystem", PyExc_ValueError,
        "The mathematics does not fit: a system that is not square, not polynomial, under-determined "
        "or rank-deficient, given to an algorithm that needs it otherwise.  Use a different system "
        "or method.  Also a ValueError.");
    ExportError<ParseError>("ParseError", PyExc_ValueError,
        "Text or a file does not say what it should: an input file, JSON, a record.  Also a ValueError.");
    ExportError<NotSupported>("NotSupported", PyExc_NotImplementedError,
        "A sensible request that bertini cannot do yet.  Also a NotImplementedError.");
    ExportError<InternalError>("InternalError", nullptr,
        "A bug in bertini: something that no input should be able to cause.  Please report it.");
    ExportError<NumericalError>("NumericalError", PyExc_ArithmeticError,
        "The computation failed on these numbers.  In a solve it does not get this far: it fails "
        "its path only, as SuccessCode.NumericalError.  Also an ArithmeticError.");
    ExportError<IncompatibleObserver>("IncompatibleObserver", PyExc_TypeError,
        "An observer was added to an object it cannot observe.  Also a TypeError.");

    register_exception_translator<Error>(&Raise);
}

}} // namespaces
