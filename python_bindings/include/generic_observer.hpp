//This file is part of Bertini 2.
//
//python/generic_observer.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/generic_observer.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/generic_observer.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/generic_observer.hpp:  source file for exposing trackers to python.

#pragma once
#include "python_common.hpp"
#include <bertini2/detail/observer.hpp>

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <sstream>
#include <string>

namespace bertini{
    namespace python{

// Wrapper struct to allow derived classes to overide methods in python
template<typename ObsT>
struct ObserverWrapper : ObsT, wrapper<ObsT>
{

    // Use boost::ref so Boost.Python's to_python_indirect path is taken,
    // which uses RTTI to find the most-derived registered event type and
    // enables isinstance() checks in Python.  The const_cast is safe: events
    // are short-lived temporaries and Python only reads them during the call.
    //
    // Lifetime contract (see AnyEvent in detail/events.hpp): the python `event`
    // object handed to Observe() is only valid for the duration of the call.
    // A python observer must read what it needs and copy the values out (e.g.
    // into numpy/lists) before returning; it must NOT stash the event object,
    // `event.tracker()`, or anything they return for use after Observe() ends.
    //
    // Return-value translation: python observers conventionally return None
    // (their Observe() just does side effects), which we map to KeepObserving so
    // existing observers keep working.  An observer that wants to self-detach can
    // `return bertini.ObserveResult.Unsubscribe`.
    ObserveResult Observe(AnyEvent const& e) override {
        // A threaded solve releases the GIL and fires events from C++ worker threads; re-acquire
        // the GIL before touching any Python object.  Safe on the main thread too (serial solve).
        ScopedGILAcquire acquire_gil;
        try
        {
            object result = this->get_override("Observe")(boost::ref(const_cast<AnyEvent&>(e)));
            if (result.is_none())
                return ObserveResult::KeepObserving;
            extract<ObserveResult> as_result(result);
            if (as_result.check())
                return as_result();
            return ObserveResult::KeepObserving;
        }
        catch (error_already_set const&)
        {
            throw PythonError::Take();
        }
    }

}; // re: ObserverWrapper

/**
The deleter of a shared pointer to an observer that a Python object owns.  The pointer keeps the
Python object alive, and lets it go with the GIL held, since the last holder may be a solve that
has released it (#584).
*/
struct OwnedByPythonObject
{
    PyObject* python_object;  ///< The Python object, which this holds a reference to.

    /// Let go of the Python object; the observer is part of it and goes with it.
    void operator()(AnyObserver*) const
    {
        if (!Py_IsInitialized())
            return;   // the interpreter has gone, and the object with it
        ScopedGILAcquire acquire_gil;
        Py_DECREF(python_object);
    }
};

/// A shared pointer to the observer in a Python object, which keeps that Python object alive.  Call with the GIL held.
inline std::shared_ptr<AnyObserver> ObserverOwnedByPython(object const& python_observer)
{
    AnyObserver& observer = extract<AnyObserver&>(python_observer)();
    return std::shared_ptr<AnyObserver>(&observer, OwnedByPythonObject{ boost::python::incref(python_observer.ptr()) });
}

/// The Python object of an observer: the very object it was made as, if Python made it.  Call with the GIL held.
inline object PythonObjectOfObserver(std::shared_ptr<AnyObserver> const& observer)
{
    if (auto const* owner = std::get_deleter<OwnedByPythonObject>(observer))
        return object(handle<>(borrowed(owner->python_object)));
    return object(observer);
}

/**
Hold a Python object where C++ may copy and destroy the holder without the GIL, as a std::function
kept by a solver is: the count that copies touch is the shared pointer's, and the Python object is
let go with the GIL held.  Call with the GIL held.
*/
inline std::shared_ptr<object> HeldPythonObject(object const& python_object)
{
    return std::shared_ptr<object>(new object(python_object), [](object* held)
    {
        if (!Py_IsInitialized())
            return;
        ScopedGILAcquire acquire_gil;
        delete held;
    });
}

/// Run something that touches Python, from any thread: with the GIL, and with a Python error turned into a PythonError.
template<typename F>
auto WithPython(F&& f) -> decltype(f())
{
    ScopedGILAcquire acquire_gil;
    try
    {
        return f();
    }
    catch (error_already_set const&)
    {
        throw PythonError::Take();
    }
}

/**
Gives an observer class that has a serialize member the two methods by which Python sends one
between the ranks of an MPI solve: __getstate__, its state as bytes, and __setstate__, which reads
those bytes into a fresh one.  What crosses is what the C++ class itself would send (ADR-0094).
*/
template<typename ObsT>
struct SendableObserverVisitor : public def_visitor<SendableObserverVisitor<ObsT>>
{
    friend class ::boost::python::def_visitor_access;

    static object GetState(ObsT const& observer)
    {
        std::ostringstream bytes(std::ios::binary);
        {
            boost::archive::binary_oarchive archive(bytes);
            archive << observer;
        }
        std::string const written = bytes.str();
        return object(handle<>(PyBytes_FromStringAndSize(written.data(), static_cast<Py_ssize_t>(written.size()))));
    }

    static void SetState(ObsT& observer, object const& state)
    {
        char* data = nullptr;
        Py_ssize_t size = 0;
        if (PyBytes_AsStringAndSize(state.ptr(), &data, &size) != 0)
            throw_error_already_set();
        std::istringstream bytes(std::string(data, static_cast<std::size_t>(size)), std::ios::binary);
        boost::archive::binary_iarchive archive(bytes);
        archive >> observer;
    }

    template<class PyClass>
    void visit(PyClass& cl) const
    {
        cl
        .def("__getstate__", &GetState, "what this observer has gathered, as bytes")
        .def("__setstate__", &SetState, "read what another of these gathered, from its bytes")
        ;
    }
};

void ExportObserver();

}} // namespaces
