//This file is part of Bertini 2.
//
//python/generic_observable.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/generic_observable.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/generic_observable.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/generic_observable.hpp:  source file for exposing trackers to python.

#pragma once
#include "python_common.hpp"
#include <bertini2/detail/observable.hpp>

namespace bertini{
    namespace python{

template <typename ObsT>
class ObservableVisitor : public def_visitor<ObservableVisitor<ObsT>>
{
    friend class ::boost::python::def_visitor_access;

    // An owning pointer to a Python observer.  It has to own the Python object, whose Observe() is
    // what runs.  The pointer Boost.Python makes does that too, but lets go without the GIL, and
    // an observer that unsubscribes lets go during a solve, when the GIL is released (#584).
    static std::shared_ptr<AnyObserver> OwnedWithTheGIL(object const& obs, AnyObserver* observer)
    {
        PyObject* const python_object = boost::python::incref(obs.ptr());
        return std::shared_ptr<AnyObserver>(observer, [python_object](AnyObserver*)
        {
            if (!Py_IsInitialized())
                return;   // the interpreter has gone, and the object with it
            ScopedGILAcquire acquire_gil;
            Py_DECREF(python_object);
        });
    }

    static void AddObserver(object& obj, object& obs)
    {
        ObsT& self=extract<ObsT&>(obj)();
        // Prefer the owning (shared_ptr) overload so the observable co-owns the
        // python observer: a user can attach one and drop their reference without
        // the observable dangling -- the expired observer is pruned on the next
        // dispatch.  Fall back to the non-owning overload for the rare observer
        // that isn't held by a shared_ptr.
        extract<std::shared_ptr<AnyObserver>> as_shared(obs);
        if (as_shared.check())
            self.AddObserver(OwnedWithTheGIL(obs, as_shared().get()));
        else
        {
            AnyObserver& observer=extract<AnyObserver&>(obs)();
            self.AddObserver(observer);
        }
    };

    static void RemoveObserver(object& obj, object& obs)
    {
        ObsT& self=extract<ObsT&>(obj)();
        AnyObserver& observer=extract<AnyObserver&>(obs)();
        self.RemoveObserver(observer);
    };

public:

    template<class PyClass>
    void visit(PyClass& cl) const{
        cl
        .def("add_observer",    &ObservableVisitor::AddObserver, (arg("self"),arg("observer")) , "Attach an observer to this observable object")
        .def("remove_observer", &ObservableVisitor::RemoveObserver, (arg("self"),arg("observer")) , "Remove an observer to this observable object")
        ;
    }
};


}} // namespaces
