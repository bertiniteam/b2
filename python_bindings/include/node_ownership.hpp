//This file is part of Bertini 2.
//
//python/node_ownership.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/node_ownership.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/node_ownership.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/node_ownership.hpp:  what C++ holds when Python hands it an expression node

#pragma once
#ifndef BERTINI_PYTHON_NODE_OWNERSHIP_HPP
#define BERTINI_PYTHON_NODE_OWNERSHIP_HPP

#include "python_common.hpp"
#include "function_tree_export.hpp"

#include <type_traits>

namespace bertini{
    namespace python{

        /**
        \brief The converter from a Python node to a `std::shared_ptr<T>` that owns the node itself.

        Boost.Python's own converter makes a pointer that owns the Python object around the node, and
        lets go of it by decrementing that object's reference count.  C++ drops nodes whenever it
        likes, including inside a solve, which runs without the GIL, and touching a reference count
        there crashes Python (#584).  A node already shares ownership of itself, so C++ takes a share of
        that and Python is not involved.

        \tparam T A node type, abstract or concrete.
        */
        // Not a deleter that acquires the GIL: nodes are destroyed on worker threads and under b2's own
        // locks, where waiting for the GIL can deadlock.  See ADR-0087.
        template<typename T>
        struct NodeFromPython
        {
            static_assert(std::is_base_of<node::Node, T>::value, "only a node shares ownership of itself");

            /// \brief Put this converter ahead of the one that class_ registered; call after it.
            static void Register()
            {
                boost::python::converter::registry::insert(&Convertible, &Construct,
                    boost::python::type_id<std::shared_ptr<T>>(),
                    &boost::python::converter::expected_from_python_type_direct<T>::get_pytype);
            }

        private:

            static void* Convertible(PyObject* source)
            {
                if (source == Py_None)
                    return source;
                return boost::python::converter::get_lvalue_from_python(source,
                            boost::python::converter::registered<T>::converters);
            }

            static void Construct(PyObject* source, boost::python::converter::rvalue_from_python_stage1_data* data)
            {
                using StorageT = boost::python::converter::rvalue_from_python_storage<std::shared_ptr<T>>;
                void* const storage = reinterpret_cast<StorageT*>(data)->storage.bytes;

                if (data->convertible == source)   // None
                    new (storage) std::shared_ptr<T>();
                else
                {
                    T* const node = static_cast<T*>(data->convertible);
                    new (storage) std::shared_ptr<T>(node->shared_from_this(), node);
                }
                data->convertible = storage;
            }
        };


        /// \brief Register NodeFromPython for each of these node types.
        template<typename... NodeTs>
        void OwnNodesThemselves()
        {
            (NodeFromPython<NodeTs>::Register(), ...);
        }

        /// \brief Register NodeFromPython for every node type Python can see; call after they are exported.
        // A node type left out keeps Boost.Python's converter, and the crash.
        // python/test/classes/object_lifetimes_test.py checks every type that Python knows.
        inline void OwnEveryNodeItself()
        {
            using namespace node;
            OwnNodesThemselves<
                Node, Symbol, NamedSymbol, Number,
                Complex, special_number::Pi, special_number::E, Integer, Rational, Variable, Differential,
                Operator, UnaryOperator, NaryOperator, TrigOperator,
                SumOperator, NegateOperator, MultOperator, PowerOperator, IntegerPowerOperator,
                SqrtOperator, ExpOperator, LogOperator,
                SinOperator, CosOperator, TanOperator, ArcSinOperator, ArcCosOperator, ArcTanOperator,
                NamedExpression>();
        }

    }
}

#endif
