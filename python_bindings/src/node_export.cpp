//This file is part of Bertini 2.
//
//python/node_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/node_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/node_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/node_export.cpp:  Source file for exposing Node class to python.

#include <stdio.h>
#include <sstream>


#include <boost/python/raw_function.hpp>

#include "node_export.hpp"
#include "python_int.hpp"
#include "bertini2/function_tree/canonical.hpp"
#include "bertini2/system/eval_expression.hpp"


namespace bertini{
    namespace python{

        // Wrapper struct to allow derived classes to overide methods in python
        struct NodeWrap : Node, wrapper<Node>
        {
            int DegreeImpl(std::shared_ptr<Variable> const& v) const override {return this->get_override("Degree")(v); }
            int Degree(VariableGroup const& vars) const {return this->get_override("Degree")(vars); }

            std::shared_ptr<Node> DifferentiateImpl(std::shared_ptr<Variable> const& v) const override {return this->get_override("Differentiate")(v); }

            std::vector<int> MultiDegree(VariableGroup const& vars) const {return this->get_override("MultiDegree")(vars); }

            std::shared_ptr<Node> Homogenized(VariableGroup const& vars, std::shared_ptr<Variable> const& homvar) const { return this->get_override("Homogenized")(vars, homvar); }

            bool IsHomogeneous(std::shared_ptr<Variable> const& v = nullptr) const {return this->get_override("IsHomogeneous")(v); }
            bool IsHomogeneous(VariableGroup const& vars) const {return this->get_override("IsHomogeneous")(vars); }

            bool IsPolynomial(std::shared_ptr<Variable> const&v = nullptr) const {return this->get_override("IsPolynomial")(v); }
            bool IsPolynomial(VariableGroup const&v) const {return this->get_override("IsPolynomial")(v); }



        }; // re: NodeWrap










        // Printing is a family, one member per audience (print_dialect.hpp, ADR-0059): str is
        // the readable Python spelling (** for powers), repr the exact one (eval in the bertini
        // namespace rebuilds an equal node at full precision), and to_classic() is Bertini 1's.
        static std::string NodeStr(std::shared_ptr<Node> const& self)  { return PrintPython(*self, false); }
        static std::string NodeRepr(std::shared_ptr<Node> const& self) { return PrintPython(*self, true); }
        static std::string NodeClassic(std::shared_ptr<Node> const& self) { return PrintClassic(*self); }

        // Equality is NODE IDENTITY.  Nodes are interned, so two handles on equal expressions
        // are handles on one node, and comparing the nodes is comparing the expressions:
        // Variable('x') made twice is one x.  Each call across the binding makes a new Python
        // wrapper, though, and Python's default == compares the wrappers, which said two
        // handles on the same node were different.  Anything that is not a node is left to
        // the other operand (NotImplemented), so `x == 1` is False rather than an error.
        static boost::python::object NodeSameAs(std::shared_ptr<Node> const& self, boost::python::object const& other, bool want_equal)
        {
            boost::python::extract<std::shared_ptr<Node>> as_node(other);
            if (other.is_none() || !as_node.check())
                return boost::python::object(boost::python::handle<>(boost::python::borrowed(Py_NotImplemented)));
            bool const same = self.get() == as_node().get();
            return boost::python::object(same == want_equal);
        }
        static boost::python::object NodeEq(std::shared_ptr<Node> const& self, boost::python::object const& other) { return NodeSameAs(self, other, true); }
        static boost::python::object NodeNe(std::shared_ptr<Node> const& self, boost::python::object const& other) { return NodeSameAs(self, other, false); }
        static long NodeHash(std::shared_ptr<Node> const& self) { return static_cast<long>(std::hash<Node const*>{}(self.get())); }

        template<typename NodeBaseT>
        template<class PyClass>
        void NodeVisitor<NodeBaseT>::visit(PyClass& cl) const
        {
            cl
            .def("degree", &Deg0, (arg("self")),"compute the algebraic degree of node in a function tree, with respect to all variables. returns one integer.  negative is non-algebraic.")
            .def("degree", Deg1, (arg("self"),arg("var")),"compute the algebraic degree of node in a function tree, with respect to a particular variable. returns one integer.  negative is non-algebraic.")
            .def("degree", Deg2, (arg("self"),arg("vars")),"compute the algebraic degree of node in a function tree, with respect to a variable group. returns one integer.  negative is non-algebraic.")
            .def("differentiate", Diff0, (arg("self")),"differentiate a node.  is with respect to all variables.  you get a Jacobian back, which represents derivatives wrt all variables simultaneously.")
            .def("differentiate", Diff1, (arg("self")),"differentiate a node with respect to one variable.  You get a regular old Node in a Function Tree back.")
            .def("differentiate", DiffN, (arg("self"),arg("var"),arg("count")),"differentiate a node with respect to one variable, `count` times (e.g. n.differentiate(x, 2) for the second partial).  count=0 returns the node itself.  You get a regular Node back.")
            .def("differentiate", DiffList, (arg("self"),arg("vars")),"differentiate a node with respect to each variable in `vars`, in sequence -- a mixed partial (e.g. n.differentiate([x, x, y])).  Repeated entries are allowed; an empty list returns the node itself.  You get a regular Node back.")
            .def("multidegree", &NodeBaseT::MultiDegree, (arg("self"),arg("vars")),"Compute an integer vector containing the degrees with respect to the variables in `vars`.  Negative entries indicate non-polynomiality")
            .def("homogenized", &NodeBaseT::Homogenized, (arg("self"),arg("vars"), arg("homvar")), "Return a NEW homogenized copy of this function tree (non-mutating) with respect to the variables in `vars` using the homogenizing variable `homvar`.  Degree-deficient terms are padded with powers of `homvar` so all terms share the same degree.  The original tree is left untouched.")
            .def("is_homogeneous", IsHom0,(arg("self")), "test if this Node is homogeneous with respect to all Variables.")
            .def("is_homogeneous", IsHom1,(arg("self"),arg("var")), "test if this Node is homogeneous with respect to Variable `var`.")
            .def("is_homogeneous", IsHom2,(arg("self"),arg("vars")), "test if this Node is homogeneous with respect to the Variables in `vars`.")
            .def("is_polynomial", IsPoly0,(arg("self")), "test if this Node is polynomial with respect to all Variables.")
            .def("is_polynomial", IsPoly1,(arg("self"),arg("var")), "test if this Node is polynomial with respect to Variable `var`.")
            .def("is_polynomial", IsPoly2,(arg("self"),arg("vars")), "test if this Node is polynomial with respect to Variables `vars`.")

            .def("__str__", &NodeStr, (arg("self")),
                "The readable Python spelling: powers as **, a complex constant as (re+im*I), every constant with all its digits.")
            .def("__repr__", &NodeRepr, (arg("self")),
                "The exact Python spelling: eval of it in the bertini namespace (with the variables bound) rebuilds an equal node at full precision -- real_mp('digits', precision) for a multiprecision real, Complex('re', 'im', precision) for a multiprecision complex constant, Rational('p/q') for a non-integer rational; integers and values a Python literal holds exactly stay bare.")
            .def("to_classic", &NodeClassic, (arg("self")),
                "The Bertini 1 spelling: powers as ^, a complex constant as (re+im*I), every constant with all its digits.  What the classic parser reads back, and what System.to_classic_input() writes for each function.")

            .def("__eq__", &NodeEq, (arg("self"), arg("other")),
                "True if `other` is the same node.  Nodes are interned, so equal expressions are one node: Variable('x') == Variable('x'), and x*y + 1 == 1 + y*x.  Comparing with something that is not a node is False.")
            .def("__ne__", &NodeNe, (arg("self"), arg("other")),
                "True unless `other` is the same node.  See __eq__.")
            .def("__hash__", &NodeHash, (arg("self")),
                "A hash of the node's identity, consistent with ==, so nodes work as dictionary keys and in sets.")

            .def("__add__",addNodeNode)
            .def("__add__",addNodeMpfr)
            .def("__radd__",&raddNodeMpfr)
            .def("__add__",addNodeRat)
            .def("__radd__",&raddNodeRat)
            .def("__add__",addNodeInt)
            .def("__radd__",raddNodeInt)
            .def("__iadd__",&NodeVisitor::iaddNodeNode)
            .def("__iadd__", &NodeVisitor::iaddSumNode)

            .def("__sub__",subNodeNode)
            .def("__sub__",subNodeMpfr)
            .def("__rsub__",rsubNodeMpfr)
            .def("__sub__",subNodeRat)
            .def("__rsub__",rsubNodeRat)
            .def("__sub__",subNodeInt)
            .def("__rsub__",rsubNodeInt)
            .def("__isub__",&NodeVisitor::isubNodeNode)
            .def("__isub__", &NodeVisitor::isubSumNode)

            .def("__mul__",multNodeNode)
            .def("__mul__",multNodeMpfr)
            .def("__rmul__",rmultNodeMpfr)
            .def("__mul__",multNodeRat)
            .def("__rmul__",rmultNodeRat)
            .def("__mul__",multNodeInt)
            .def("__rmul__",rmultNodeInt)
            .def("__imul__",&NodeVisitor::imultNodeNode)
            .def("__imul__",imultMultNode)


            .def("__div__",divNodeNode)
            .def("__truediv__",divNodeNode)
            .def("__itruediv__",&NodeVisitor::idivNodeNode)




            .def("__div__",divNodeMpfr)
            .def("__truediv__",divNodeMpfr)

            .def("__rdiv__",rdivNodeMpfr)
            .def("__rtruediv__",rdivNodeMpfr)

            .def("__rdiv__",rdivNodeRat)
            .def("__rtruediv__",rdivNodeRat)

            .def("__div__",divNodeInt)
            .def("__truediv__",divNodeInt)

            .def("__rdiv__",rdivNodeInt)
            .def("__rtruediv__",rdivNodeInt)

            .def("__idiv__",&NodeVisitor::idivNodeNode)
            .def("__itruediv__",&NodeVisitor::idivNodeNode)

            .def("__idiv__",idivMultNode)
            .def("__itruediv__",idivMultNode)

            .def("__neg__", negNode)

            .def("__pow__",powNodeNode)
            .def("__pow__",powNodeMpfr)
            .def("__pow__",powNodeRat)
            .def("__pow__",powNodeInt)
            ;


            def("exp", expNodeNode, "the symbolic exponential operator");
            def("log", logNodeNode, "the symbolic natural log operator");
            def("sin", sinNodeNode, "the symbolic sine operator");
            def("asin", asinNodeNode, "the symbolic arcsine operator");
            def("cos", cosNodeNode, "the symbolic cosine operator");
            def("acos", acosNodeNode, "the symbolic arccosine operator");
            def("tan", tanNodeNode, "the symbolic tangent operator");
            def("atan", atanNodeNode, "the symbolic arctangent operator");

            // ---- canonical operand ordering ----
            enum_<node::MonomialOrder>("MonomialOrder",
                "the monomial order used to canonically order Sum/Mult operands")
                .value("Lex",     node::MonomialOrder::Lex)
                .value("RevLex",  node::MonomialOrder::RevLex)
                .value("GrevLex", node::MonomialOrder::GrevLex)
                ;

            bool (*canon_get)()     = &node::CanonicalizeByDefault;
            void (*canon_set)(bool) = &node::SetCanonicalizeByDefault;
            def("canonicalize", canon_get,
                "whether Sum/Mult operands are canonically ordered, so x+y and y+x are one node");
            def("canonicalize", canon_set, (arg("on")),
                "enable/disable canonical operand ordering, session-global (the per-expression opt-out)");

            node::MonomialOrder (*order_get)()                   = &node::CurrentMonomialOrder;
            void                (*order_set)(node::MonomialOrder) = &node::SetMonomialOrder;
            def("monomial_order", order_get, "the current monomial order used for canonicalization");
            def("monomial_order", order_set, (arg("order")),
                "set the monomial order (Lex/RevLex/GrevLex), session-global");

        }




        // Interpret a single Python value (int, float, complex, or a multiprecision
        // number) as an complex_mp.  Multiprecision inputs are taken as-is; native
        // Python numbers are embedded at the current default precision (so a Python
        // float carries only float64 worth of information --- the documented cap).
        static complex_mp CoerceToMpfrComplex(object const& o)
        {
            // an integer of any kind and size exactly, before anything that would take it as a
            // C long or a double (2**53 + 1 rounded, 2**63 overflowed, a numpy int was refused)
            if (!PyFloat_Check(o.ptr()) && !PyComplex_Check(o.ptr()))
            {
                mpz_int n;
                if (IndexValue(o, n)) return complex_mp(real_mp(n));
            }
            // a fractions.Fraction, as the ratio of its parts at the current precision
            const object Fraction = import("fractions").attr("Fraction");
            if (PyObject_IsInstance(o.ptr(), Fraction.ptr()) == 1)
            {
                mpz_int num, den;
                IndexValue(o.attr("numerator"), num);
                IndexValue(o.attr("denominator"), den);
                return complex_mp(real_mp(num) / real_mp(den));
            }

            extract<complex_mp> as_mp(o);
            if (as_mp.check()) return as_mp();

            extract<std::complex<double>> as_complex(o);
            if (as_complex.check()) { auto c = as_complex(); return complex_mp(c.real(), c.imag()); }

            extract<double> as_double(o);
            if (as_double.check()) return complex_mp(as_double());

            extract<long> as_long(o);
            if (as_long.check()) return complex_mp(static_cast<double>(as_long()));

            throw InvalidArgument("could not interpret a supplied value as a number in eval");
        }

        // Resolve a Python object naming a variable -- a Variable node or a name string -- to its name.
        static std::string VariableNameOf(object const& key)
        {
            extract<std::string> as_str(key);
            if (as_str.check())
                return as_str();
            extract<std::shared_ptr<node::Variable>> as_var(key);
            if (as_var.check())
                return as_var()->name();
            throw InvalidArgument("eval: dictionary keys must be Variables or variable-name strings");
        }

        // Parse a Python object naming a variable ordering -- a VariableGroup or a sequence of
        // Variable nodes -- into a VariableGroup.
        static VariableGroup OrderingOf(object const& vobj)
        {
            extract<VariableGroup> as_vg(vobj);
            if (as_vg.check())
                return as_vg();
            VariableGroup vars;
            for (long i = 0; i < len(vobj); ++i)
                vars.push_back(extract<std::shared_ptr<node::Variable>>(vobj[i])());
            return vars;
        }

        // f.eval(...) --- evaluate this expression at a point.  No System is required; values bind by
        // variable name and the result is a complex_mp.  Call forms (issue #300):
        //   (a) keyword arguments naming the variables:  f.eval(x=2, y=5)
        //   (b) a single positional dict {Variable-or-name: value}:  f.eval({x: 2, y: 5})
        //   (c) a 1-D array / list, mapped in order to the expression's variables() (which are sorted
        //       by name); override that ordering with a second positional argument or a variables=
        //       keyword:  f.eval(pt)  /  f.eval(pt, [x, y, z])  /  f.eval(pt, variables=[x, y, z])
        // A missing value for a variable of the expression always throws.  By default (strict=False)
        // supplied names that are not variables of the expression are ignored (the expression is
        // constant with respect to them) -- so one full point/ordering can be reused across an
        // expression and its derivatives; pass strict=True to reject such extras as likely typos.
        static object NodeEvalRaw(tuple args, dict kwargs)
        {
            long const nargs = len(args);
            if (nargs < 1)
                throw InvalidArgument("eval: missing self");
            std::shared_ptr<Node> self = extract<std::shared_ptr<Node>>(args[0]);

            bool strict = false;   // default: ignore variables the expression does not depend on
            if (kwargs.has_key("strict"))
                strict = extract<bool>(kwargs["strict"]);

            std::map<std::string, complex_mp> values;

            // (a) keyword form -- f.eval(x=2, y=5)
            if (nargs == 1)
            {
                list items = dict(kwargs).items();
                for (long i = 0; i < len(items); ++i)
                {
                    object pair = items[i];
                    std::string name = extract<std::string>(pair[0]);
                    if (name == "variables" || name == "strict")   // control kwargs, not variable values
                        continue;
                    values[name] = CoerceToMpfrComplex(object(pair[1]));
                }
                return object(bertini::EvalExpression<complex_mp>(self, values, strict));
            }

            if (nargs > 3)
                throw InvalidArgument("eval: pass a point (a dict, or a 1-D array/list) and at most "
                                         "an ordering; got too many positional arguments");

            object point = args[1];

            // (b) a dict {Variable-or-name: value}
            extract<dict> as_dict(point);
            if (as_dict.check())
            {
                if (nargs > 2)
                    throw InvalidArgument("eval: a variable ordering is meaningful only for a 1-D "
                                             "array/list point, not a dict");
                dict d = as_dict();
                list items = d.items();
                for (long i = 0; i < len(items); ++i)
                {
                    object pair = items[i];
                    values[VariableNameOf(object(pair[0]))] = CoerceToMpfrComplex(object(pair[1]));
                }
                return object(bertini::EvalExpression<complex_mp>(self, values, strict));
            }

            // (c) a 1-D array/list mapped to a variable ordering.  The ordering may be given as a
            // second positional argument or a variables= keyword; otherwise it defaults to the
            // expression's own variables() (sorted by name).
            VariableGroup vars;
            if (nargs > 2)
                vars = OrderingOf(args[2]);
            else if (kwargs.has_key("variables"))
                vars = OrderingOf(kwargs["variables"]);
            else
                vars = bertini::node::GatherVariables(self);   // the expression's own variables, sorted by name

            long const n = len(point);
            if (static_cast<size_t>(n) != vars.size())
                throw InvalidArgument("eval: the point has " + std::to_string(n) + " entries but the "
                                         "ordering has " + std::to_string(vars.size()) + " variables; "
                                         "pass a matching ordering if they differ");
            for (long i = 0; i < n; ++i)
                values[vars[static_cast<size_t>(i)]->name()] = CoerceToMpfrComplex(object(point[i]));

            return object(bertini::EvalExpression<complex_mp>(self, values, strict));
        }

        // f.variables() --- the distinct variables appearing in this expression, sorted by name.
        static VariableGroup NodeVariables(std::shared_ptr<Node> const& self)
        {
            return bertini::node::GatherVariables(self);
        }

        // f.simplify() --- a NEW, functionally simplified copy (non-mutating): literal zeros/ones
        // vanish, exact constants fold (including constant powers, so (3**2)->9 and i**2->-1).
        static std::shared_ptr<Node> NodeSimplify(std::shared_ptr<Node> const& self)
        {
            return self->Simplified();
        }

        // Coerce a Python object used as a substitution value into a Node: a Node as-is, anything
        // else by the one rule every expression is built by, bertini._coefficients._to_symbolic
        // (ADR-0105): an int of any size is an Integer, a Fraction a Rational, a multiprecision
        // number a Complex, and a float is refused in a sentence.  This had its own copy of the
        // rule, which read an int as a C int (OverflowError from 2**31) and took a float silently.
        static std::shared_ptr<Node> CoerceSubValueToNode(object const& o)
        {
            extract<std::shared_ptr<Node>> as_node(o);
            if (as_node.check()) return as_node();
            const object to_symbolic = import("bertini._coefficients").attr("_to_symbolic");
            return extract<std::shared_ptr<Node>>(to_symbolic(o, "as a value in subs"))();
        }

        // f.subs(...) --- symbolically substitute variables, returning a NEW expression (a Node).  The
        // substitution is simultaneous and single-pass; a variable not named is left unchanged.  Forms:
        //   (a) keyword arguments:      f.subs(x=3, y=5)
        //   (b) a dict {var-or-name: value}:  f.subs({x: 3, y: z**2})
        //   (c) a variable and its value:     f.subs(x, z**2)
        // Values may be Nodes (a Variable or any expression) or numbers (int -> Integer, Fraction ->
        // Rational, else Complex).
        static object NodeSubsRaw(tuple args, dict kwargs)
        {
            long const nargs = len(args);
            if (nargs < 1)
                throw InvalidArgument("subs: missing self");
            std::shared_ptr<Node> self = extract<std::shared_ptr<Node>>(args[0]);

            SubstitutionMap subs;

            if (nargs == 1)   // (a) keyword form
            {
                list items = dict(kwargs).items();
                for (long i = 0; i < len(items); ++i)
                {
                    object pair = items[i];
                    subs[extract<std::string>(pair[0])] = CoerceSubValueToNode(object(pair[1]));
                }
            }
            else if (nargs == 2)   // (b) a dict
            {
                extract<dict> as_dict(args[1]);
                if (!as_dict.check())
                    throw InvalidArgument("subs: a single positional argument must be a dict "
                                             "{variable: value}; for one substitution use subs(var, value)");
                dict d = as_dict();
                list items = d.items();
                for (long i = 0; i < len(items); ++i)
                {
                    object pair = items[i];
                    subs[VariableNameOf(object(pair[0]))] = CoerceSubValueToNode(object(pair[1]));
                }
            }
            else if (nargs == 3)   // (c) variable, value
            {
                subs[VariableNameOf(args[1])] = CoerceSubValueToNode(object(args[2]));
            }
            else
                throw InvalidArgument("subs: pass keyword arguments, a dict {variable: value}, "
                                         "or a variable and its value");

            return object(self->Subs(subs));
        }

        void ExportNode()
        {
            class_<NodeWrap, boost::noncopyable, Nodeptr >("AbstractNode", no_init)
            .def(NodeVisitor<Node>())
            .def("eval", raw_function(&NodeEvalRaw, 1),
                "evaluate this expression at a point, returning a complex_mp.  No System is needed.  "
                "Forms: keyword args f.eval(x=2, y=5); a dict f.eval({x: 2, y: 5}) (keys may be Variables "
                "or name strings); or a 1-D array/list f.eval(pt) mapped in order to the expression's "
                "variables() (sorted by name) -- override the ordering with a second positional argument "
                "or variables=, e.g. f.eval(pt, [x, y, z]) or f.eval(pt, variables=[x, y, z]).  "
                "By default (strict=False) supplied variables the expression does not depend on are "
                "ignored (it is constant with respect to them), so one full point can be reused across "
                "an expression and its derivatives; pass strict=True to reject such extras as typos.  A "
                "missing value for a variable the expression DOES depend on always raises.  Evaluation is "
                "at the current default precision; native Python floats carry only float64 of information.")
            .def("variables", &NodeVariables, (arg("self")),
                "The distinct variables appearing in this expression, sorted by name.")
            .def("simplify", &NodeSimplify, (arg("self")),
                "Return a NEW, functionally simplified copy of this expression (non-mutating): literal "
                "zeros/ones vanish and exact constants fold, including constant powers -- so (3**2) "
                "simplifies to 9 and i**2 (i = Complex(0,1)) to -1.  The original is left untouched.")
            .def("subs", raw_function(&NodeSubsRaw, 1),
                "symbolically substitute variables, returning a NEW expression.  Forms: keyword args "
                "f.subs(x=3, y=5); a dict f.subs({x: 3, y: z**2}) (keys may be Variables or name strings); "
                "or a single variable and its value f.subs(x, z**2).  Values may be nodes (a Variable or "
                "any expression) or numbers (int -> Integer, fractions.Fraction -> Rational, else Complex).  "
                "Substitution is simultaneous and single-pass -- {x: y, y: z} maps x+y to y+z (no cascade), "
                "and the order is irrelevant; a variable not named is left unchanged.  Only variables are "
                "substituted (not subexpressions), and the result is simplified.")
            ;
        };


    } //namespace python
} // namespace bertini
