//This file is part of Bertini 2.
//
//python/system_export.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//python/system_export.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with python/system_export.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

//  python/system_export.cpp:  Source file for exposing systems to python, including start systems.

#include <stdio.h>
#include <sstream>
#include <boost/python/stl_iterator.hpp>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>
#include "system_export.hpp"
#include "matrix_to_numpy.hpp"
#include <bertini2/system/slice.hpp>   // for System::Slices() -> list of Slice
#include <bertini2/system/slice_valued_parameter.hpp>
#include "parameter_values_from_python.hpp"
#include <bertini2/system/parameter_homotopy.hpp>
#include <bertini2/io/classic_writer.hpp>



namespace bertini{
    namespace python{
        template<typename T> using Vec = Eigen::Matrix<T, Eigen::Dynamic, 1>;


        struct StartSystemWrap : start_system::StartSystem, wrapper<start_system::StartSystem>
        {
            unsigned long long NumStartPoints() const {return this->get_override("NumStartPoints")(); }
        }; // re: StartSystemWrap







        template<typename SystemBaseT>
        template<class PyClass>
        void SystemVisitor<SystemBaseT>::visit(PyClass& cl) const
        {
            cl
            // No precision() at all: a System does not carry one.  Evaluation happens at the
            // precision of the point you hand it, rebuilding constants and patch coefficients
            // from their exact masters, so there is nothing to read and nothing to set
            // (ADR-0057).  If you need to know what precision something is at, ask the point.
            .def("differentiate", &SystemBaseT::Differentiate, (arg("self")), "differentiate the system with respect to the declared variable groups")

            .def("to_classic_input",
                +[](SystemBaseT const& self){ return bertini::classic::SystemToClassic(self); },
                (arg("self")),
                "This system in Bertini 1's classic syntax: the body of an INPUT section (variable groups, "
                "subfunctions, functions), with no settings and no INPUT/END; around it.  Settings are not "
                "part of a system: a solver writes its own (solver.to_classic_config()), and "
                "bertini.classic.input_file(system, solver) puts the two together into a whole file.  The "
                "system is written in user coordinates: its variable groups as declared and its functions as "
                "written, so a homogenized system is written as it was before homogenizing and a patch is not "
                "written; parse.system reads the text back to the system in user coordinates, and "
                "canonical_encoding() keeps the internal form.  Raises if functions were added after "
                "homogenizing, since the system then has no known form in user coordinates.  Constants print "
                "exactly: a multiprecision float shows every digit of the binary value it holds (so 0.3 "
                "appears as 0.2999..., to its last binary digit, and reads back as the same number at any "
                "precision that holds it), while an Integer or Rational prints as itself (1/3).  A "
                "coefficient that must be exact belongs in a Rational.")
            .def("_classic_input_file",
                +[](SystemBaseT const& self, std::string const& settings){
                    return bertini::classic::ClassicInputFile(self, settings);
                },
                (arg("self"), arg("settings")),
                "A whole classic file of this system and the given CONFIG settings, with the system's "
                "coefficient and degree bounds added.  Use bertini.classic.input_file.")

            // The interval overloads are registered before every point overload, so they are
            // tried LAST (boost::python resolves in LIFO order): an array of numbers reaches a
            // point overload as it always has, and only an array of intervals, which converts
            // to nothing else, arrives here.
            .def("eval", return_Eval1_ptr<bertini::complex_iv_mp>(), (arg("self"), arg("box")),
                "Evaluate the system over a box: a vector of complex_iv_mp, one interval per variable.  Each returned interval contains that function's value at every point of the box.  Evaluates at the precision of the box.  Raises for a patched system and for the blocks that do not evaluate over intervals yet.")
            .def("eval", return_Eval2_ptr<bertini::complex_iv_mp>(), (arg("self"), arg("box"), arg("time")),
                "Evaluate the system over a box and an interval of the path variable.  Each returned interval contains that function's value at every point of the box and every time in the interval.")
            .def("eval_jacobian", return_Jac1_ptr<bertini::complex_iv_mp>(), (arg("self"), arg("box")),
                "Evaluate the Jacobian over a box, a vector of complex_iv_mp with one interval per variable.  Returns a matrix of complex_iv_mp, one row per function and one column per variable.  Each returned interval contains that partial derivative at every point of the box.")
            .def("eval_jacobian", return_Jac2_ptr<bertini::complex_iv_mp>(), (arg("self"), arg("box"), arg("time")),
                "Evaluate the Jacobian over a box and an interval of the path variable.")
            .def("eval_time_derivative",
                +[](SystemBaseT const& self, bertini::Vec<bertini::complex_iv_mp> const& v, bertini::complex_iv_mp const& t) { return self.TimeDerivative(v, t); },
                (arg("self"), arg("box"), arg("time")), "Evaluate dH/dt over a box and an interval of the path variable.  Each returned interval contains that function's time derivative at every point of both.")

            // Register mpfr overloads first so complex_dbl overloads have highest priority
            // (boost::python resolves in LIFO order). Without this, a numpy int64
            // array causes eigenpy to probe Vec<mpfr> construction first; with
            // thread_default_precision=0 on Boost>=1.87 that aborts in mpfr_init2.
            .def("eval", return_Eval0_ptr<mpfr>(), (arg("self")) ,"Evaluate the system in multiple precision, using already-set variable values.")
            .def("eval", return_Eval0_ptr<complex_dbl>(), (arg("self")) ,"Evaluate the system in double precision, using already-set variable values.")
            .def("eval", return_Eval1_ptr<mpfr>(), (arg("self")) ,"Evaluate the system in multiple precision, using space variable values passed into this function.")
            .def("eval", return_Eval1_ptr<complex_dbl>(), (arg("self")) ,"Evaluate the system in double precision, using space variable values passed into this function.")
            .def("eval", return_Eval2_ptr<mpfr>(), (arg("self")) ,"Evaluate the system in multiple precision using space and time values passed into this function.  Throws if doesn't use a time variable")
            .def("eval", return_Eval2_ptr<complex_dbl>(), (arg("self")) ,"Evaluate the system in double precision using space and time values passed into this function.  Throws if doesn't use a time variable")

            // these two commented out because i don't need in-place Eigen::Ref wrapping here.
            // but if you did, you'd use two lines like this, ha.
            // .def("eval", &eval_wrap_1<mpfr>)
            // .def("eval", &eval_wrap_1<complex_dbl>)

            .def("eval_jacobian", return_Jac0_ptr<complex_dbl>(), return_value_policy<MatrixAsArray>(), (arg("self")) ,"Evaluate the Jacobian (martix of partial derivatives) of the system, using already-set time and space value.")
            .def("eval_jacobian", return_Jac0_ptr<mpfr>(), (arg("self")) ,"Evaluate the Jacobian (martix of partial derivatives) of the system, using already-set time and space value.")
            .def("eval_jacobian", return_Jac1_ptr<complex_dbl>(), return_value_policy<MatrixAsArray>(), (arg("self")) ,"Evaluate the Jacobian (martix of partial derivatives) of the system, using space values you pass in to this function")
            .def("eval_jacobian", return_Jac1_ptr<mpfr>(), (arg("self")) ,"Evaluate the Jacobian (martix of partial derivatives) of the system, using space values you pass in to this function")
            .def("eval_jacobian", return_Jac2_ptr<complex_dbl>(), return_value_policy<MatrixAsArray>(), (arg("self")) , "Evaluate the Jacobian (martix of partial derivatives) of the system, using time and space values passed into this function.  Throws if doesn't use a time variable")
            .def("eval_jacobian", return_Jac2_ptr<mpfr>(), (arg("self")) , "Evaluate the Jacobian (martix of partial derivatives) of the system, using time and space values passed into this function.  Throws if doesn't use a time variable")

            .def("eval_time_derivative",
                +[](SystemBaseT const& self, bertini::Vec<mpfr> const& v, mpfr const& t) { return self.TimeDerivative(v, t); },
                (arg("self"), arg("space"), arg("time")), "Evaluate dH/dt (the time derivative) in multiple precision at the given space and time values.  Rows of t-independent blocks are zero.")
            .def("eval_time_derivative",
                +[](SystemBaseT const& self, bertini::Vec<complex_dbl> const& v, complex_dbl const& t) { return self.TimeDerivative(v, t); },
                (arg("self"), arg("space"), arg("time")), "Evaluate dH/dt (the time derivative) in double precision at the given space and time values.  Rows of t-independent blocks are zero.")

            .def("homogenize", static_cast<void (SystemBaseT::*)()>(&SystemBaseT::Homogenize), (arg("self")),"Homogenize the system, adding new homogenizing variables if necessary.  This may change your polynomials; that is, it has side effects.")
            .def("is_homogeneous", &SystemBaseT::IsHomogeneous, (arg("self")), "Determines whether all polynomials in the system have the same degree.  Non-polynomial functions are not homogeneous.")
            .def("is_polynomial", &SystemBaseT::IsPolynomial, (arg("self")), "Determines whether all polynomials are polynomial.  Transcendental functions, e.g., are non-polynomial.  Returns a bool.")

            .def("content_digest",
                +[](SystemBaseT const& self){ return self.ContentDigest().Hex(); },
                (arg("self")),
                "The persistent content digest of the system: SHA-256 of its canonical exact encoding, as 64 lowercase hex characters.  Stable across sessions, machines, and versions of the encoding format (a format change bumps the version inside the encoding, changing digests loudly rather than silently).  Everything evaluation-relevant is identity -- functions, variable groups and ordering, path variable, patch and randomization coefficients, gamma; randomness included.  Transient state (precision, current variable values, differentiation) is not.  This is the key a database of solutions references systems and homotopies by.")
            .def("canonical_encoding",
                +[](SystemBaseT const& self){ return self.CanonicalEncodingText(); },
                (arg("self")),
                "The exact canonical encoding text of the system: the text content_digest() is the SHA-256 of, and the text the records archive stores for every system and homotopy.  Versioned (its first word is the format version, e.g. b2sysenc/3) and complete: variable groups, path variable, every block with its exact coefficients, the patch, and operand systems inside randomization and blend blocks.  System.from_canonical(text) rebuilds an equal system from it.")
            .def("from_canonical",
                +[](std::string const& text){ return std::make_shared<System>(System::FromCanonicalEncoding(text)); },
                (arg("text")),
                "Rebuild a System from its canonical encoding text (see canonical_encoding()).  The rebuilt system has the same content_digest() as the one the text came from -- that equality is the proof it is the same system.  Raises RuntimeError for an encoding of a version this build does not read, one written under other session canonicalization settings, or damaged text.")
            .staticmethod("from_canonical")
            .def("is_same",
                +[](SystemBaseT const& self, System const& other){ return self.IsSame(other); },
                (arg("self"), arg("other")),
                "Content equality: True iff the two systems have equal content digests (identical canonical encodings).  Independently built systems with the same mathematical content compare equal; systems differing in any identity-bearing way (functions, grouping, patch, gamma, ...) do not.  Does NOT change ==/hash semantics of the Python object.")
            .def("seal",
                +[](SystemBaseT& self){ self.Seal(); },
                (arg("self")),
                "Seal the system: memoize its content digest and forbid structural mutation (hashcons-on-freeze).  After sealing, structural mutators (add_function, homogenize, auto_patch, ...) raise; evaluation, precision changes, and differentiation still work.  Copying (clone / deepcopy) yields an unsealed copy.  Idempotent.")
            .def("is_sealed",
                +[](SystemBaseT const& self){ return self.IsSealed(); },
                (arg("self")),
                "Whether the system has been sealed against structural mutation.")

            .def("num_functions", &SystemBaseT::NumTotalFunctions, (arg("self")),
                "How many rows an evaluation of this system returns: the functions you wrote, plus "
                "one patch row per variable group if it is patched.  function(i) returns only the "
                "ones you wrote, so it does not cover the patch rows this counts.")
            .def("num_variables", &SystemBaseT::NumVariables, (arg("self")),"the *total* number of variables in the system.  Includes homogenizing variables")
            .def("num_hom_variables", &SystemBaseT::NumHomVariables, (arg("self")), "The number of homogenizing variables defined in the system.  Should be equal to the number of homvargroups")
            .def("num_variable_groups", &SystemBaseT::NumVariableGroups, (arg("self")),"The number of affine variable groups.  This should probably be renamed to num_affine_variable_groups")
            .def("num_ungrouped_variables", &SystemBaseT::NumUngroupedVariables, (arg("self")),"The number of variables, not grouped into an affine or projective space")
            .def("num_hom_variable_groups", &SystemBaseT::NumHomVariableGroups, (arg("self")),"The number of homogeneous or projective variable groups.  The number of homogenizing variables should eventually equal this.")
            // .def("num_constants", &SystemBaseT::NumConstants,"Has no impact on anything.  The number of constants in the system.")
            .def("num_parameters", &SystemBaseT::NumParameters, (arg("self")),
                "The number of parameters of the system: the variables that have the parameter role.  A parameter is not counted by num_variables.")
            .def("has_every_parameter_value", &SystemBaseT::HasEveryParameterValue, (arg("self")),
                "Whether every parameter of the system has a value, its slices included.  A system without parameters or slices answers yes.  A system for which this is false is a family that is not yet a member, and cannot be evaluated: give its parameters values with specialize.")
            .def("parameterized_system_digest",
                +[](SystemBaseT const& self){ return self.ParameterizedSystemDigest().Hex(); },
                (arg("self")),
                "The digest of the system with its parameters' values left out, as hex: the identity of the parameterized system (the family), whichever member this is.  Two members of one family have the same parameterized_system_digest and different content digests; for a system without parameters the two are equal.")
            .def("is_same_family", &SystemBaseT::IsSameFamily, (arg("self"), arg("other")),
                "Whether this system and another are members of one family: the same parameterized system, whatever values their parameters have, or have not, been given.  A family and each of its members are in the same family.  The answer comes from what the systems are: neither holds a reference to the other.")
            .def("_parameters",
                +[](SystemBaseT const& self){ return self.Parameters(); },
                (arg("self")),
                "The parameters of the system, in the order they were added, as a VariableGroup.  Use the parameters property.")
            .def("_add_parameters", &SystemBaseT::AddParameters, (arg("self"), arg("parameters")),
                "Give the variables of a VariableGroup the parameter role.  Use add_parameter / add_parameters.")
            .def("_has_parameter_value", &SystemBaseT::HasParameterValue, (arg("self"), arg("parameter")),
                "Whether a parameter of the system has a value.  Use parameter_values.")
            .def("_parameter_value",
                +[](SystemBaseT const& self, std::shared_ptr<bertini::node::Variable> const& parameter){ return self.ParameterValue(parameter).AsNode(); },
                (arg("self"), arg("parameter")),
                "The value of a parameter of the system, held exactly, as a number node.  Use parameter_values.")
            .def("_specialize",
                +[](SystemBaseT const& self, boost::python::list const& parameters, boost::python::list const& values,
                    boost::python::list const& slice_parameters, boost::python::list const& slices) {
                    return self.Specialize(ParameterValuesFromLists(parameters, values, slice_parameters, slices));
                },
                (arg("self"), arg("parameters"), arg("values"), arg("slice_parameters"), arg("slices")),
                "A copy of the system with the listed parameters given the listed values, and the listed slices of the system the listed slices (two pairs of lists, each pair of one length).  Use specialize.")
            .def("_set_parameter_values",
                +[](SystemBaseT& self, boost::python::list const& parameters, boost::python::list const& values,
                    boost::python::list const& slice_parameters, boost::python::list const& slices) {
                    self.SetParameterValues(ParameterValuesFromLists(parameters, values, slice_parameters, slices));
                },
                (arg("self"), arg("parameters"), arg("values"), arg("slice_parameters"), arg("slices")),
                "Give the listed parameters the listed values, and the listed slices of the system the listed slices, in place.  Use set_parameter_values.")
            .def("_add_slice",
                +[](SystemBaseT& self, Slice const& slice, std::string const& name) {
                    self.AddSlice(slice, name);
                },
                (arg("self"), arg("slice"), arg("name")),
                "Add a slice to the system, with a name (the empty string for none).  Use add.")
            .def("_add_slice_of_dimension",
                +[](SystemBaseT& self, unsigned dimension, std::string const& name) {
                    self.AddSliceOfDimension(dimension, name);
                },
                (arg("self"), arg("dimension"), arg("name")),
                "Add a slice that has no value yet: a number of linear forms over the system's variables, with a name (the empty string for none).  Use add_slice.")
            .def("_slices",
                +[](SystemBaseT const& self) {
                    boost::python::list out;
                    for (auto const& p : self.Slices())
                        out.append(p);
                    return out;
                },
                (arg("self")),
                "The slices of the system, as handles, in the order they were added.  Use the slices property.")
            .def("_has_slice_value", &SystemBaseT::HasSliceValue, (arg("self"), arg("slice")),
                "Whether a slice of the system has a value.  Use the value of an entry of the slices property.")
            .def("_slice_value", &SystemBaseT::SliceValue, (arg("self"), arg("slice")),
                "The value a slice of the system has now.  Use the value of an entry of the slices property.")
            .def("__and__",
                +[](SystemBaseT const& top, SystemBaseT const& bottom) { return bertini::Concatenate(top, bottom); },
                "The system with the functions of both, this one's and then the other's: its solutions are the common solutions of the two.  The same as bertini.system.concatenate(top, bottom).")
            .def("has_block_named", &SystemBaseT::HasBlockNamed, (arg("self"), arg("name")),
                "Whether one of the system's blocks was given this name.  A block has a name only when given one.")

            .def("set_variables", &SystemBaseT::template SetVariables<complex_dbl>, (arg("self"), arg("values")), "Set the values of the variables. Expects a vector of doubles")
            .def("set_variables", &SystemBaseT::template SetVariables<mpfr>, (arg("self"), arg("values")), "Set the values of the variables. Expects a vector of complex mpfr's")
            .def("set_path_variable", &SystemBaseT::template SetPathVariable<complex_dbl>, (arg("self"), arg("values")), "Set the value of the path variable.  This one's double-precision.  Throws if path variable not defined.")
            .def("set_path_variable", &SystemBaseT::template SetPathVariable<mpfr>, (arg("self"), arg("values")), "Set the value of the path variable.  This one's variable-precision.  Throws if path variable not defined.")
            // .def("set_implicit_parameters", &SystemBaseT::template SetImplicitParameters<complex_dbl>,"Doesn't do anything.  Sets the values of algebraically constrained parameters")
            // .def("set_implicit_parameters", &SystemBaseT::template SetImplicitParameters<mpfr>,"Doesn't do anything.  Sets the values of algebraically constrained parameters")

            .def("add_variable_group", &SystemBaseT::AddVariableGroup, (arg("self"), arg("group")), "Add a (affine) variable group to the System")
            .def("set_variable_groups", &System::SetVariableGroups, (arg("self"), arg("groups")), "Replace the entire variable-group structure of the System with the given list of (affine) variable groups.  Clears existing groups but preserves the path variable.")
            .def("add_hom_variable_group", &SystemBaseT::AddHomVariableGroup, (arg("self"), arg("group")), "Add a projective or homogeneous variable group to the System")
            .def("add_linear_forms_block",
                +[](SystemBaseT& self, std::size_t num_vars, bertini::Mat<mpfr> const& coefficients, std::string const& name) {
                    self.AddBlock(bertini::blocks::LinearFormsBlock(num_vars, coefficients), name);
                },
                (arg("self"), arg("num_vars"), arg("coefficients"), arg("name")=std::string()),
                "Add a block of affine linear forms f(x) = M [x;1] to the System, evaluated as a single matrix-vector product rather than as scalar expressions.  coefficients is an complex_mp matrix with one row per function and num_vars+1 columns; the trailing column carries each form's constant term.")
            .def("add_products_of_linears_block",
                +[](SystemBaseT& self, std::size_t num_vars, boost::python::list const& factors, std::string const& name) {
                    std::vector<bertini::Mat<mpfr>> v{
                        boost::python::stl_input_iterator<bertini::Mat<mpfr>>(factors),
                        boost::python::stl_input_iterator<bertini::Mat<mpfr>>() };
                    self.AddBlock(bertini::blocks::ProductsOfLinearsBlock(num_vars, std::move(v)), name);
                },
                (arg("self"), arg("num_vars"), arg("factors"), arg("name")=std::string()),
                "Add a block of products-of-linear-forms f_i(x) = prod_r ( c_{i,r} . [x;1] ) to the System, evaluated as matrix-multiplies-then-row-products rather than as scalar expressions.  factors is a list with one entry per function; entry i is an complex_mp matrix with one row per linear factor and num_vars+1 columns (the trailing column carries each factor's constant term).  Each function's degree is its number of factors.")
            .def("linear_forms_as_slices",
                +[](SystemBaseT const& self) {
                    boost::python::list out;
                    for (auto const& s : self.LinearFormsAsSlices())
                        out.append(s);
                    return out;
                },
                (arg("self")),
                "Every linear-forms block of this system as a Slice, one per block, whether the block is a slice of the system or linear forms added as equations (an empty list if none).  For the system's slices alone, see the slices property.")
            // .def("add_ungrouped_variable", &SystemBaseT::AddUngroupedVariable,"Add an ungrouped variable to the system.  I honestly don't know why you'd do that.  This should be removed, and is a holdover from Bertini 1")
            // .def("add_ungrouped_variables", &SystemBaseT::AddUngroupedVariables,"Add some ungrouped variables to the system.  I honestly don't know why you'd do that.  This should be removed, and is a holdover from Bertini 1")
            // .def("add_subfunction", &SystemBaseT::AddSubfunction)
            // .def("add_subfunctions", &SystemBaseT::AddSubfunctions)
            .def("add_function", AddJustFn, (arg("self"), arg("f")), "Add a function (a bare expression) to the System")

            .def("add_functions", &SystemBaseT::AddFunctions, (arg("self"), arg("functions")), "Add some functions to the System.  Expects a list of functions")
            // .def("add_constant", &SystemBaseT::AddConstant)
            // .def("add_constants", &SystemBaseT::AddConstants)
            .def("add_path_variable", &SystemBaseT::AddPathVariable, (arg("self"), arg("pathvar")), "Add a path variable to the System")
            .def("substitute_path_variable", &SystemBaseT::SubstitutePathVariable, (arg("self"), arg("new_path_variable"), arg("path_variable_as")),
                "The same homotopy with its path variable t replaced by an expression in a new path variable w: H(x, t(w)), "
                "returned as a new System (this one is unchanged).  path_variable_as is t as an expression in w alone.  "
                "Every block that holds t is substituted, so the result is tracked in w by any tracker, and its time derivative "
                "is H_t * t'(w).  With t = c + exp(w) (log-polar time) a circle about c is a straight segment in w, a radial move "
                "a horizontal one and a logarithmic spiral a slanted one.  Raises for a system with no path variable, a randomized "
                "homotopy, or an expression using any variable but w.")
            .def("have_path_variable", &SystemBaseT::HavePathVariable, (arg("self")), "Asks whether the System has a path variable defined")
            .def("path_variable", +[](SystemBaseT const& self) { return self.GetPathVariable(); }, (arg("self")),
                "The system's path variable, the variable a homotopy is tracked in.  Raises when the system has none; ask have_path_variable first.")

            .def("function", &SystemBaseT::Function, (arg("self"), arg("index")),
                "The row at this index, as a function-tree node: the functions as you wrote them, "
                "then one patch equation per variable group when the system is patched -- the same "
                "rows, in the same order, that eval() returns values for, so the range is "
                "num_functions().  Raises IndexError past the end.")
            .def("functions",
                +[](SystemBaseT const& self) {
                    boost::python::list out;
                    for (auto const& f : self.GetNaturalFunctions()) out.append(f);
                    return out;
                },
                (arg("self")),
                "The functions as you wrote them, as a list of function-tree nodes (structured blocks are expanded), WITHOUT any patch rows -- so `critpt_sys.add_functions(sys.functions())` copies in equations rather than somebody else's choice of patch.  For every row the system evaluates, index function(i) over num_functions().")
            .def("copy_functions",
                +[](SystemBaseT& self, SystemBaseT const& other) -> SystemBaseT& {
                    self.CopyFunctions(other);
                    return self;
                },
                return_internal_reference<>(),
                (arg("self"), arg("other")),
                "Append another system's functions to this one and return self (issue #297; sugar for add_functions(other.functions())).")
            .def("coordinates_restricted_to_group",
                +[](SystemBaseT const& self, Vec<mpfr> point, boost::python::object group) -> boost::python::object {
                    boost::python::extract<unsigned> as_idx(group);
                    unsigned idx = as_idx.check() ? as_idx()
                        : self.FIFOIndexOfGroup(boost::python::extract<VariableGroup const&>(group)());
                    return boost::python::object(self.CoordinatesRestrictedToGroup(point, idx));
                },
                (arg("self"), arg("point"), arg("group")),
                "Project a user-coordinate point onto one variable group: return just that group's coordinates.  "
                "`group` is either the VariableGroup object or its 0-based FIFO index.  Affine groups return their "
                "affine coordinates; projective groups are returned as-is (not dehomogenized).  Handy for an "
                "augmented system (e.g. a critical-point system) where you only care about one group.")
            .def("coordinates_restricted_to_group",
                +[](SystemBaseT const& self, Vec<complex_dbl> point, boost::python::object group) -> boost::python::object {
                    boost::python::extract<unsigned> as_idx(group);
                    unsigned idx = as_idx.check() ? as_idx()
                        : self.FIFOIndexOfGroup(boost::python::extract<VariableGroup const&>(group)());
                    return boost::python::object(self.CoordinatesRestrictedToGroup(point, idx));
                },
                (arg("self"), arg("point"), arg("group")))
            .def("symbolic_jacobian",
                +[](SystemBaseT const& self, bool usercoordinates) {
                    auto J = self.SymbolicJacobian(usercoordinates);
                    boost::python::list rows;
                    for (std::size_t i = 0; i < J.rows; ++i) {
                        boost::python::list row;
                        for (std::size_t j = 0; j < J.cols; ++j)
                            row.append(J.entries[i*J.cols + j]);
                        rows.append(row);
                    }
                    return rows;
                },
                (arg("self"), arg("usercoordinates")=true),
                "The symbolic Jacobian of the system, as a list of rows of expression nodes (NOT numeric -- contrast eval_jacobian).  usercoordinates=True (default): differentiate the natural (pre-homogenization) functions w.r.t. the user-declared affine/projective variable groups -- homogenizing variables never appear, patches omitted.  usercoordinates=False: differentiate the current (possibly homogenized) functions w.r.t. the full internal variable ordering (homogenizing variables included), with the patch's rows appended when patched.  Prefer bertini.System.jacobian(...), which returns a 2-D numpy object array.")
            .def("variable_groups", &SystemBaseT::VariableGroups, (arg("self")), "Get the list of (affine) variable_groups from the system")
            .def("hom_variable_groups", &SystemBaseT::HomVariableGroups, (arg("self")), "Get the list of projective / homogeneous variable_groups from the system")

            // auxiliary coordinates: the ones the system carries for the construction's sake, and
            // which every judgement about a point leaves out (b2#403)
            .def("set_auxiliary_variable_groups",
                +[](System& self, boost::python::object groups) {
                    std::vector<unsigned> v;
                    for (boost::python::ssize_t ii = 0; ii < boost::python::len(groups); ++ii)
                        v.push_back(boost::python::extract<unsigned>(groups[ii]));
                    self.SetAuxiliaryVariableGroups(std::move(v));
                },
                (arg("self"), arg("groups")),
                "Declare whole variable groups auxiliary, by their (FIFO) index: coordinates this system carries for the construction's sake rather than the answer's -- a null-vector block with its own patch, a slack coordinate -- whose magnitude is therefore not a quantity anybody chose.  They are left out of is_finite and is_real, and so out of path truncation, the endgame's divergence check, and the finite/real classification.  Nothing else changes: an auxiliary coordinate is tracked, recorded and returned exactly as before.  Pass an empty list for none.  Which coordinates are auxiliary is part of the system's identity, since the tracker truncates on what is not.  Making every coordinate auxiliary is refused.")
            .def("set_auxiliary_coordinates",
                +[](System& self, boost::python::object coordinates) {
                    std::vector<unsigned> v;
                    for (boost::python::ssize_t ii = 0; ii < boost::python::len(coordinates); ++ii)
                        v.push_back(boost::python::extract<unsigned>(coordinates[ii]));
                    self.SetAuxiliaryCoordinates(std::move(v));
                },
                (arg("self"), arg("coordinates")),
                "Declare individual coordinates auxiliary, for a system whose grouping does not separate them.  Indices are into a point in USER coordinates, in variable-group order -- the coordinates as you wrote them, so an index survives homogenize() and auto_patch().  The union with whatever set_auxiliary_variable_groups covers.  Pass an empty list for none.")
            .def("auxiliary_variable_groups",
                +[](SystemBaseT const& self) {
                    boost::python::list out;
                    for (auto g : self.AuxiliaryVariableGroups()) out.append(g);
                    return out;
                },
                (arg("self")), "The indices of the auxiliary variable groups.")
            .def("auxiliary_coordinates",
                +[](SystemBaseT const& self) {
                    boost::python::list out;
                    for (auto c : self.AuxiliaryCoordinates()) out.append(c);
                    return out;
                },
                (arg("self")), "The indices of the individually auxiliary coordinates.")
            .def("num_auxiliary_coordinates", &SystemBaseT::NumAuxiliaryCoordinates, (arg("self")),
                "How many of this system's user coordinates are auxiliary; a coordinate covered both by a group and individually counts once.")
            .def("is_finite",
                +[](SystemBaseT const& self, Vec<complex_dbl> const& x, double threshold) { return self.IsFinite(x, threshold); },
                (arg("self"), arg("point"), arg("threshold")),
                "Is this point of mine finite, at the given threshold?  The largest magnitude among the coordinates that are not auxiliary, in dehomogenized (user) coordinates.  The same question the tracker asks when truncating a path and the solver asks when classifying an endpoint, differing only in how much patience the threshold expresses.")
            .def("is_finite",
                +[](SystemBaseT const& self, Vec<mpfr> const& x, double threshold) { return self.IsFinite(x, threshold); },
                (arg("self"), arg("point"), arg("threshold")),
                "Is this point of mine finite, at the given threshold?  Multiple-precision overload.")
            .def("is_real",
                +[](SystemBaseT const& self, Vec<complex_dbl> const& x, double threshold) { return self.IsReal(x, threshold); },
                (arg("self"), arg("point"), arg("threshold")),
                "Is this point of mine real, at the given threshold?  The largest imaginary part among the coordinates that are not auxiliary, in dehomogenized (user) coordinates, is compared with threshold * max(1, the largest magnitude among them): the threshold is relative to the size of the point, as accuracy is.  A point whose only complex coordinate is an auxiliary one is real.")
            .def("is_real",
                +[](SystemBaseT const& self, Vec<mpfr> const& x, double threshold) { return self.IsReal(x, threshold); },
                (arg("self"), arg("point"), arg("threshold")),
                "Is this point of mine real, at the given threshold?  Multiple-precision overload.")
            .def("degrees", sysDeg1, (arg("self")), "Get a list of the degrees of the functions in the system, with respect to all variables in all groups (and in fact overall)")
            .def("degrees", sysDeg2, (arg("self"), arg("group")), "Get a list of the degrees of the functions in the system, with respect to a variable_group passed in to this function.  Negative numbers indicate non-polynomial")
            .def("randomize",
                +[](SystemBaseT const& self) { return self.Randomize(); },
                (arg("self")),
                "Randomize an overdetermined system (N functions, n variables, N>n) down to a square one, returning a NEW system; this one is left untouched.  The square result has n generic combinations of the original functions, whose isolated solutions still contain this system's -- solve it, then discard the extraneous solutions by re-evaluating this system.  For a single affine variable group the functions are sorted by descending degree and R=[I|C], giving the optimal total-degree path count.")
            .def("randomize",
                +[](SystemBaseT const& self, int codimension) { return self.Randomize(codimension); },
                (arg("self"), arg("codimension")),
                "Randomize down to `codimension` functions (generic combinations of the natural functions), returning a NEW system; this one is left untouched.  Like the no-arg form, but reduces to a chosen number of functions rather than squaring -- `codimension=1` yields a single function, the general \"randomize down to codimension c\" used for lower-dimensional components.  Raises if codimension < 1 or >= the number of natural functions (randomization must reduce the count).")
            .def("randomize",
                +[](SystemBaseT const& self, bertini::Mat<mpfr> const& R) { return self.Randomize(R); },
                (arg("self"), arg("matrix")),
                "Randomize using a supplied coefficient matrix R (one row per randomized function, one column per natural function of this system); the functions are kept in their current order.  Returns a NEW system.")
            .def("randomization_matrix",
                +[](SystemBaseT const& self) { return self.RandomizationMatrix(); },
                (arg("self")),
                "The randomization matrix R (codimension x N, complex_mp) of a system produced by randomize().  Raises if the system has no randomization block.")
            .def("reorder_functions_by_degree_decreasing", &SystemBaseT::ReorderFunctionsByDegreeDecreasing, (arg("self")),"Change the order of the functions to be in decreasing order")
            .def("reorder_functions_by_degree_increasing", &SystemBaseT::ReorderFunctionsByDegreeIncreasing, (arg("self")),"Change the order of the functions to be in decreasing order")
            .def("clear_variables", &SystemBaseT::ClearVariables, (arg("self")), "Remove the variable structure from the system")
            .def("copy_variable_structure", &SystemBaseT::CopyVariableStructure, (arg("self"), arg("other")), "Copy the variable structure from another System")

            .def("auto_patch",&SystemBaseT::AutoPatch, (arg("self")),"Apply a patch to the system, given its current variable group structure.")
            .def("copy_patches",&SystemBaseT::CopyPatches, (arg("self"), arg("other")),"Copy the patches from another system into this one.")
            .def("get_patch",
                +[](SystemBaseT const& self)
                {
                    if (!self.IsPatched())
                        throw InvalidOperation("get_patch: the system is not patched; homogenize it and call auto_patch() "
                                               "or set_patch() first");
                    return self.GetPatch();
                }, (arg("self")),
                "A copy of the system's patch: changing it does not change the system.  See set_patch.  Raises "
                "InvalidOperation for a system that is not patched.")
            .def("set_patch",
                +[](SystemBaseT& self, Patch const& patch)
                {
                    if (self.IsPatched() && patch.VariableGroupSizes() != self.GetPatch().VariableGroupSizes())
                    {
                        auto list = [](std::vector<unsigned> const& v)
                        {
                            std::string s = "[";
                            for (size_t ii = 0; ii < v.size(); ++ii)
                                s += (ii ? ", " : "") + std::to_string(v[ii]);
                            return s + "]";
                        };
                        throw InvalidArgument("set_patch: the patch covers variable groups of sizes "
                            + list(patch.VariableGroupSizes()) + ", but the system's groups have sizes "
                            + list(self.GetPatch().VariableGroupSizes()) + " (homogenizing variables included)");
                    }
                    self.SetPatch(patch);
                }, (arg("self"), arg("patch")),
                "Replace the patch of a patched system by a copy of the given one, which must cover the same "
                "variable groups (the same sizes, homogenizing variables included).  Raises InvalidOperation "
                "for a system that is not patched or is sealed, and InvalidArgument for a patch on other groups.")
            .def("is_patched",&SystemBaseT::IsPatched, (arg("self")),"Check whether the system is patched.")

            .def("rescale_point_to_fit_patch",&SystemBaseT::template RescalePointToFitPatch<complex_dbl>,(arg("self"), arg("point")),"Return a rescaled version of the input point, which fits the patch for the system.")
            .def("rescale_point_to_fit_patch",&SystemBaseT::template RescalePointToFitPatch<mpfr>,(arg("self"), arg("point")),"Return a rescaled version of the input point, which fits the patch for the system.")

            .def("rescale_point_to_fit_patch_in_place",&SystemBaseT::template RescalePointToFitPatchInPlace<complex_dbl>,(arg("self"), arg("point")),"Re-scale the input point, in place, to fit the patch for the system.  This assumes you have properly set the variable groups and auto-patched the system.")

            // .def("rescale_point_to_fit_patch_in_place",&SystemBaseT::template RescalePointToFitPatchInPlace<mpfr>,"Re-scale the input point, in place, to fit the patch for the system.  This assumes you have properly set the variable groups and auto-patched the system.")
            .def("rescale_point_to_fit_patch_in_place",&rescale_wrap_inplace_mpfr,(arg("self"), arg("point")),"Re-scale the input point, in place, to fit the patch for the system.  This assumes you have properly set the variable groups and auto-patched the system.")

            .def("dehomogenize_point",&SystemBaseT::template DehomogenizePoint<complex_dbl>,(arg("self"), arg("point")), "Dehomogenize a vector of doubles (complex), using the variable structure in this System")
            .def("dehomogenize_point",&SystemBaseT::template DehomogenizePoint<mpfr>,(arg("self"), arg("point")), "Dehomogenize a vector of mpfr's (complex), using the variable structure in this System")

            .def("homogenize_point",&SystemBaseT::template HomogenizePoint<complex_dbl>,(arg("self"), arg("point")), "Take a point in user (dehomogenized) coordinates to this system's internal coordinates: inserts the homogenizing coordinate for each affine variable group, then rescales onto the system's patch if patched.  Inverse of dehomogenize_point.")
            .def("homogenize_point",&SystemBaseT::template HomogenizePoint<mpfr>,(arg("self"), arg("point")), "Take a point in user (dehomogenized) coordinates to this system's internal coordinates: inserts the homogenizing coordinate for each affine variable group, then rescales onto the system's patch if patched.  Inverse of dehomogenize_point.")

            .def("variable_ordering",&SystemBaseT::VariableOrdering,(arg("self")), "The ordering of variables saying what each coordinate of a point in THIS system's coordinates means.  On your original system these are your variables; on a solver's target_system() the homogenizing variables appear too.")

            .def("user_variable_ordering",&SystemBaseT::UserVariableOrdering,(arg("self")), "The variables of your coordinates, in the order the coordinates of a point in your coordinates come in: variable_ordering() without the homogenizing variables.  Every point a result hands out in your coordinates (path.endpoint, a solution's point, dehomogenize_point's answer) has one coordinate for each, in this order.  For a result, ask result.corresponding_system.")

            .def("describe",
                +[](SystemBaseT const& self, bool verbose) { std::ostringstream ss; self.Describe(ss, verbose); return ss.str(); },
                (arg("self"), arg("verbose") = false),
                "A human-facing description of the system, block by block (the same as str(system) when verbose=False).  verbose=True reveals the actual coefficients/matrices and the underlying functions of randomization / blend blocks.  For reading, not re-parsing.")
            // str/repr print in the Python dialect (powers as **, complex constants as
            // (re+im*I)); to_classic_input() is the Bertini 1 spelling.  See print_dialect.hpp.
            .def("__str__",
                +[](SystemBaseT const& self){ std::ostringstream ss; node::SetDialect(ss, node::PrintDialect::PythonReadable); ss << self; return ss.str(); },
                (arg("self")), "String representation of the system (terse; structured blocks shown with placeholder symbols), in Python spelling.")
            .def("__repr__",
                +[](SystemBaseT const& self){ std::ostringstream ss; node::SetDialect(ss, node::PrintDialect::PythonReadable); ss << self; return ss.str(); },
                (arg("self")), "String representation of the system, in Python spelling.")
            .def(self += self)
            .def(self + self)
            .def(self *= std::shared_ptr<node::Node>())//, "'Scalar-multiply' a system"
            .def(self * std::shared_ptr<node::Node>())//, "'Scalar-multiply' a system"
            .def(std::shared_ptr<node::Node>() * self)//, "'Scalar-multiply' a system"
            ;
        }





        template<typename SystemBaseT>
        template<class PyClass>
        void StartSystemVisitor<SystemBaseT>::visit(PyClass& cl) const
        {
            cl
            .def("num_start_points", &SystemBaseT::NumStartPoints,(arg("self")), "Get the number of start points that would be required by the system.  Non-negative, unsigned")
            .def("start_point_d", return_GenStart_ptr<complex_dbl>(),(arg("self"), arg("index")),"Get the k-th start point in double precision")
            .def("start_point_mp", return_GenStart_ptr<mpfr>(),(arg("self"), arg("index")),"Get the k-th start point in current multiple precision")
            ;


        };

        void ExportAllSystems()
        {

            scope current_scope;
            std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
            new_submodule_name.append(".system");
            object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
            current_scope.attr("system") = new_submodule;


            scope new_submodule_scope = new_submodule;
            new_submodule_scope.attr("__doc__") = "Systems of functions, for tracking &c.";

            ExportPatch();
            ExportSystem();
            ExportStartSystems();
        }

        // Pickle support for Patch through its Boost serialization, which keeps every coefficient
        // at its own precision (#672).
        struct PatchPickleSuite : boost::python::pickle_suite
        {
            static boost::python::tuple getinitargs(Patch const&)
            {
                return boost::python::make_tuple();
            }

            static boost::python::object getstate(Patch const& p)
            {
                std::ostringstream oss;
                {
                    boost::archive::text_oarchive oa(oss);
                    oa << p;
                }
                return boost::python::str(oss.str());
            }

            static void setstate(Patch& p, boost::python::object state)
            {
                std::string s = boost::python::extract<std::string>(state)();
                std::istringstream iss(s);
                {
                    boost::archive::text_iarchive ia(iss);
                    ia >> p;
                }
            }
        };

        // #672: a patch is one linear equation per variable group, sum_j c_j x_j = 1, over the
        // group's variables (its homogenizing variable included).  Python sees, compares, stores and
        // builds one; a System hands out a copy and takes one on the same variable groups.
        void ExportPatch()
        {
            class_<Patch>("Patch",
                "The patch of a homogenized system: for each variable group, one linear equation "
                "sum_j c_j x_j = 1 over the group's variables (its homogenizing variable included), which "
                "picks one point of each projective line.  Get a system's with System.get_patch(), replace "
                "it with System.set_patch(), or build one from given coefficients with "
                "Patch(coefficients), one vector per variable group.  Two patches are equal when their "
                "groups are the same sizes and their coefficients are the same numbers exactly; the "
                "precision a patch is currently working at plays no part.",
                init<>())
            .def("__init__", make_constructor(
                +[](boost::python::list const& coefficients) -> std::shared_ptr<Patch>
                {
                    std::vector<Vec<complex_mp>> vectors;
                    std::vector<unsigned> sizes;
                    for (boost::python::ssize_t ii = 0; ii < len(coefficients); ++ii)
                    {
                        vectors.push_back(extract<Vec<complex_mp>>(coefficients[ii])());
                        if (vectors.back().size() == 0)
                            throw InvalidArgument("Patch: variable group " + std::to_string(ii)
                                                  + " has no coefficients; every group has at least one variable");
                        sizes.push_back(static_cast<unsigned>(vectors.back().size()));
                    }
                    return std::make_shared<Patch>(sizes, vectors);
                }, default_call_policies(), (arg("coefficients"))),
                "A patch with the given coefficients: a list with one vector of complex_mp per variable "
                "group, in the order of the system's variable groups, each as long as its group (the "
                "homogenizing variable included).  Each coefficient is kept at its own precision.")
            .add_property("num_variable_groups", &Patch::NumVariableGroups,
                "The number of variable groups the patch covers: one equation for each.")
            .add_property("num_variables", &Patch::NumVariables,
                "The number of variables the patch covers, homogenizing variables included: the length of a point it evaluates at.")
            .add_property("variable_group_sizes",
                +[](Patch const& p)
                {
                    boost::python::list sizes;
                    for (auto s : p.VariableGroupSizes())
                        sizes.append(s);
                    return sizes;
                },
                "The number of variables in each group, homogenizing variable included, as a list.")
            .add_property("coefficients",
                +[](Patch const& p)
                {
                    boost::python::list groups;
                    for (auto const& c : p.Coefficients())
                        groups.append(Vec<complex_mp>(c));
                    return groups;
                },
                "The coefficients, a list with one array of complex_mp per variable group, each entry at "
                "the precision it is stored at (a drawn patch is drawn at the largest precision allowed).  "
                "A copy: changing it does not change the patch.")
            .add_property("precision", +[](Patch const& p){ return p.Precision(); },
                "The precision, in digits, the patch is working at: that of the last multiprecision point "
                "it evaluated at.  Its coefficients keep their own precision whatever this is.")
            .def("eval",
                +[](Patch const& p, Vec<complex_dbl> const& x) -> Vec<complex_dbl>
                {
                    if (static_cast<unsigned>(x.size()) != p.NumVariables())
                        throw InvalidArgument("Patch.eval: a point of " + std::to_string(x.size())
                            + " coordinates for a patch on " + std::to_string(p.NumVariables()) + " variables");
                    return p.Eval(x);
                }, (arg("self"), arg("point")),
                "The values of the patch's equations at a point, sum_j c_j x_j - 1 for each variable group: "
                "all zero when the point fits the patch.  The point is in the system's internal coordinates "
                "(homogenizing variables included), as long as num_variables.  A double point gives double "
                "values; a multiprecision point gives values at its precision.")
            .def("eval",
                +[](Patch const& p, Vec<complex_mp> const& x) -> Vec<complex_mp>
                {
                    if (static_cast<unsigned>(x.size()) != p.NumVariables())
                        throw InvalidArgument("Patch.eval: a point of " + std::to_string(x.size())
                            + " coordinates for a patch on " + std::to_string(p.NumVariables()) + " variables");
                    return p.Eval(x);
                }, (arg("self"), arg("point")),
                "The values of the patch's equations at a multiprecision point, at the point's precision.")
            .def(self == self)
            .def(self != self)
            .def("__str__", +[](Patch const& p){ std::ostringstream oss; oss << p; return oss.str(); })
            .def_pickle(PatchPickleSuite())
            ;
            // a patch can change (set_patch takes a copy, but a Patch object is not frozen), so it
            // has equality and no hash
            scope().attr("Patch").attr("__hash__") = object();
        }

        void call_simplify(object obj){
                System& sys=extract<System&>(obj)();
                Simplify(sys);
            };

        // Pickle support for System, backed by the same Boost text-archive serialization that
        // bertini::Clone and the MPI system-broadcast use.  setstate applies the same
        // post-deserialize fixups as Clone: rebuild the SLP's derivatives (the archived SLP's
        // derivative outputs do not round-trip faithfully) and normalize precision across the tree.
        // This makes copy.copy / copy.deepcopy work and lets Systems cross process boundaries
        // (multiprocessing).  Loading re-interns (System::serialize, ADR-0068), so the result's
        // variables ARE the original's, and the copy can be combined with what it was copied from.
        struct SystemPickleSuite : boost::python::pickle_suite
        {
            static boost::python::tuple getinitargs(System const&)
            {
                return boost::python::make_tuple();
            }

            static boost::python::object getstate(System const& sys)
            {
                std::ostringstream oss;
                {
                    boost::archive::text_oarchive oa(oss);
                    oa << sys;
                }
                return boost::python::str(oss.str());
            }

            static void setstate(System& sys, boost::python::object state)
            {
                std::string s = boost::python::extract<std::string>(state)();
                std::istringstream iss(s);
                {
                    boost::archive::text_iarchive ia(iss);
                    ia >> sys;
                }
                sys.Differentiate();
                // the precision self-assignment that used to sit here is unnecessary: a System
                // carries no precision, and the first evaluation after load materializes it from
                // the point it is handed (ADR-0057)
            }
        };

        void ExportSystem()
        {

            // System class
        class_<System, std::shared_ptr<System> >("System", "The type in Bertini for systems of simultaneous equations.  Add functions and variable groups via member functions.", init<>())
            .def(init< std::vector<std::shared_ptr<node::Node>> >((arg("functions")), "Construct a System from a list of functions (bare expressions).  The variables are auto-discovered from the functions and placed into a single affine variable group, ordered alphabetically by name."))
            .def(SystemVisitor<System>())
            .def_pickle(SystemPickleSuite())
            ;

            // free functions
            def("concatenate", &Concatenate,(arg("self"), arg("other")), "concatenate two Systems to produce a new one.  Appends the second's functions onto a copy of the first.  The two must be over the same variables, in the same groups and the same order; variables are canonical by name, so systems built over the same names, clones, deep copies and unpickled systems all qualify.  A system that declares no variables takes the other's.  If exactly one is patched, the result takes that patch.");
            def("clone", &Clone,(arg("self")), "Copy a System.  The copy shares the immutable node DAG (variables, functions, subexpressions) with the original but gets its own evaluation memory, so it is safe to evaluate concurrently AND its variables line up with the original's -- which is what lets you clone a set-up system, give the clone different functions, and concatenate the two (issue #256).  Adding/removing functions on one does not affect the other.  copy.deepcopy and pickle give a copy that combines with the original just as well; they go through an archive, which a clone does not need to.");
            class_<Gamma>("Gamma",
                "The gamma a homotopy is built with: none, a random one, or a stated number.  A builder takes one and has no default.  "
                "From Python say gamma='none', gamma='random' or gamma=<a number> to the functions that build homotopies; they make this.",
                no_init)
                .def("none", &Gamma::None, "No gamma: the straight segment, with no gamma anywhere in the arithmetic.")
                .staticmethod("none")
                .def("random", &Gamma::Random, "A random gamma of modulus one, drawn where the homotopy that takes it says.")
                .staticmethod("random")
                .def("value",
                    +[](std::shared_ptr<node::Node> const& number){ return Gamma::Value(ExactNumber::FromNode(number)); },
                    (arg("number")),
                    "A stated gamma, from a number node.  The number 1 is no gamma at all, so value(1) is none(); zero is refused.")
                .staticmethod("value")
                .def("is_none", &Gamma::IsNone, (arg("self")), "Whether there is no gamma.")
                .def("is_random", &Gamma::IsRandom, (arg("self")), "Whether gamma is to be drawn.")
                .def("is_stated", &Gamma::IsStated, (arg("self")), "Whether gamma is a stated number other than 1.")
                .def("stated_value",
                    +[](Gamma const& gamma){ return gamma.StatedValue().AsNode(); },
                    (arg("self")), "The stated number, as a number node.  Raises unless is_stated().")
                .def("__repr__",
                    +[](Gamma const& gamma) -> std::string {
                        if (gamma.IsNone())
                            return "<gamma: none>";
                        if (gamma.IsRandom())
                            return "<gamma: random>";
                        auto const parts = gamma.StatedValue().DisplayParts();
                        return "<gamma: " + parts.first + (parts.second.empty() || parts.second == "0" ? "" : " + " + parts.second + "*I") + ">";
                    })
                ;

            class_<ParameterHomotopy>("ParameterHomotopy",
                "The homotopy between two members of a family: the family's system, with a path variable, in which every parameter runs from a start value at t = 1 to a target value at t = 0.  "
                "Made by bertini.parameter_homotopy(family, gamma=...).  It is built once for a family and a choice of gamma; specialize(start=..., target=...) gives a copy its start and target, "
                "and system is the System a tracker is given.  The start gives every parameter a value; the target names what moves, and what it does not name, or names with the value it has at the start, is held.",
                no_init)
                .add_property("family", +[](ParameterHomotopy const& self){ return self.Family(); },
                    "The family the homotopy is of, as it was given.")
                .add_property("system", +[](ParameterHomotopy const& self){ return self.AsSystem(); },
                    "The homotopy as a System with a path variable: what a tracker is given.  It refuses to be evaluated until the homotopy has its start and target, and its gamma if that is drawn.")
                .add_property("is_projectivized", &ParameterHomotopy::IsProjectivized,
                    "Whether the homotopy is over projective coordinates that the family was not given in.")
                .add_property("_gamma", +[](ParameterHomotopy const& self){ return self.ChosenGamma(); },
                    "The gamma the homotopy was built with, as a Gamma.  Use gamma.")
                .def("has_start_and_target", &ParameterHomotopy::HasStartAndTarget, (arg("self")), "Whether the start and target have been given.")
                .add_property("start_system", +[](ParameterHomotopy const& self){ return self.StartSystem(); },
                    "The family as the homotopy was built from it, at the start values: the homotopy at t = 1, as a System with no path variable.  "
                    "It is over the homotopy's coordinates and patch.  Raises until the homotopy has its start and target.")
                .add_property("target_system", +[](ParameterHomotopy const& self){ return self.TargetSystem(); },
                    "The family as the homotopy was built from it, at the target values: the homotopy at t = 0, as a System with no path variable, "
                    "which is the system the paths end on.  Raises until the homotopy has its start and target.")
                .def("has_every_value", &ParameterHomotopy::HasEveryValue, (arg("self")),
                    "Whether the homotopy can be evaluated: it has its start and target, and its gamma if that is drawn.")
                .def("_specialize",
                    +[](ParameterHomotopy const& self,
                        boost::python::list const& start_parameters, boost::python::list const& start_values,
                        boost::python::list const& start_slices_of_the_system, boost::python::list const& start_slices,
                        boost::python::list const& target_parameters, boost::python::list const& target_values,
                        boost::python::list const& target_slices_of_the_system, boost::python::list const& target_slices,
                        boost::python::object const& gamma) {
                        auto const start = ParameterValuesFromLists(start_parameters, start_values, start_slices_of_the_system, start_slices);
                        auto const target = ParameterValuesFromLists(target_parameters, target_values, target_slices_of_the_system, target_slices);
                        if (gamma.is_none())
                            return self.Specialize(start, target);
                        std::shared_ptr<node::Node> const as_a_node = boost::python::extract<std::shared_ptr<node::Node>>(gamma)();
                        return self.Specialize(start, target, ExactNumber::FromNode(as_a_node));
                    },
                    (arg("self"), arg("start_parameters"), arg("start_values"), arg("start_slices_of_the_system"), arg("start_slices"),
                     arg("target_parameters"), arg("target_values"), arg("target_slices_of_the_system"), arg("target_slices"), arg("gamma")),
                    "A copy of the homotopy with a start and a target, each as two pairs of lists, and the gamma drawn for it as a number node, or None.  Use specialize.")
                .def("_moving_parameters",
                    +[](ParameterHomotopy const& self) {
                        auto const& moving = self.MovingParameters();
                        boost::python::list symbols;
                        for (auto const& symbol : moving.symbols)
                            symbols.append(symbol);
                        boost::python::list rows_of_slices;
                        for (auto const& entry : moving.rows_of_slices)
                        {
                            boost::python::list rows;
                            for (auto const row : entry.second)
                                rows.append(row);
                            rows_of_slices.append(boost::python::make_tuple(entry.first, rows));
                        }
                        std::ostringstream in_words;
                        in_words << moving;
                        return boost::python::make_tuple(symbols, rows_of_slices, in_words.str());
                    },
                    (arg("self")),
                    "What moves between the start and target: the symbols, the rows of each slice, and both in words.  Use moving_parameters.")
                ;

            def("make_parameter_homotopy_projectivized", &MakeParameterHomotopyProjectivized, (arg("family"), arg("gamma")),
                "The parameter homotopy of a family, over projective coordinates: the family is homogenized and patched first, on a copy.  A family that is projective already is taken as it is.  Raises UnsuitableSystem when the family cannot be written projectively.  gamma is a Gamma.  Use bertini.parameter_homotopy.");
            def("make_parameter_homotopy_as_given", &MakeParameterHomotopyAsGiven, (arg("family"), arg("gamma")),
                "The parameter homotopy of a family, over the coordinates the family is given in.  gamma is a Gamma.  Use bertini.parameter_homotopy(family, gamma=..., projectivize=False).");

            // each builder twice: without a name, it names the path variable t (or t_1, t_2, ... when a
            // variable has that name); with one, it uses that name, and refuses an empty one
            def("make_straight_line_homotopy",
                +[](System const& target, System const& start, Gamma const& gamma) {
                    return MakeStraightLineHomotopy(target, start, gamma);
                },
                (arg("target"), arg("start"), arg("gamma")),
                "Form the straight-line homotopy H = (1-t)*target + gamma*t*start, in which every row deforms, with the path variable added: named t, or t_1, t_2, ... when a variable of the systems has that name, unless path_variable names it.  At t=1 the homotopy is gamma*start (so start's solutions are its roots) and at t=0 it is target.  When either system carries a structured block (e.g. a products-of-linears start system) the two are combined with a blend block; otherwise node arithmetic is used.  gamma is a Gamma and has no default.  Use nag_algorithm.straight_line_homotopy.");
            def("make_straight_line_homotopy",
                +[](System const& target, System const& start, Gamma const& gamma, std::string const& path_variable) {
                    return MakeStraightLineHomotopy(target, start, gamma, path_variable);
                },
                (arg("target"), arg("start"), arg("gamma"), arg("path_variable")));
            def("make_straight_line_homotopy_with_fixed_rows",
                +[](System const& target, System const& start, System const& fixed, Gamma const& gamma) {
                    return MakeStraightLineHomotopy(target, start, fixed, gamma);
                },
                (arg("target"), arg("start"), arg("fixed"), arg("gamma")),
                "Form the straight-line homotopy that holds the rows of fixed and deforms only the others: H = [ fixed's blocks ; (1-t)*target + gamma*t*start ].  The path variable is named t, or t_1, t_2, ... when a variable of the systems has that name, unless path_variable names it.  The fixed rows stay as their own blocks (evaluated once, with no gamma, contributing zero to dH/dt).  target and start hold just the rows that deform and share fixed's variable structure.  The fixed rows come first; the system the endpoints solve is fixed concatenated with target.  gamma is a Gamma and has no default.  Use nag_algorithm.straight_line_homotopy.");
            def("make_straight_line_homotopy_with_fixed_rows",
                +[](System const& target, System const& start, System const& fixed, Gamma const& gamma, std::string const& path_variable) {
                    return MakeStraightLineHomotopy(target, start, fixed, gamma, path_variable);
                },
                (arg("target"), arg("start"), arg("fixed"), arg("gamma"), arg("path_variable")));




            def("simplify", &call_simplify,(arg("self")), "Perform all possible simplifications.  Has side effects of modifying your functions, if held separately.  Shared nodes between multiple systems may have adverse effects");

            def("intern_system",
                +[](boost::python::object system_obj){
                    // Extract the HOLDER's shared_ptr, not a converter temporary: boost.python's
                    // from-python shared_ptr conversion mints an ephemeral control block that dies
                    // at end of call, which would immediately expire the intern table's weak_ptr.
                    // The holder's control block lives exactly as long as the Python object.
                    std::shared_ptr<System>& held = boost::python::extract<std::shared_ptr<System>&>(system_obj)();
                    // the representative is sealed, so its structural mutators raise; handing
                    // Python a non-const pointer is safe in the same sense the C++ const is
                    return std::const_pointer_cast<System>(InternSystem(held));
                },
                (arg("system")),
                "Hash-cons a System: return the live SEALED representative with an equal content_digest() if one exists, else seal and register this one.  Two equal systems interned in one session come back as the SAME object (s1 is s2).  The representative is sealed -- structural mutators raise; clone() it to get a mutable copy.  The intern table holds systems weakly, so it never keeps them alive on its own.");

            def("symbolic_jacobian",
                +[](boost::python::object functions, boost::python::object variables) {
                    boost::python::stl_input_iterator<std::shared_ptr<node::Node>> fbegin(functions), fend;
                    std::vector<std::shared_ptr<node::Node>> funcs(fbegin, fend);
                    boost::python::stl_input_iterator<std::shared_ptr<node::Variable>> vbegin(variables), vend;
                    bertini::VariableGroup vars(vbegin, vend);
                    auto J = bertini::SymbolicJacobian(funcs, vars);
                    boost::python::list rows;
                    for (std::size_t i = 0; i < J.rows; ++i) {
                        boost::python::list row;
                        for (std::size_t j = 0; j < J.cols; ++j)
                            row.append(J.entries[i*J.cols + j]);
                        rows.append(row);
                    }
                    return rows;
                },
                (arg("functions"), arg("variables")),
                "The symbolic Jacobian of a list of functions with respect to a list of variables: J[i][j] = d functions[i] / d variables[j], as a list of rows of expression nodes.  Purely symbolic (no evaluation).  Prefer bertini.jacobian(...), which returns a 2-D numpy object array.");

        }

        void ExportStartSystems()
        {

            { // enter a scope for config types
                scope current_scope;
                std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
                new_submodule_name.append(".start_system");
                object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
                current_scope.attr("start_system") = new_submodule;

                scope new_submodule_scope = new_submodule;

                ExportStartSystemBase();
                ExportTotalDegree();
                ExportRootsOfUnity();
            }
        }



        void ExportStartSystemBase()
        {
            //
            // StartSystem class
            class_<StartSystemWrap, boost::noncopyable, bases<System>, std::shared_ptr<start_system::StartSystem> >("AbstractStartSystem", no_init)
            .def(StartSystemVisitor<start_system::StartSystem>())
            ;
        }



        void ExportTotalDegree()
        {
            // The total-degree start system is now built from random linear products (generic
            // position); it has no per-variable "random value" (that was the roots-of-unity start,
            // now TotalDegreeBinomial).  It evaluates through a products-of-linears block.
            class_<start_system::TotalDegreeLinearProduct, bases<start_system::StartSystem>, std::shared_ptr<start_system::TotalDegreeLinearProduct> >("TotalDegreeLinearProduct",init<System const&>())
            ;
        }

        void ExportRootsOfUnity()
        {
            // The roots-of-unity start system: x_i^{d_i} - r_i (formerly misnamed "TotalDegreeLinearProduct").
            // A structured, teaching/novelty start; kept reachable but not the default.
            class_<start_system::TotalDegreeBinomial, bases<start_system::StartSystem>, std::shared_ptr<start_system::TotalDegreeBinomial> >("TotalDegreeBinomial",init<System const&>())
            .def("random_value", &start_system::TotalDegreeBinomial::RandomValue<complex_dbl>,(arg("self"), arg("index")), "Get the k-th random value, in double precision")
            .def("random_value", &start_system::TotalDegreeBinomial::RandomValue<mpfr>,(arg("self"), arg("index")), "Get the k-th random value, in current multiple precision")
            .def("random_values", &start_system::TotalDegreeBinomial::RandomValues,(arg("self")), return_value_policy<copy_const_reference>(), "Get (a reference to) the random values for the start system, as Nodes")
            ;
        }
    }
}
