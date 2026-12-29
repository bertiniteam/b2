// python/nid_datatypes_export.cpp — NID result data type registrations (Slice, WitnessSet, NIDResult).
// These are pure data types; no algorithm class_<> instantiations needed.

#include "numerical_irreducible_decomposition_export.hpp"
#include <boost/python/copy_const_reference.hpp>
#include <boost/python/stl_iterator.hpp>
#include <functional>
#include <sstream>
#include <bertini2/system/slice_valued_parameter.hpp>
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>

namespace bertini{
    namespace python{

        using complex_dbl = std::complex<double>;

        // pickle via boost serialization -- so Slice / WitnessSet / NID result round-trip through
        // pickle, copy, and deepcopy (and, in C++, through MPI / threads).  Mirrors the suites in
        // system_export.cpp and mpfr_export.cpp.  WitnessSet restores its system's differentiated
        // state in its own serialization load(), so setstate needs no extra fixup here.
        template<typename T>
        struct BoostSerializePickle : boost::python::pickle_suite
        {
            static boost::python::tuple getinitargs(T const&){ return boost::python::make_tuple(); }

            static boost::python::object getstate(T const& obj)
            {
                std::ostringstream oss;
                { boost::archive::text_oarchive oa(oss); oa << obj; }
                return boost::python::str(oss.str());
            }

            static void setstate(T& obj, boost::python::object state)
            {
                std::string s = boost::python::extract<std::string>(state)();
                std::istringstream iss(s);
                { boost::archive::text_iarchive ia(iss); ia >> obj; }
            }
        };

        // ---- Slice: the linear part of a witness set -----------------------------------------
        // A Slice is a stack of linear forms M [x ; 1] (one row per form, the trailing column the
        // constant term), backed by a LinearFormsBlock.  Read-mostly: the factories build one,
        // then it is carried around, evaluated, row-subset, and dropped into a System.
        void ExportSlice(){
            class_<Slice>("Slice", "A linear slice of affine/projective space: a stack of linear forms M [x ; 1].", init<>())
            .def("from_coefficients",
                +[](VariableGroup const& v, bertini::Mat<complex_mp> const& aug, bool homogeneous){
                    return Slice::FromCoefficients(v, aug, homogeneous);
                },
                (arg("variables"), arg("coefficients"), arg("homogeneous")=false),
                "Build a slice from an augmented coefficient matrix: one row per linear form, num_variables+1 columns, the trailing column carrying each form's constant term (zero, for a homogeneous slice).")
            .staticmethod("from_coefficients")
            .def("through_point",
                +[](VariableGroup const& v, bertini::Mat<complex_mp> const& coefficients, bertini::Vec<complex_mp> const& point){
                    return Slice::ThroughPoint(v, coefficients, point);
                },
                (arg("variables"), arg("coefficients"), arg("point")),
                "Build an affine slice through a point from a bare (non-augmented) coefficient block: assembles [A | -A*p], so every form vanishes at the point.")
            .staticmethod("through_point")
            .def("random_complex",
                +[](VariableGroup const& v, unsigned dim, bool homogeneous, bool orthogonal, boost::python::object through_point){
                    if (through_point.is_none())
                        return Slice::RandomComplex(v, dim, homogeneous, orthogonal);
                    bertini::Vec<complex_mp> p = boost::python::extract<bertini::Vec<complex_mp>>(through_point)();
                    return Slice::RandomComplex(v, dim, homogeneous, orthogonal, &p);
                },
                (arg("variables"), arg("dim"), arg("homogeneous")=false, arg("orthogonal")=true, arg("through_point")=boost::python::object()),
                "A random complex linear slice of `dim` dimensions (forms) on the given variables.  through_point (if given) is a point the slice must pass through.")
            .staticmethod("random_complex")
            .def("random_real",
                +[](VariableGroup const& v, unsigned dim, bool homogeneous, bool orthogonal, boost::python::object through_point){
                    if (through_point.is_none())
                        return Slice::RandomReal(v, dim, homogeneous, orthogonal);
                    bertini::Vec<complex_mp> p = boost::python::extract<bertini::Vec<complex_mp>>(through_point)();
                    return Slice::RandomReal(v, dim, homogeneous, orthogonal, &p);
                },
                (arg("variables"), arg("dim"), arg("homogeneous")=false, arg("orthogonal")=true, arg("through_point")=boost::python::object()),
                "A random real linear slice of `dim` dimensions (forms) on the given variables.  through_point (if given) is a point the slice must pass through.")
            .staticmethod("random_real")
            .def("coefficients",
                +[](Slice const& s){ return bertini::Mat<complex_mp>(s.Coefficients()); },
                (arg("self")),
                "The augmented coefficient matrix (one row per linear form, num_variables+1 columns; the trailing column is the constant term).  These rows are ready-made factors for a products-of-linears block.")
            .def("dimension", &Slice::Dimension, (arg("self")), "the dimension of the slice -- the number of linear forms")
            .def("num_variables", &Slice::NumVariables, (arg("self")), "the number of variables the slice is a function of")
            .def("is_homogeneous", &Slice::IsHomogeneous, (arg("self")), "whether the slice was authored without constant terms")
            .def("eval",
                +[](Slice const& s, bertini::Vec<complex_dbl> const& x){ return s.Eval(x); },
                (arg("self"), arg("x")), "evaluate the linear forms at x, in double precision")
            .def("eval",
                +[](Slice const& s, bertini::Vec<complex_mp> const& x){ return s.Eval(x); },
                (arg("self"), arg("x")), "evaluate the linear forms at x, in multiple precision")
            .def("variables",
                +[](Slice const& s){ return s.Variables(); },
                (arg("self")), "the variables the slice is a function of, as a VariableGroup")
            .def("as_system", &Slice::AsSystem, (arg("self")), "a standalone System whose functions are exactly this slice's linear forms")
            .def("concatenate", &Slice::Concatenate, (arg("self"), arg("other")), "a new slice stacking this slice's forms on top of other's (both on the same variables); `top & bottom` is the same")
            .def("__and__", &Slice::Concatenate, "this slice's linear forms and then the other's: the points on the result are the points on both")
            .def("_translated", &Slice::Translated, (arg("self"), arg("v")),
                "A new slice with the same directions, moved by a vector of multiprecision numbers.  Use translated.")
            .def("head", &Slice::Head, (arg("self"), arg("m")), "a new slice over the same variables, built from the first m linear forms")
            .def("tail", &Slice::Tail, (arg("self"), arg("m")), "a new slice over the same variables, built from the last m linear forms")
            .def("rows",
                +[](Slice const& s, boost::python::list const& indices){
                    std::vector<unsigned> idx{
                        boost::python::stl_input_iterator<unsigned>(indices),
                        boost::python::stl_input_iterator<unsigned>() };
                    return s.Rows(idx);
                },
                (arg("self"), arg("indices")), "a new slice over the same variables, built from the chosen linear forms")
            .add_property("precision", +[](Slice const& s){ return s.Precision(); }, +[](Slice const& s, unsigned p){ s.Precision(p); },
                "the working precision of the slice, in digits; setting it rounds the slice's working coefficients to it")
            .def("__str__", +[](Slice const& s){ std::ostringstream oss; oss << s; return oss.str(); })
            .def("__repr__", +[](Slice const& s){ std::ostringstream oss; oss << s; return oss.str(); })
            .def_pickle(BoostSerializePickle<Slice>())
            ;
        }

        // ---- SliceValuedParameter: a parameter of a System whose values are slices ------------------
        // A System hands these out; nothing constructs one from Python.  It is a dict key: a
        // named one is its name, an unnamed one its place among its System's slices.
        void ExportSliceValuedParameter(){
            class_<SliceValuedParameter>("SliceValuedParameter",
                "A parameter of a System whose values are slices: the place in the System where a slice goes, and what `system.slices` holds.  "
                "It has no coefficients in it.  It says which slice of the System is meant, and a Slice is a value of it, as a number is a value of a parameter symbol.  "
                "A System hands these out; give one, with a Slice, to specialize, and read `value` for the Slice it holds now.  "
                "One with a name is that name in every System (the family, a member, a homotopy built from them); "
                "one without a name is its place among its System's slices, so take it again from a System made by combining two.  "
                "Two of them are equal when they are the same place; their coefficients are not compared, since they have none.",
                no_init)
            .add_property("name", +[](SliceValuedParameter const& p){ return p.Name(); },
                "the name of the slice in its System; the empty string when it has none")
            .add_property("place", +[](SliceValuedParameter const& p){ return p.Place(); },
                "the place of the slice among its System's slices, counted from 0")
            .def("has_name", &SliceValuedParameter::HasName, (arg("self")), "whether the slice has a name in its System")
            .def("dimension", &SliceValuedParameter::Dimension, (arg("self")), "the number of linear forms a value of this parameter has")
            .def("num_variables", &SliceValuedParameter::NumVariables, (arg("self")), "the number of variables a value of this parameter is a slice of")
            .def("variables",
                +[](SliceValuedParameter const& p){ return p.Variables(); },
                (arg("self")), "the variables a value of this parameter is a slice of, as a VariableGroup")
            .def("_rows",
                +[](SliceValuedParameter const& p, boost::python::list const& rows){
                    std::vector<unsigned> const the_rows{
                        boost::python::stl_input_iterator<unsigned>(rows),
                        boost::python::stl_input_iterator<unsigned>() };
                    return p.Rows(the_rows);
                },
                (arg("self"), arg("rows")),
                "A handle to some of the slice's linear forms, listed by row.  Index the handle: L[-1], L[1:], L[[0, 2]].")
            .def("is_part", &SliceValuedParameter::IsPart, (arg("self")),
                "whether this handle is to some rows of a slice, not the whole slice")
            .def("part_rows",
                +[](SliceValuedParameter const& p){
                    boost::python::list rows;
                    for (auto const row : p.PartRows())
                        rows.append(row);
                    return rows;
                },
                (arg("self")), "the rows a handle to some rows stands for; empty for a handle to a whole slice")
            .def("whole", &SliceValuedParameter::Whole, (arg("self")),
                "the handle to the whole slice: this one, or for a handle to some rows, the one it was taken from")
            .def("__eq__",
                +[](SliceValuedParameter const& p, boost::python::object const& other){
                    boost::python::extract<SliceValuedParameter const&> as_slice_parameter(other);
                    return as_slice_parameter.check() && p == as_slice_parameter();
                })
            .def("__ne__",
                +[](SliceValuedParameter const& p, boost::python::object const& other){
                    boost::python::extract<SliceValuedParameter const&> as_slice_parameter(other);
                    return !(as_slice_parameter.check() && p == as_slice_parameter());
                })
            .def("__hash__",
                +[](SliceValuedParameter const& p){
                    std::size_t h = p.HasName() ? std::hash<std::string>()(p.Name()) : std::hash<std::size_t>()(p.Place());
                    for (auto const row : p.PartRows())
                        h = h * 1000003u + std::hash<unsigned>()(row) + 1u;
                    return h;
                })
            .def("__str__", +[](SliceValuedParameter const& p){ std::ostringstream oss; oss << p; return oss.str(); })
            .def("__repr__", +[](SliceValuedParameter const& p){ std::ostringstream oss; oss << p; return oss.str(); })
            ;
        }

        // ---- WitnessSet ----------------------------------------------------------------------
        template<typename NumT>
        void ExportWitnessSet(std::string const& class_name){
            using WS = nag_datatype::WitnessSet<NumT>;
            using PointContT = nag_datatype::PointCont<bertini::Vec<NumT>>;

            class_<WS>(class_name.c_str(), init<>())
            // build all-at-once from points + slice + system, or incrementally (default ctor + add_point/set_*).
            .def("__init__", make_constructor(
                +[](boost::python::list const& pts, Slice const& slc, bertini::System const& sys){
                    PointContT points{
                        boost::python::stl_input_iterator<bertini::Vec<NumT>>(pts),
                        boost::python::stl_input_iterator<bertini::Vec<NumT>>() };
                    return new WS(points, slc, sys);
                }),
                "construct a witness set from a list of witness points, a slice, and a system")
            .def("degree", &WS::Degree, "the degree of the component, i.e. the number of witness points")
            .def("dimension", &WS::Dimension, "the dimension of the component")
            .def("is_consistent", &WS::IsConsistent, "whether the slice dimension matches the system's underdeterminedness")
            .def("get_point", &WS::GetPoint, return_value_policy<copy_const_reference>(), "get the i-th witness point")
            .def("get_points",
                +[](WS const& w){
                    boost::python::list out;
                    for (auto const& p : w.GetPoints())
                        out.append(p);
                    return out;
                },
                "the witness points, as a list")
            .def("get_slice", &WS::GetSlice, return_internal_reference<>(), "the linear slice of this witness set")
            .def("get_system", &WS::GetSystem, return_internal_reference<>(), "the system this witness set is for")
            // mutators -- build a witness set as you go
            .def("add_point", &WS::AddPoint, (arg("self"), arg("point")), "append a witness point")
            .def("set_points",
                +[](WS& w, boost::python::list const& pts){
                    PointContT points{
                        boost::python::stl_input_iterator<bertini::Vec<NumT>>(pts),
                        boost::python::stl_input_iterator<bertini::Vec<NumT>>() };
                    w.SetPoints(points);
                },
                (arg("self"), arg("points")), "replace the witness points with the given list")
            .def("set_slice", &WS::SetSlice, (arg("self"), arg("slice")), "set the linear slice")
            .def("set_system", &WS::SetSystem, (arg("self"), arg("system")), "set the system")
            .def_pickle(BoostSerializePickle<WS>())
            ;
        }

        template<typename NumT>
        void ExportNIDResult(std::string const& class_name){
            using R = nag_datatype::NumericalIrreducibleDecomposition<NumT>;
            class_<R>(class_name.c_str(), init<>())
            .def("nonempty_codimensions", &R::NonEmptyCodimensions, "the distinct codimensions which contain at least one component")
            .def("num_witness_sets", &R::NumWitnessSets, "the number of stored witness sets")
            .def("get_witness_set", &R::GetWitnessSet, return_internal_reference<>(), "get the i-th stored witness set")
            .def_pickle(BoostSerializePickle<R>())
            ;
        }

        void ExportNIDDataTypes(){
            ExportSlice();
            ExportSliceValuedParameter();
            ExportWitnessSet<complex_dbl>("WitnessSetDoublePrecision");
            ExportWitnessSet<complex_mp>("WitnessSetMultiplePrecision");
            ExportNIDResult<complex_dbl>("NumericalIrreducibleDecompositionDoublePrecision");
            ExportNIDResult<complex_mp>("NumericalIrreducibleDecompositionMultiplePrecision");
        }

}} // namespaces
