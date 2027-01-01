//This file is part of Bertini 2.
//
//python_bindings/src/records_export.cpp is free software: you can redistribute it
//and/or modify it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//It is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY.
//See the GNU General Public License for more details.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license, as well as COPYING.
// Bertini2 is provided with permitted additional terms in the b2/licenses/ directory.

/** \file records_export.cpp
\brief The `records` submodule: bindings for the structured records directory.

The directory format is plain text (that is the point: docs/records/b2rec-2.md),
so Python READS it with json/pandas, no bindings needed.  These bindings exist for
WRITING through the one C++ implementation -- session-journal appends (one writer per
file), content-addressed definitions, and the derived-view renderers -- so both faces
of bertini2 produce byte-identical structure.
*/

#include <boost/json.hpp>

#include "records_export.hpp"
#include <bertini2/records/records_directory.hpp>
#include <bertini2/records/load_system.hpp>
#include <bertini2/records/solver_recording.hpp>
#include <bertini2/records/what_each_path_runs_with.hpp>
#include <bertini2/system/system.hpp>
#include "parameter_values_from_python.hpp"

namespace bertini { namespace python {

namespace {

    std::shared_ptr<records::RecordsDirectory> MakeDirectory(std::string const& path)
    {
        // the process-shared instance: one session history file per directory per
        // process, however many RecordsDirectory objects Python constructs
        return records::RecordsDirectory::Shared(path);
    }

    void AppendJson(records::RecordsDirectory& self, std::string const& record_json)
    {
        self.Append(boost::json::parse(record_json).as_object());
    }

    std::string PutDefinitionWrapper(records::RecordsDirectory& self,
                                     std::string const& content, std::string const& kind,
                                     std::string const& external_id, std::string const& label)
    {
        return self.PutDefinition(content, kind,
                                  external_id.empty() ? std::nullopt
                                                      : std::optional<std::string>(external_id),
                                  label);
    }

    void AnnotateJson(records::RecordsDirectory& self, std::string const& run_id,
                      long long index, std::string const& key, std::string const& value_json)
    {
        self.Annotate(run_id, static_cast<std::int64_t>(index), key,
                      boost::json::parse(value_json));
    }

    std::string RootString(records::RecordsDirectory const& self)
    {
        return self.Root().string();
    }

} // unnamed namespace

void ExportRecords()
{
    using namespace boost::python;

    scope current_scope;
    std::string new_submodule_name(extract<const char*>(current_scope.attr("__name__")));
    new_submodule_name.append(".records");
    object new_submodule(borrowed(PyImport_AddModule(new_submodule_name.c_str())));
    current_scope.attr("records") = new_submodule;

    scope new_submodule_scope = new_submodule;
    new_submodule_scope.attr("__doc__") =
        "The structured records directory (record schema b2rec/2): durable, plain-text "
        "records of computations.  READ it with json/pandas -- no bertini required; these "
        "bindings are for WRITING through the single C++ implementation.";

    class_<records::RecordsDirectory, std::shared_ptr<records::RecordsDirectory>, boost::noncopyable>
        ("RecordsDirectory", no_init)
        .def("__init__", make_constructor(&MakeDirectory),
            "Open (creating if needed) the structured records directory at the given path, "
            "writing its self-documenting README.txt on first creation.  Raises InvalidArgument "
            "when the directory was written in another record format.")
        .def("root", &RootString, (arg("self")), "The directory's root path.")
        .def("append", &AppendJson, (arg("self"), arg("record_json")),
            "Append one record (a JSON object as a string) to this session's history file.  "
            "One writer per file; flushed per record.")
        .def("put_definition", &PutDefinitionWrapper,
            (arg("self"), arg("content"), arg("kind"), arg("external_id") = "", arg("label") = ""),
            "Store a definition under the given kind folder ('systems'/'configs'/'givens'); "
            "returns the id (SHA-256 of the bytes unless external_id names it).  An optional "
            "label weaves a role into the filename (e.g. 'start_points') -- presentation only.")
        .def("annotate", &AnnotateJson,
            (arg("self"), arg("run"), arg("index"), arg("key"), arg("value_json")),
            "Attach metadata to a recorded point: appends an annotation record for "
            "({run, index}) with the given key and JSON-encoded value.  Newest wins "
            "per (point, key); readers merge annotations beside the point they describe.")
        .def("run_file",
            +[](records::RecordsDirectory const& self, std::string const& run_id) {
                boost::python::list out;
                for (auto const& line : self.RunFile(run_id))
                    out.append(boost::json::serialize(line));
                return out;
            },
            (arg("self"), arg("run_id")),
            "Every line of the run's file (its header first), each as a JSON string.  Empty when "
            "nothing is recorded for that run.")
        .def("path_rows",
            +[](records::RecordsDirectory const& self, std::string const& run_id) {
                boost::python::list out;
                for (auto const& row : self.PathRows(run_id))
                    out.append(boost::json::serialize(row));
                return out;
            },
            (arg("self"), arg("run_id")),
            "Every row of the run's paths file, each as a JSON string of an object whose keys are "
            "the names the file's first line gives its fields.  Empty when nothing is recorded for "
            "that run.")
        .def("refresh_index", &records::RecordsDirectory::RefreshIndex, (arg("self")),
            "(Re)write INDEX.txt: one line per run.  Reads the whole directory; no solve does this.")
        .def("describe", &records::RecordsDirectory::Describe, (arg("self")),
            "One human line: how much is here.")
        .def("get_definition", &records::RecordsDirectory::GetDefinition, (arg("self"), arg("id")),
            "The stored definition document with the given id (the content of the file under "
            "definitions/), as a string.  Raises RuntimeError if there is no such definition.")
        .def("has_definition",
            static_cast<bool (records::RecordsDirectory::*)(std::string const&) const>(&records::RecordsDirectory::HasDefinition),
            (arg("self"), arg("id")),
            "Whether a definition with the given id is stored.")
        ;

    def("load_start_points",
        &records::LoadStartPoints,
        with_custodian_and_ward_postcall<0, 3>(),
        (arg("directory"), arg("id"), arg("target")),
        "A UserStartSystem serving the start points a run recorded, digit for digit: `id` is the "
        "run header's `start_points` field.  Raises RuntimeError when there is no such definition.");

    def("dehomogenize_recorded_point",
        +[](System const& system, std::string const& point_json, bool is_double) {
            // as a solve takes its endpoints to the user's coordinates, and as the records write
            // a point: so the text is what a solve would have written
            auto const point = boost::json::parse(point_json).as_array();
            if (is_double)
                return boost::json::serialize(records::EncodePoint(
                    system.DehomogenizePoint(records::DecodePoint<complex_dbl>(point))));
            return boost::json::serialize(records::EncodePoint(
                system.DehomogenizePoint(records::DecodePoint<complex_mp>(point))));
        },
        (arg("system"), arg("point_json"), arg("is_double")),
        "A point a run recorded in the solver's coordinates (a path row's `endpoint`, as JSON text), "
        "taken to the user's coordinates with the system's variable structure, and written as the "
        "records write a point.  `is_double` says whether the run computed in double precision "
        "(its ask's tracker is 'double').  The system is the run's target homogenized, for a "
        "zero-dimensional solve of a system, or the run header's `tracked_target`.");

    def("_recorded_point",
        +[](std::string const& point_json, bool is_double) -> boost::python::object {
            auto const point = boost::json::parse(point_json).as_array();
            if (is_double)
                return boost::python::object(records::DecodePoint<complex_dbl>(point));
            return boost::python::object(records::DecodePoint<complex_mp>(point));
        },
        (arg("point_json"), arg("is_double")),
        "A point as the records write it (a solution's `point` in a run's answers, as JSON text), read back "
        "exactly: each coordinate a double when `is_double`, and otherwise a multiprecision number at the "
        "digits the record gives it.");

    def("_recorded_parameter_homotopy_run",
        +[](records::RecordsDirectory const& directory, std::string const& run_id) {
            auto const run_file = directory.RunFile(run_id);
            auto const recorded = records::ReadRecordedParameterHomotopy(directory, run_file);
            auto const table = records::ReadPathTable(run_file);
            boost::python::list target_values_of_each_path, place_of_each_target;
            for (std::size_t path = 0; path < table.num_paths; ++path)
            {
                auto const target = recorded.homotopies.at(table.HomotopyOfPath(path)).second;
                target_values_of_each_path.append(ParameterValuesAsDict(recorded.values.at(target)));
                place_of_each_target.append(target);
            }
            return boost::python::make_tuple(recorded.homotopy, recorded.homotopy.PreparedFamily(),
                                             target_values_of_each_path, place_of_each_target);
        },
        (arg("directory"), arg("run_id")),
        "What the run's file of a recorded solve of a family's parameter homotopy says: the tuple of the parameter "
        "homotopy made again from its definition, with gamma as stated; the family as the homotopy prepared it, whose "
        "variables take an endpoint to the user's coordinates; for each path, the values at its target as a dict; and "
        "for each path, the place of its target values among the run's sets of values.  Raises ParseError for a run "
        "that is not a solve of a parameter homotopy.");

    def("load_system",
        +[](records::RecordsDirectory const& directory, std::string const& digest_hex) {
            // the representative is sealed; a non-const handle is safe in the same sense the
            // C++ const is (structural mutators raise) -- see intern_system
            return std::const_pointer_cast<System>(records::LoadSystem(directory, digest_hex));
        },
        (arg("directory"), arg("digest")),
        "Load the system archived under the given content digest in the records directory: "
        "decode its canonical encoding, verify the rebuilt system's content_digest() equals the "
        "digest it was filed under, and intern it (an equal system already alive in this process "
        "comes back as that object).  Raises RuntimeError when there is no such definition, when "
        "the encoding cannot be read by this build, or when the digests differ.");
}

}} // namespaces
