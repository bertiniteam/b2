//This file is part of Bertini 2.
//
//records_directory.cpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//records_directory.cpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with records_directory.cpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file records_directory.cpp

\brief The structured records directory implementation (b2rec/2, ADR-0045).
Boost.JSON is used header-only (src.hpp included here, exactly once in the library) so
no new link component is required on any platform.
*/

#include <boost/json/src.hpp>   // header-only Boost.JSON: this TU provides the impl

#include "bertini2/records/records_directory.hpp"
#include "bertini2/records/answers.hpp"
#include "bertini2/common/error.hpp"
#include "stored_files.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <map>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <thread>

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace bertini {
namespace records {

namespace json = boost::json;

namespace {

    constexpr char kReadme[] =
R"(This directory is a structured records directory (record schema b2rec/2): the durable,
self-contained record of numerical algebraic geometry computations (polynomial-system
solves by homotopy continuation).  Written by bertini2 (full spec: docs/records/b2rec-2.md
in the bertini2 repository -- but this file suffices).
It needs no software to read, and you are free to delete it -- the only consequence
is recomputing.

LAYOUT -- three stores, separated by concern:
  history/      WHAT WAS ASKED, WHEN: run headers, declared results, annotations.
                JSON, one object per line (JSONL), one file per writing session
                (one process), named by date.  Every line is small; the data it speaks of lives in
                the other two stores, referred to by id.  Read with eyes, grep, jq,
                or pandas.read_json(..., lines=True).
  runs/         WHAT WAS COMPUTED: two append-only JSONL files per run, at
                    runs/<2 hex>/<run id>.jsonl         the run's file
                    runs/<2 hex>/<run id>.paths.jsonl   the paths file
                The run's file holds the ask and the answers.  It begins with a
                header {"kind":"header", "run", "ask", "producer", "variables",
                "variables_user", "lines_described_in", ...} -- a wandering file
                says what it is, and names LINES.json -- then what each path runs
                with, then the outcome of the
                crossing check at the endgame boundary ({"kind":"midpath"}), then
                the answers: {"kind":"answers"} (thresholds, how many paths ended
                each way, whether the solve is complete) and one {"kind":"target"}
                line for each target, with its solutions in the user's coordinates.
                A run's file with no answers is a run that did not finish; when
                answers are appended again, the last ones count.
                The paths file begins with {"kind":"fields", "fields": [...]}, the
                names of the fields of a row, and then holds one row per completed path:
                a JSON array of the values alone, in that order.  A row is what the path
                computed by itself, stage by stage: its index and status, the point at
                the endgame boundary, the endpoint in the solver's coordinates, and the
                track to the boundary and the endgame, each field named by its stage
                ("pre_endgame.num_successful_steps", "endgame.cycle_number").  Paths
                append as they complete, so a partially-computed run reads honestly:
                what is here is done.  A path tracked again appends a new row, and the
                last row for an index is the one that counts.
  definitions/  WHAT THINGS ARE: content-addressed inputs, filed as
                    definitions/<kind>/<2 hex>/<kind>[-<role>]-<digest>.<ext>
                e.g.  definitions/systems/03/system-03958a...7f.json
                      definitions/givens/34/given-cli_input-3468cd...9b.txt
                The filename carries the FULL digest (never concatenate) and the kind;
                the two-hex folder exists purely so no directory grows unbounded; the
                extension is honest (.json for JSON, .txt for text).  Kinds:
                  systems/  the exact polynomial systems -- the targets, and the homotopies
                            a caller built and gave a solve (a zero-dimensional solve of a
                            system files its target alone: it builds its homotopy again
                            from the target and the seed) -- as JSON: {"schema", "digest",
                            "system", "encoding"}.  The "system" value has fields for
                            the parts (variable groups, path variable, functions,
                            patches).  The encoding is bertini2's canonical form
                            (b2sysenc; versioned, block structure preserved) and is
                            the digest PREIMAGE: the id equals the system's content
                            digest, and hashing the encoding
                            (`jq -r .encoding <file> | sha256sum`) reproduces it.
                  parameter_homotopies/  a family's parameter homotopy with no
                            values, filed once; each run's file holds its values.
                  configs/  the solver settings that ran, as JSON (digest embedded).
                  start_points/  a run's distinct start points, each once, as JSON:
                            one file holds the whole set, so its name keeps the
                            plural (start_points-<digest>.json); every other
                            kind's file holds one thing and is named in the singular.
                  givens/   externally supplied data: start points (JSON), CLI input
                            files (byte-exact copies of what you supplied --
                            `sha256sum` reproduces their id directly).
  LINES.json    what every kind of line of a run's file and of its paths file holds, and
                what every field of each means, in words: written once, when the
                directory was made.
  INDEX.txt     derived, and written only when asked for (in Python,
                bertini.records.refresh_index()): one line per run -- when, what was
                solved, how many paths done, as of the time on its first line.

RECORD FORMAT (schema b2rec/2) -- every history line is one JSON object:
  kind="run"        a solve: `ask` (what was requested: the systems or the parameter
                    homotopy and its values by digest, the config digest, the seed),
                    `run` (this run's id), `when`, `num_paths`, `run_file` and
                    `paths_file` (where its record is), and `start_system` (the kind of
                    start system a zero-dimensional solve of a system built), or
                    `start_points` (the definition holding the points its paths start
                    from), or `start_points_are_solutions_of` (an earlier run).
                    `target_digest` is the solved system's content digest (for a
                    solve of a parameter homotopy, `family_digest` the family's);
                    the definitions/systems/ file with that id holds the system's
                    parts and its canonical encoding (dereferencing is the reader's job).
  kind="recall"     a re-ask answered from the store: `run`, `when`, `num_recalled`,
                    `num_computed`.  A point is computed exactly once, ever; "recalled"
                    is a property of a session, narrated here -- never marked on points.
  kind="result"     the declared DELIVERABLES: `name`, and `solutions_of_run` (all the
                    solutions a run's answers hold), or `points` [{run, solution}, ...]
                    (solutions by their index in a run's answers) or [{run, index}, ...]
                    (paths), or an inline `value` -- "what were my solutions?".
  kind="annotation" metadata attached to a point: `point` {run, index}, `key`, `value`.
  kind="given"      externally supplied data: `source` (definition id) -- provenance
                    bottoms out honestly at the boundary of what was computed here.
Coordinates are [real, imaginary, digits] with the numbers as decimal strings at full
precision.  A run's file says, before its first path runs, gamma, each distinct set
of parameter values, each homotopy some path has, and its path table, which says each
path's start point, homotopy and random stream key, and where the start points came from
(`start_points_came_from`): a start_system (the point of the same index of the start
system the run's ask builds again from its target and seed), a start_label (the start
system's point of the same index, filed), a given_ref {given} (the points the user
supplied), point_refs {refs}, one {run, index} for each path, into an ancestor run's
endpoints, or solutions_of_a_run {run}, an earlier run's solutions, each path's by its
index in that run's answers.  The distinct start points are filed once under
definitions/start_points/, unless they are the start system's of a start_system or an
earlier run's solutions.  Readers
preserve records of kinds they do not recognize.  Chains of runs are walkable: follow
the start points back until a start_system, a start_label or a given -- that is the
complete provenance of any point recorded here.
)";

    // A records directory of another format says so in its README.txt, near the top; one of
    // b2rec/1 whose README was deleted still has its results/ folder.  Reading a few hundred
    // bytes costs the same however much the directory holds (ADR-0091).
    std::optional<std::string> FormatOfTheDirectory(std::filesystem::path const& root)
    {
        std::ifstream readme(root / "README.txt", std::ios::binary);
        if (readme)
        {
            std::string head(512, '\0');
            readme.read(&head[0], static_cast<std::streamsize>(head.size()));
            head.resize(static_cast<std::size_t>(readme.gcount()));
            auto const at = head.find("record schema b2rec/");
            if (at != std::string::npos)
            {
                auto const begin = at + std::string("record schema ").size();
                auto end = begin + std::string("b2rec/").size();
                while (end < head.size() && head[end] >= '0' && head[end] <= '9')
                    ++end;
                return head.substr(begin, end - begin);
            }
        }
        if (std::filesystem::is_directory(root / "results"))
            return std::string("b2rec/1");
        return std::nullopt;
    }

    void RefuseAnotherFormat(std::filesystem::path const& root)
    {
        auto const format = FormatOfTheDirectory(root);
        if (!format || *format == RecordSchemaVersion)
            return;
        if (*format == "b2rec/1")
            throw InvalidArgument("the records directory " + root.string() + " is in the record format b2rec/1, "
                                  "which bertini2 3.x and 4.x read and this version does not; read it with one of "
                                  "those, or record into another directory");
        throw InvalidArgument("the records directory " + root.string() + " is in the record format " + *format
                              + ", which this version of bertini2 does not read; this version reads "
                              + RecordSchemaVersion);
    }

    std::string TimeStamp(char const* fmt)
    {
        std::time_t now = std::time(nullptr);
        std::tm tm_buf{};
#ifdef _WIN32
        localtime_s(&tm_buf, &now);
#else
        localtime_r(&now, &tm_buf);
#endif
        char buffer[32];
        std::strftime(buffer, sizeof(buffer), fmt, &tm_buf);
        return buffer;
    }

    // A small pretty-printer (boost::json::serialize is compact-only): 1-space-indented,
    // newline-separated -- results.json is the file a human most interacts with.
    // One textual form for a double EVERYWHERE the records write one: the shortest
    // round-trip decimal (0.5, 1e-05), never Boost.JSON's uppercase-scientific (5E-1).
    // Keeps annotation values, config views, and every other double consistent.
    std::string ReadableDouble(double d)
    {
        if (!std::isfinite(d))
            return json::serialize(json::value(d));   // null, per JSON rules
        char buffer[32];
        auto const res = std::to_chars(buffer, buffer + sizeof(buffer), d);
        return std::string(buffer, res.ptr);
    }

    // json::serialize with ReadableDouble applied to every double leaf (compact form,
    // used for the one-line history records)
    std::string SerializeReadable(json::value const& v)
    {
        switch (v.kind())
        {
            case json::kind::double_:
                return ReadableDouble(v.get_double());
            case json::kind::object:
            {
                std::string out = "{";
                bool first = true;
                for (auto const& kv : v.get_object())
                {
                    if (!first) out += ",";
                    first = false;
                    out += json::serialize(json::value(kv.key())) + ":" + SerializeReadable(kv.value());
                }
                return out + "}";
            }
            case json::kind::array:
            {
                std::string out = "[";
                bool first = true;
                for (auto const& e : v.get_array())
                {
                    if (!first) out += ",";
                    first = false;
                    out += SerializeReadable(e);
                }
                return out + "]";
            }
            default:
                return json::serialize(v);
        }
    }

    void PrettyPrint(std::ostream& out, json::value const& v, int depth)
    {
        std::string const pad(static_cast<std::size_t>(depth) + 1, ' ');
        std::string const pad_close(static_cast<std::size_t>(depth), ' ');
        switch (v.kind())
        {
            case json::kind::double_:
                out << ReadableDouble(v.get_double());
                return;
            case json::kind::object:
            {
                auto const& obj = v.get_object();
                if (obj.empty()) { out << "{}"; return; }
                out << "{\n";
                bool first = true;
                for (auto const& kv : obj)
                {
                    if (!first) out << ",\n";
                    first = false;
                    out << pad << json::serialize(json::value(kv.key())) << ": ";
                    PrettyPrint(out, kv.value(), depth + 1);
                }
                out << "\n" << pad_close << "}";
                return;
            }
            case json::kind::array:
            {
                auto const& arr = v.get_array();
                if (arr.empty()) { out << "[]"; return; }
                // short leaf arrays (coordinate triples etc.) stay on one line
                bool leaf = true;
                for (auto const& e : arr)
                    if (e.is_object() || e.is_array()) { leaf = false; break; }
                if (leaf && arr.size() <= 4) { out << SerializeReadable(v); return; }
                out << "[\n";
                bool first = true;
                for (auto const& e : arr)
                {
                    if (!first) out << ",\n";
                    first = false;
                    out << pad;
                    PrettyPrint(out, e, depth + 1);
                }
                out << "\n" << pad_close << "]";
                return;
            }
            default:
                out << json::serialize(v);
        }
    }

    // Views (results.json, INDEX.txt) are REGENERATED files that concurrent writers may
    // refresh at once (e.g. two MPI ranks recording their own runs): write to a
    // process-unique temp then rename, so a reader never sees a truncated/empty view.
    // (Definitions already write this way; journals are one-writer-per-file.)
    void WriteViewAtomically(std::filesystem::path const& target, std::string const& content)
    {
        auto const tmp = target.parent_path() /
            (target.filename().string() + ".tmp." + std::to_string(
#ifdef _WIN32
                _getpid()
#else
                getpid()
#endif
            ));
        {
            std::ofstream out(tmp, std::ios::binary);
            out.write(content.data(), static_cast<std::streamsize>(content.size()));
        }
        std::error_code ec;
        std::filesystem::rename(tmp, target, ec);   // atomic on POSIX; last writer wins
        if (ec)
            std::filesystem::remove(tmp, ec);
    }

    std::string GetString(json::object const& obj, char const* key, std::string const& fallback = "")
    {
        auto const* v = obj.if_contains(key);
        if (v && v->is_string())
            return std::string(v->get_string());
        return fallback;
    }

    long CurrentPid()
    {
#ifdef _WIN32
        return static_cast<long>(_getpid());
#else
        return static_cast<long>(getpid());
#endif
    }

    // Move a writer's finished temporary to `target`, never replacing a file already there.
    // Returns false when `target` holds a file afterwards that this call did not put there:
    // for a content-addressed definition, the same bytes, stored by another writer.
    bool RenameIntoPlace(std::filesystem::path const& tmp, std::filesystem::path const& target)
    {
        std::error_code ec;
#ifdef _WIN32
        // Never replace a definition that is there: while Windows swaps the file, a reader
        // finds it missing or locked.  _wrename refuses an existing target, where
        // filesystem::rename replaces it.  It reports a refusal and a held file with the same
        // errno, so whether the target exists tells them apart.  A file just closed can be held
        // for a moment by another program, and the rename is retried for that moment.
        auto const deadline = std::chrono::steady_clock::now() + kHeldFileRetryWindow;
        auto pause = std::chrono::milliseconds(1);
        while (::_wrename(tmp.c_str(), target.c_str()) != 0)
        {
            ec = std::error_code(errno, std::generic_category());
            if (std::filesystem::exists(target) || std::chrono::steady_clock::now() >= deadline)
                break;
            std::this_thread::sleep_for(pause);
            pause = std::min(pause * 2, std::chrono::milliseconds(100));
            ec.clear();
        }
#else
        std::filesystem::rename(tmp, target, ec);   // atomic, for a reader of the old file too
#endif
        if (!ec)
            return true;
        std::error_code ignored;
        std::filesystem::remove(tmp, ignored);
        // losing the race to an equal definition is success: the same bytes are in place
        if (std::filesystem::exists(target))
            return false;
        throw std::filesystem::filesystem_error("RecordsDirectory: cannot store a definition",
                                                tmp, target, ec);
    }

} // unnamed namespace


RecordsDirectory::RecordsDirectory(std::filesystem::path root)
    : root_(std::move(root)), pid_(CurrentPid())
{
    RefuseAnotherFormat(root_);
    std::filesystem::create_directories(root_ / "definitions");
    std::filesystem::create_directories(root_ / "history");
    std::filesystem::create_directories(root_ / "runs");
    auto const readme = root_ / "README.txt";
    if (!std::filesystem::exists(readme))
    {
        std::ofstream out(readme);
        out << kReadme;
    }
    // what every line of a run's file says, once for the directory: every run's header names it
    auto const lines_description = root_ / LinesDescriptionFileName;
    if (!std::filesystem::exists(lines_description))
    {
        json::object document{{"schema", RecordSchemaVersion},
                              {"describes", "what every kind of line of a run's file (runs/<2 hex>/<run id>.jsonl) "
                                            "and of its paths file (<run id>.paths.jsonl) holds, and what every "
                                            "field of each means, each kind of line under its name"}};
        for (auto const& kind : WhatEachLineOfARunsFileSays())
            document[kind.key()] = kind.value();
        WriteViewAtomically(lines_description, PrettyPrintedJson(document));
    }
}


std::shared_ptr<RecordsDirectory> RecordsDirectory::Shared(std::filesystem::path const& root)
{
    // The instance is held strongly: a sweep's solvers attach and release one after another,
    // and a weakly held instance died between them, claiming a new session file per solve
    // until the per-second claim namespace ran out.  Callers get a LEASE on it instead: one
    // shared handle for everyone using the directory at once, whose last release closes the
    // instance's files.  Windows cannot delete an open file, so a directory nobody is writing
    // to must hold none -- not only until the next solve attaches.
    struct Entry
    {
        std::shared_ptr<RecordsDirectory> instance;  // lives as long as the process
        std::weak_ptr<RecordsDirectory> lease;       // alive while anyone is using the instance
    };
    static std::mutex table_mutex;
    static std::map<std::filesystem::path, Entry> table;

    // absolute first: weakly_canonical leaves a relative path none of whose parts exist
    // as it is, so the default "bertini_records" keyed one way before its first solve
    // created it and another way after, and the first solve got a session to itself.
    // The instance keeps the absolute path too, so a later chdir cannot move its writes.
    std::error_code ec;
    auto const absolute = std::filesystem::absolute(root, ec);
    auto const where = ec ? root : absolute;
    auto key = std::filesystem::weakly_canonical(where, ec);
    if (ec)
        key = where;

    std::lock_guard<std::mutex> lock(table_mutex);

    // instances nobody is using whose directory is gone: drop them, so a process recording
    // into thousands of short-lived directories does not keep an instance for each
    for (auto it = table.begin(); it != table.end(); )
    {
        if (it->second.lease.expired()
            && !std::filesystem::is_directory(it->second.instance->root_ / "history"))
            it = table.erase(it);
        else
            ++it;
    }

    auto const found = table.find(key);
    bool const reusable = found != table.end() && found->second.instance
                          && found->second.instance->pid_ == CurrentPid()
                          && std::filesystem::is_directory(found->second.instance->root_ / "history");
    if (reusable)
    {
        if (auto live = found->second.lease.lock())
            return live;
    }
    // a directory of another format is refused here, before it has an entry
    auto made = reusable ? found->second.instance : std::make_shared<RecordsDirectory>(where);
    auto& entry = table[key];
    entry.instance = std::move(made);

    // a fresh lease: it keeps the instance alive, and its last release closes the files
    auto instance = entry.instance;
    std::shared_ptr<RecordsDirectory> lease(instance.get(),
        [instance](RecordsDirectory* self) { self->ReleaseFiles(); });
    entry.lease = lease;
    return lease;
}

std::string TimeStampNow()
{
    return TimeStamp("%Y-%m-%d %H:%M");
}

std::optional<std::string> AmbientRecordsPath()
{
    char const* dir = std::getenv("BERTINI_RECORDS_DIR");
    if (dir == nullptr)
        return std::nullopt;                    // recording is opt-in (ADR-0091)
    std::string const value(dir);
    if (value.empty() || value == "none")       // an explicit off
        return std::nullopt;
    return value;
}


// ---- definitions ----

namespace {

    // A definition's filename says what the file holds.  A file of most kinds holds one of the
    // kind, and its name carries the kind in the singular: "systems" -> "system",
    // "parameter_homotopies" -> "parameter_homotopy", "configs" -> "config" (one solve's settings),
    // "givens" -> "given" (one thing given).  A file of start points holds a run's whole set of
    // distinct start points, so its name keeps the plural: this is the one exception.
    std::string KindInAFileName(std::string const& kind)
    {
        if (kind == "start_points")
            return kind;
        if (kind.size() > 3 && kind.compare(kind.size() - 3, 3, "ies") == 0)
            return kind.substr(0, kind.size() - 3) + "y";
        return (!kind.empty() && kind.back() == 's') ? kind.substr(0, kind.size() - 1) : kind;
    }

} // unnamed namespace

std::string SystemEncodingAsJson(std::string const& encoding_text, std::string const& digest_hex,
                                 json::object const& parts)
{
    // the schema token is the encoding's own first word, so the two never drift
    auto const schema_end = encoding_text.find_first_of(" \n");
    std::string const schema = encoding_text.substr(0, schema_end);
    // boost::json does the escaping (encodings may contain any variable name -- emoji
    // included); the parts object is pretty-printed so the file reads well, and the
    // encoding (one long string) goes last
    json::object doc;
    doc["schema"] = schema;
    doc["digest"] = digest_hex;
    doc["system"] = parts;
    doc["encoding"] = encoding_text;
    return PrettyPrintedJson(doc);
}

std::string PrettyPrintedJson(json::object const& document)
{
    std::ostringstream out;
    PrettyPrint(out, document, 0);
    out << "\n";
    return out.str();
}

namespace {

    // ids are 64 lowercase hex; kinds/labels are short lowercase words.  Anything else
    // is refused OUTRIGHT -- these strings become filesystem paths, and a hostile or
    // buggy caller must not be able to write outside definitions/ ("../../evil") or
    // smuggle separators into filenames.
    bool ValidDefinitionId(std::string const& id)
    {
        if (id.size() != 64)
            return false;
        for (char const c : id)
            if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f')))
                return false;
        return true;
    }

    bool ValidPathWord(std::string const& word, bool allow_empty)
    {
        if (word.empty())
            return allow_empty;
        for (char const c : word)
            if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_'))
                return false;
        return true;
    }

} // unnamed namespace

std::filesystem::path RecordsDirectory::DefinitionPath(std::string const& kind,
                                                      std::string const& id,
                                                      std::string const& label) const
{
    // kind folder for the browsing human; two-hex-char shard inside so no single
    // directory grows unbounded (a 100k-target sweep must not melt systems/).  The
    // filename repeats the FULL id -- recovering a definition's digest must never
    // require string concatenation -- plus an optional role label, so a listing says
    // what each file is even after it wanders away from its folder.  The id always
    // sits between the LAST '-' and the extension.
    return root_ / "definitions" / kind / id.substr(0, 2)
           / (KindInAFileName(kind) + (label.empty() ? "" : "-" + label) + "-" + id);
           // extension appended at write time
}

std::optional<std::filesystem::path> RecordsDirectory::FindDefinition(std::string const& id) const
{
    // records carry bare ids; kind and extension are presentation.  Resolution: the
    // unique file under definitions/<kind>/<first 2 hex>/ named <kind>-<id>.<ext>.
    // Non-hex "ids" are refused: a hostile directory's records must not be able to
    // point resolution outside definitions/ (e.g. "../..").
    if (!ValidDefinitionId(id))
        return std::nullopt;
    auto const defs = root_ / "definitions";
    if (!std::filesystem::exists(defs))
        return std::nullopt;
    for (auto const& kind_dir : std::filesystem::directory_iterator(defs))
    {
        if (!kind_dir.is_directory())
            continue;
        auto const shard = kind_dir.path() / id.substr(0, 2);
        if (!std::filesystem::exists(shard))
            continue;
        for (auto const& entry : std::filesystem::directory_iterator(shard))
        {
            // filename shape: <kind>[-<label>]-<id>.<ext> -- the id is always
            // between the LAST '-' and the extension (hex never contains '-')
            auto const name = entry.path().filename().string();
            auto const dot = name.rfind('.');
            if (dot == std::string::npos)
                continue;
            auto const dash = name.rfind('-', dot);
            if (dash != std::string::npos && dot > dash
                && name.compare(dash + 1, dot - dash - 1, id) == 0)
                return entry.path();
        }
    }
    return std::nullopt;
}

std::string RecordsDirectory::PutDefinition(std::string const& content, std::string const& kind,
                                           std::optional<std::string> external_id,
                                           std::string const& label)
{
    if (!ValidPathWord(kind, false))
        throw InvalidArgument("RecordsDirectory: definition kind must be a lowercase "
                                    "word ([a-z0-9_]+), got '" + kind + "'");
    if (!ValidPathWord(label, true))
        throw InvalidArgument("RecordsDirectory: definition label must be a lowercase "
                                    "word ([a-z0-9_]*), got '" + label + "'");
    if (external_id && !ValidDefinitionId(*external_id))
        throw InvalidArgument("RecordsDirectory: external definition id must be 64 "
                                    "lowercase hex characters, got '" + *external_id + "'");
    std::string const id = external_id ? *external_id : detail::Sha256(content).Hex();
    // idempotent: content-addressed writes never conflict.  An unlabelled definition is looked
    // up by its one possible name, so storing it costs the same however many are stored; a
    // labelled one may already be here under another label, which only a listing finds.
    if (label.empty() ? HasDefinition(id, kind) : HasDefinition(id))
        return id;
    char const* const ext = (!content.empty() && content.front() == '{') ? ".json" : ".txt";
    auto path = DefinitionPath(kind, id, label);
    path += ext;
    {
        // writers of definitions in one new shard create it at the same moment: one of them
        // makes it, and for the others it is simply there
        std::error_code ec;
        std::filesystem::create_directories(path.parent_path(), ec);
        if (ec && !std::filesystem::is_directory(path.parent_path()))
            throw std::filesystem::filesystem_error("RecordsDirectory: cannot make a definitions folder",
                                                    path.parent_path(), ec);
    }
    // the temporary's name is this writer's alone: with a shared one, two writers of the same
    // definition wrote into one file, and whichever renamed second found it gone and threw
    static std::atomic<unsigned long> writes{0};
    auto const tmp = path.parent_path() / (path.filename().string() + ".tmp."
        + std::to_string(CurrentPid()) + "." + std::to_string(writes++));
    {
        std::ofstream out(tmp, std::ios::binary);
        out.write(content.data(), static_cast<std::streamsize>(content.size()));
        out.close();
        if (!out)
        {
            std::error_code ignored;
            std::filesystem::remove(tmp, ignored);
            throw Error("RecordsDirectory: cannot write the definition file " + tmp.string());
        }
    }
    RenameIntoPlace(tmp, path);
    return id;
}

std::string RecordsDirectory::GetDefinition(std::string const& id) const
{
    auto const path = FindDefinition(id);
    if (!path)
        throw InvalidArgument("RecordsDirectory: no definition with id " + id);
    // a writer of the same definition may be moving its copy onto this name now (#596)
    try { return ReadStoredFile(*path); }
    catch (std::filesystem::filesystem_error const& e)
    {
        throw Error("RecordsDirectory: cannot read the definition at " + path->string()
                    + ": " + e.code().message());
    }
}

bool RecordsDirectory::HasDefinition(std::string const& id) const
{
    return FindDefinition(id).has_value();
}

bool RecordsDirectory::HasDefinition(std::string const& id, std::string const& kind) const
{
    if (!ValidDefinitionId(id) || !ValidPathWord(kind, false))
        return false;
    for (char const* const ext : {".json", ".txt"})
    {
        auto path = DefinitionPath(kind, id, {});
        path += ext;
        if (std::filesystem::exists(path))
            return true;
    }
    return false;
}


// ---- history ----

void RecordsDirectory::EnsureSessionFile()
{
    if (!session_path_.empty())
    {
        if (std::filesystem::exists(session_path_))
        {
            // still this session's file; reopen it if its handle was released
            if (!session_.is_open())
                session_.open(session_path_, std::ios::app);
            return;
        }
        // the file was deleted under a live instance: writing on would lose every line
        session_.close();
        session_path_.clear();
    }
    auto const stamp = TimeStamp("%Y%m%d_%H%M%S");
    auto const base = root_ / "history";
    std::filesystem::create_directories(base);
    auto const pid = CurrentPid();
    std::string suffix;
    for (char c = 'b'; c <= 'z'; ++c)
    {
        auto path = base / (stamp + "-pid" + std::to_string(pid) + suffix + ".jsonl");
        // claim the name with an exclusive create ("x" mode): one writer per file, ever
        if (std::FILE* claimed = std::fopen(path.string().c_str(), "wx"))
        {
            std::fclose(claimed);
            session_ = std::ofstream(path, std::ios::app);
            session_path_ = path;
            return;
        }
        suffix = std::string(1, c);
    }
    throw Error("RecordsDirectory: could not claim a session history file");
}

void RecordsDirectory::Annotate(std::string const& run_id, std::int64_t index,
                               std::string const& key, boost::json::value const& value)
{
    Append({{"kind", "annotation"},
            {"point", json::object{{"run", run_id}, {"index", index}}},
            {"key", key},
            {"value", value}});
}

void RecordsDirectory::Append(json::object const& record)
{
    std::lock_guard<std::mutex> lock(append_mutex_);
    EnsureSessionFile();
    session_ << SerializeReadable(record) << "\n";
    session_.flush();
    // No view is rebuilt here.  Rebuilding INDEX.txt reads every run in the directory, so
    // doing it per run made each solve slower than the last (ADR-0091).
}

namespace {

    // The one JSONL reader, shared by history files and the files of runs: a torn FINAL line
    // is skipped (the crash-mid-append case), a torn interior line throws (real corruption).
    void ScanJsonlValuesInto(std::filesystem::path const& path, std::vector<json::value>& values)
    {
        std::ifstream in(path);
        std::vector<std::string> lines;
        for (std::string line; std::getline(in, line); )
            lines.push_back(line);
        for (std::size_t ii = 0; ii < lines.size(); ++ii)
        {
            if (lines[ii].find_first_not_of(" \t\r") == std::string::npos)
                continue;
            boost::system::error_code ec;
            auto parsed = json::parse(lines[ii], ec);
            if (ec)
            {
                if (ii + 1 == lines.size())
                    continue;   // torn tail: the write died mid-line; replay ignores it
                throw ParseError("corrupt records file " + path.string()
                    + " at line " + std::to_string(ii + 1));
            }
            values.push_back(std::move(parsed));
        }
    }

    // ... of a file whose every line is an object (a history file, a run's file)
    void ScanJsonlInto(std::filesystem::path const& path, std::vector<json::object>& records)
    {
        std::vector<json::value> values;
        ScanJsonlValuesInto(path, values);
        for (auto& v : values)
        {
            if (!v.is_object())
                throw ParseError("records file " + path.string() + " has a line that is not a JSON object");
            records.push_back(std::move(v.get_object()));
        }
    }

} // unnamed namespace

std::vector<json::object> RecordsDirectory::Scan() const
{
    std::vector<json::object> records;
    std::vector<std::filesystem::path> files;
    for (auto const& entry : std::filesystem::directory_iterator(root_ / "history"))
        if (entry.path().extension() == ".jsonl")
            files.push_back(entry.path());
    std::sort(files.begin(), files.end());

    for (auto const& path : files)
        ScanJsonlInto(path, records);
    return records;
}

bool RecordsDirectory::HasRun(std::string const& run_id)
{
    std::lock_guard<std::mutex> lock(append_mutex_);
    auto const history = root_ / "history";

    // a history file deleted or cut short takes its runs with it: start over
    for (auto const& known : history_read_)
    {
        std::error_code ec;
        auto const size = std::filesystem::file_size(known.first, ec);
        if (ec || size < known.second)
        {
            history_read_.clear();
            runs_seen_.clear();
            break;
        }
    }

    for (auto const& entry : std::filesystem::directory_iterator(history))
    {
        if (entry.path().extension() != ".jsonl")
            continue;
        auto& consumed = history_read_[entry.path()];
        // binary: the offsets are bytes, and a text stream's are not on Windows
        std::ifstream in(entry.path(), std::ios::binary);
        in.seekg(0, std::ios::end);
        auto const size = static_cast<std::uintmax_t>(in.tellg());
        if (!in || size <= consumed)
            continue;
        in.seekg(static_cast<std::streamoff>(consumed));
        for (std::string line; std::getline(in, line); )
        {
            if (in.eof())
                break;   // no newline yet: a torn tail, or a line still being written
            consumed += line.size() + 1;
            if (line.find("\"run\"") == std::string::npos)
                continue;
            boost::system::error_code ec;
            auto const parsed = json::parse(line, ec);
            if (ec || !parsed.is_object())
                throw ParseError("corrupt records file " + entry.path().string()
                    + " just before byte " + std::to_string(consumed));
            if (GetString(parsed.get_object(), "kind") == "run")
                runs_seen_.insert(GetString(parsed.get_object(), "run"));
        }
    }
    return runs_seen_.count(run_id) != 0;
}


// ---- runs (each run's file and paths file) ----

namespace {

    // run ids are hex (a prefix of the ask's SHA-256).  Anything else is refused: the
    // id becomes a filesystem path, and a hostile record must not write outside runs/.
    bool ValidRunId(std::string const& id)
    {
        if (id.size() < 2 || id.size() > 64)
            return false;
        for (char const c : id)
            if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f')))
                return false;
        return true;
    }

    void RequireValidRunId(std::string const& run_id)
    {
        if (!ValidRunId(run_id))
            throw InvalidArgument("RecordsDirectory: invalid run id '" + run_id + "'");
    }

} // unnamed namespace

// sharded like definitions/: two hex chars so no directory grows unbounded
std::string RecordsDirectory::RunFileName(std::string const& run_id)
{
    return "runs/" + run_id.substr(0, 2) + "/" + run_id + ".jsonl";
}

std::string RecordsDirectory::PathsFileName(std::string const& run_id)
{
    return "runs/" + run_id.substr(0, 2) + "/" + run_id + ".paths.jsonl";
}

bool RecordsDirectory::CreateWithFirstLine(std::filesystem::path const& path, std::string const& line)
{
    std::lock_guard<std::mutex> lock(append_mutex_);
    std::filesystem::create_directories(path.parent_path());
    // exclusive create: exactly one writer (across processes) writes the first line
    if (std::FILE* claimed = std::fopen(path.string().c_str(), "wx"))
    {
        std::fclose(claimed);
        std::ofstream out(path, std::ios::app);
        out << line << "\n";
        out.flush();
        return true;
    }
    return false;
}

void RecordsDirectory::AppendLine(std::filesystem::path const& path, std::string const& line)
{
    std::lock_guard<std::mutex> lock(append_mutex_);
    auto open = run_streams_.find(path);
    if (open != run_streams_.end() && !std::filesystem::exists(path))
    {
        // deleted under a live instance: reopen rather than write into the unlinked file
        run_streams_.erase(open);
        open = run_streams_.end();
    }
    if (open == run_streams_.end())
    {
        // this instance lives as long as the process, so it must not hold a handle per
        // run ever written; every stream is append-mode and flushed, so closing them all
        // loses nothing, and each reopens on its next line
        if (run_streams_.size() >= kMaxOpenRunFiles)
            run_streams_.clear();
        std::filesystem::create_directories(path.parent_path());
        open = run_streams_.emplace(path, std::ofstream(path, std::ios::app)).first;
    }
    auto& stream = open->second;
    stream << line << "\n";
    stream.flush();
}

bool RecordsDirectory::EnsureRunFile(std::string const& run_id, json::object const& header,
                                     std::vector<json::object> const& more_of_the_ask)
{
    RequireValidRunId(run_id);
    std::string lines = SerializeReadable(header);
    for (auto const& line : more_of_the_ask)
        lines += '\n' + SerializeReadable(line);
    return CreateWithFirstLine(root_ / RunFileName(run_id), lines);
}

void RecordsDirectory::AppendToRunFile(std::string const& run_id, json::object const& line)
{
    RequireValidRunId(run_id);
    AppendLine(root_ / RunFileName(run_id), SerializeReadable(line));
}

std::vector<json::object> RecordsDirectory::RunFile(std::string const& run_id) const
{
    std::vector<json::object> lines;
    if (!ValidRunId(run_id))
        return lines;
    auto const path = root_ / RunFileName(run_id);
    if (std::filesystem::exists(path))
        ScanJsonlInto(path, lines);
    return lines;
}

void RecordsDirectory::EnsurePathsFile(std::string const& run_id, json::object const& fields_line)
{
    RequireValidRunId(run_id);
    CreateWithFirstLine(root_ / PathsFileName(run_id), SerializeReadable(fields_line));
}

void RecordsDirectory::AppendPathRow(std::string const& run_id, json::array const& row)
{
    RequireValidRunId(run_id);
    AppendLine(root_ / PathsFileName(run_id), SerializeReadable(row));
}

std::vector<json::object> RecordsDirectory::PathRows(std::string const& run_id) const
{
    std::vector<json::object> rows;
    if (!ValidRunId(run_id))
        return rows;
    auto const path = root_ / PathsFileName(run_id);
    if (!std::filesystem::exists(path))
        return rows;

    std::vector<json::value> lines;
    ScanJsonlValuesInto(path, lines);
    if (lines.empty())
        return rows;
    auto const* fields = lines.front().is_object() ? lines.front().get_object().if_contains("fields") : nullptr;
    if (!fields || !fields->is_array())
        throw ParseError("the paths file " + path.string() + " does not begin with the names of its fields");
    auto const& names = fields->get_array();
    for (std::size_t ii = 1; ii < lines.size(); ++ii)
    {
        if (!lines[ii].is_array() || lines[ii].get_array().size() != names.size())
            throw ParseError("the paths file " + path.string() + " has a row at line " + std::to_string(ii + 1)
                             + " that does not hold one value for each of its fields");
        auto const& values = lines[ii].get_array();
        json::object row;
        for (std::size_t jj = 0; jj < names.size(); ++jj)
            row[names[jj].as_string()] = values[jj];
        rows.push_back(std::move(row));
    }
    return rows;
}

void RecordsDirectory::ReleaseFiles()
{
    std::lock_guard<std::mutex> lock(append_mutex_);
    session_.close();              // session_path_ is kept: the claim survives the handle
    run_streams_.clear();
}


// ---- derived views ----

void RecordsDirectory::RefreshIndex() const
{
    auto const records = Scan();

    std::ostringstream out;
    out << "what has been solved here as of " << TimeStampNow()
        << " (newest last; paths in runs/, details in history/):\n\n";
    for (auto const& r : records)
    {
        if (GetString(r, "kind") != "run")
            continue;
        auto const run_id = GetString(r, "run", "?");
        // paths done / failed, from the run's paths file.  Counted RAW -- lines and a
        // byte pattern, never a JSON parse: a 300-million-path run must not be re-parsed
        // to render one INDEX line.  Every line after the first is a row, whose first value
        // is the path's index and whose second is its status.  A torn tail undercounts by at
        // most one (a view may).
        auto counts = std::make_pair(0L, 0L);
        if (ValidRunId(run_id))
            if (std::ifstream in(root_ / PathsFileName(run_id)); in)
            {
                bool is_first_line = true;
                for (std::string line; std::getline(in, line); )
                {
                    if (is_first_line || line.empty())
                    {
                        is_first_line = false;
                        continue;
                    }
                    ++counts.first;
                    auto const second_value = line.find(',');
                    if (second_value != std::string::npos && line.compare(second_value + 1, 8, "\"failed\"") == 0)
                        ++counts.second;
                }
            }
        std::string num_paths = "?";
        if (auto const* np = r.if_contains("num_paths"); np && np->is_int64())
            num_paths = std::to_string(np->get_int64());

        std::string description = "(unknown target)";
        // the system definition's structured parts carry the functions; transitional
        // directories put a classic rendering in the header, and older ones stored the
        // rendering AS the definition -- read whichever this directory has
        std::string rendering = GetString(r, "target_rendering");
        auto target_object = GetString(r, "target_digest");
        if (target_object.empty())
            target_object = GetString(r, "target_object");   // older directories
        if (!target_object.empty() && HasDefinition(target_object))
        {
            auto const stored = GetDefinition(target_object);
            if (!stored.empty() && stored.front() == '{')
            {
                std::error_code parse_error;
                auto const doc = json::parse(stored, parse_error);
                if (!parse_error && doc.is_object())
                    if (auto const* sys = doc.get_object().if_contains("system");
                        sys && sys->is_object())
                        if (auto const* fns = sys->get_object().if_contains("functions");
                            fns && fns->is_array())
                        {
                            std::string joined;
                            for (auto const& f : fns->get_array())
                                if (f.is_string())
                                    joined += (joined.empty() ? "" : ";  ")
                                              + std::string(f.get_string());
                            if (!joined.empty())
                                description = joined.size() > 60
                                              ? joined.substr(0, 57) + "..." : joined;
                        }
            }
            else if (rendering.empty())
                rendering = stored;   // oldest directories: the definition IS classic text
        }
        if (description == "(unknown target)" && !rendering.empty())
        {
            std::istringstream text(rendering);
            std::string functions;
            for (std::string line; std::getline(text, line); )
            {
                auto const eq = line.find('=');
                if (eq == std::string::npos)
                    continue;
                auto trimmed = line.substr(line.find_first_not_of(" \t"));
                while (!trimmed.empty() && (trimmed.back() == ';' || trimmed.back() == '\r' || trimmed.back() == ' '))
                    trimmed.pop_back();
                if (!functions.empty())
                    functions += "; ";
                functions += trimmed;
            }
            if (!functions.empty())
                description = functions.size() > 60 ? functions.substr(0, 57) + "..." : functions;
        }

        // what the run's last answers say, read from their header line alone: the run's file is
        // scanned for it without parsing the other lines
        std::string answered = ", not finished";
        if (ValidRunId(run_id))
            if (std::ifstream in(root_ / RunFileName(run_id)); in)
                for (std::string line; std::getline(in, line); )
                    if (line.rfind(R"({"kind":"answers")", 0) == 0)
                    {
                        std::error_code parse_error;
                        auto const answers = json::parse(line, parse_error);
                        if (parse_error || !answers.is_object())
                            continue;
                        auto const* num_solutions = answers.get_object().if_contains("num_solutions");
                        auto const* is_complete = answers.get_object().if_contains("is_complete");
                        answered = ", " + (num_solutions && num_solutions->is_number()
                                               ? std::to_string(json::value_to<std::int64_t>(*num_solutions)) : std::string("?"))
                                   + " solutions" + (is_complete && is_complete->is_bool() && is_complete->get_bool() ? "" : ", not complete");
                    }

        out << GetString(r, "when", "????-??-?? ??:??") << "  "
            << counts.first << "/" << num_paths << " paths done";
        if (counts.second > 0)
            out << " (" << counts.second << " failed)";
        out << answered;
        out << "  " << GetString(r, "op", "solve")
            << "  " << description
            << "   [run " << run_id << "]\n";
    }
    WriteViewAtomically(root_ / "INDEX.txt", out.str());
}


std::string RecordsDirectory::Describe() const
{
    long history_files = 0;
    for (auto const& entry : std::filesystem::directory_iterator(root_ / "history"))
        if (entry.path().extension() == ".jsonl")
            ++history_files;
    long definitions = 0;
    for (auto const& entry : std::filesystem::recursive_directory_iterator(root_ / "definitions"))
        if (entry.is_regular_file())
            ++definitions;
    long run_files = 0;
    if (std::filesystem::exists(root_ / "runs"))
        for (auto const& entry : std::filesystem::recursive_directory_iterator(root_ / "runs"))
            if (entry.is_regular_file() && entry.path().extension() == ".jsonl"
                && entry.path().stem().extension() != ".paths")
                ++run_files;
    std::ostringstream out;
    out << Scan().size() << " records in " << history_files << " history file(s), "
        << run_files << " run(s), "
        << definitions << " definition(s), at " << std::filesystem::absolute(root_).string();
    return out.str();
}

} // namespace records
} // namespace bertini
