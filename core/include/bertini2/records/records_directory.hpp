//This file is part of Bertini 2.
//
//records_directory.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//records_directory.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with records_directory.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// Copyright(C) Bertini2 Development Team
//
// See <http://www.gnu.org/licenses/> for a copy of the license,
// as well as COPYING.  Bertini2 is provided with permitted
// additional terms in the b2/licenses/ directory.

/**
\file records_directory.hpp

\brief The structured records directory: durable, self-documenting records of
computations (`b2rec/2`; ADR-0045; the arc's rung 3).

Plain files are the source of truth, interactable without special software.  The three
truth stores separate concerns: `definitions/` holds the INPUTS by content address
(atomic + idempotent writes; no locks exist or are needed); `runs/` holds each run's
record in two append-only JSONL files, the run's file (its header, then the outcome of its
checks) and its paths file (the names of the fields of a row, then one row per completed
path), everything recall needs; `history/` is the narrative of WHAT
WAS ASKED, WHEN -- run headers, result declarations, annotations -- every line small,
referring into the other two stores by id (one date-named file per writing session,
one writer per file, torn-final-line tolerant).  README / INDEX are derived,
rebuildable text views (INDEX is written only on request).  The format contract lives in docs/records/b2rec-2.md and
travels inside every directory as its README.txt.  A directory written in another record
format is refused when it is opened.
*/

#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include <boost/json.hpp>

#include "bertini2/detail/sha256.hpp"

namespace bertini {
namespace records {

/// \brief The record-format version tag written on run headers; see
/// docs/records/b2rec-2.md.  Bump on any change to record shapes or conventions.  It is the
/// format this build writes and reads: a directory written in another is refused when it is opened.
constexpr char RecordSchemaVersion[] = "b2rec/2";

/// \brief The name of the file at the top of a records directory that says, in words, what every kind
/// of line of a run's file and every field of each means (WhatEachLineOfARunsFileSays).  It is written
/// when the directory is made, and the header of every run's file names it in `lines_described_in`.
constexpr char LinesDescriptionFileName[] = "LINES.json";

/**
\brief One structured records directory: definitions/ + history/ + runs/ + derived views.

Construction ensures the directory skeleton, its self-documenting README.txt and the description of
the lines of a run's file (LinesDescriptionFileName) exist.
One RecordsDirectory instance = one writing session = one history file at a time (claimed
exclusively on first append, and claimed afresh if that file is deleted while the
instance lives).  Through Shared(), one session spans the whole process.
*/
class RecordsDirectory
{
public:
    /**
    \brief Open (creating if needed) the records directory at `root`, writing the
    self-documenting README.txt and the description of the lines of a run's file
    (LinesDescriptionFileName) on first creation.

    \param root The directory root (need not exist yet).
    \throws InvalidArgument when the directory was written in another record format: its
    README.txt names another, or it has the `results/` folder of `b2rec/1`.  A directory that
    holds nothing saying its format is new.  Telling costs the same however much the directory
    holds (ADR-0091).
    */
    explicit RecordsDirectory(std::filesystem::path root);

    /**
    \brief The process-shared RecordsDirectory at `root`: one instance -- hence one
    session history file -- per directory per process, however many solvers attach.

    Each instance claims its own session history file on first append, so anything
    constructing many writers in a loop (a parameter sweep attaching the ambient
    records to every solver, say) must share one instance: the per-second claim
    namespace is finite, and the history should not be shredded across a file per
    solve.  Keyed by the weakly-canonical path.

    The instance is held for the life of the process, not only while someone holds
    it: a sweep's solvers attach and release one after another, and a new instance
    per solve is a new session file per solve.  A fresh instance replaces the held
    one when the directory has been deleted since, or when the caller is a different
    process (a forked child must not write into its parent's session file).

    What callers receive is a lease on that instance, shared by everyone using the
    directory at the same time.  When the last holder lets go, the instance closes its
    files at once, keeping its session (it reopens the same session file on its next
    record).  So a directory nobody is writing to holds no open files: a process that
    records into thousands of directories does not run out of file handles, and on
    Windows, which cannot delete an open file, a finished solve's directory can be
    deleted while the process lives.  Instances whose directory is gone and that nobody
    is using are dropped.

    \param root The directory root (need not exist yet).
    \return A lease on the shared instance for this path in this process.
    */
    static std::shared_ptr<RecordsDirectory> Shared(std::filesystem::path const& root);

    /// \brief The directory's root path.
    std::filesystem::path const& Root() const { return root_; }

    // ---- definitions (content-addressed, grouped by kind) ----

    /**
    \brief Store a definition content-addressed; returns its id.

    \param content The definition's bytes (usually human-readable text).
    \param kind The human-navigable subfolder the definition lives in: "systems",
           "configs", or "givens" (an open vocabulary -- any lowercase name works;
           these three are the ones bertini writes).  Inside each kind, files shard
           by the id's first two hex characters so no directory grows unbounded.
    \param external_id If given, store under that id; otherwise the id is the SHA-256
           of the bytes (self-verifying: `sha256sum` of the file reproduces its name).
    \param label Optional role label woven into the filename (e.g. "cli_input" gives
           `given-cli_input-<digest>.txt`), so a listing says what each file IS
           without opening it.  Presentation only, never identity.
    \return The definition id (64 lowercase hex characters).

    Atomic (write-temp + rename) and idempotent: equal content lands at an equal path,
    so concurrent writers race benignly.  Ids are resolved WITHOUT the kind (records
    reference bare ids); the kind is presentation, not identity.
    */
    std::string PutDefinition(std::string const& content, std::string const& kind,
                              std::optional<std::string> external_id = std::nullopt,
                              std::string const& label = {});

    /// \brief Read a definition's bytes by id (searched across all kinds).  Throws if absent.
    std::string GetDefinition(std::string const& id) const;

    /// \brief Whether a definition with this id is present (searched across all kinds).
    bool HasDefinition(std::string const& id) const;

    /**
    \brief Whether an UNLABELLED definition of this kind is present.

    Looks for the one file it could be, so the cost does not grow with the directory; the
    search across kinds lists a shard of every kind.

    \param id The definition's id.
    \param kind The kind folder to look in, e.g. "systems".
    \return True when the definition is stored there.
    */
    bool HasDefinition(std::string const& id, std::string const& kind) const;

    // ---- history (append-only JSONL) ----

    /**
    \brief Append one record to this session's history file.

    The file is claimed on first append with an exclusive-create, date-named
    `YYYYMMDD_HHMMSS-pid<pid>[suffix].jsonl` (one writer per file, ever); each record is
    one compact JSON line, flushed per append so a kill loses at most the line being
    written (which Scan tolerates).  Appending rebuilds no view: see RefreshIndex.
    */
    void Append(boost::json::object const& record);

    /**
    \brief Whether a run header for this run is in the history.

    Reads only what the history gained since the last call on this instance, so asking once
    per solve costs one reading of the history over a whole session, not one per solve.

    \param run_id The run to look for.
    \return True when some session recorded a run header with this id.
    */
    bool HasRun(std::string const& run_id);

    /**
    \brief Attach metadata to a recorded point: appends an annotation record
    `{"kind":"annotation", "point":{"run","index"}, "key", "value"}`.

    Annotations are the audit trail's margin notes -- projection values, "this is the
    one I meant", classification flags.  Readers (e.g. `bertini.load`) merge them
    beside the point they describe.  Newest wins per (point, key).

    \param run_id The run the point belongs to.
    \param index The point's path index within that run.
    \param key The annotation's name.
    \param value Any JSON value.
    */
    void Annotate(std::string const& run_id, std::int64_t index,
                  std::string const& key, boost::json::value const& value);

    /**
    \brief Every record from every history file, in filename-then-line order.

    A torn FINAL line of a file is skipped (the crash-mid-append case); a torn interior
    line throws (real corruption).  Records with unrecognized kinds are preserved.
    */
    std::vector<boost::json::object> Scan() const;

    // ---- runs (each run's two append-only JSONL files; truth) ----

    /**
    \brief Where a run's file is, relative to the directory's root: `runs/<2 hex>/<run id>.jsonl`.

    The one place the name is made; the history's `run` line names it.

    \param run_id The run id.
    \return The relative path, with forward slashes.
    */
    static std::string RunFileName(std::string const& run_id);

    /**
    \brief Where a run's paths file is, relative to the directory's root:
    `runs/<2 hex>/<run id>.paths.jsonl`.

    The one place the name is made; the history's `run` line names it.

    \param run_id The run id.
    \return The relative path, with forward slashes.
    */
    static std::string PathsFileName(std::string const& run_id);

    /**
    \brief Ensure the run's file exists, beginning with the lines of its ask: its header as line 1,
    then what each path runs with (what_each_path_runs_with.hpp).

    Creation is exclusive-create, so concurrent writers race benignly: exactly one
    writes the lines, all in one write.  Idempotent -- an existing file (a resumed run) is
    untouched.  Written BEFORE the history run header that refers to it, so a reference never
    dangles.

    \param run_id The run id (lowercase hex; anything else is refused -- it becomes a path).
    \param header The header, written as line 1.
    \param more_of_the_ask The other lines of the ask, in order, written after it.
    \return True when this call created the file: nobody has asked this before.
    */
    bool EnsureRunFile(std::string const& run_id, boost::json::object const& header,
                       std::vector<boost::json::object> const& more_of_the_ask = {});

    /**
    \brief Append one line to the run's file (flushed per line, so a kill loses at most the
    line in flight).

    The kinds of line are an open vocabulary: a zero-dimensional solve appends its `midpath`
    line after the header.

    \param run_id The run whose file receives the line.
    \param line The line.
    */
    void AppendToRunFile(std::string const& run_id, boost::json::object const& line);

    /**
    \brief Every line of the run's file, header included, in order.

    Same tolerance rules as Scan: a torn final line is skipped, a torn interior line
    throws.  An absent file (nothing recorded for this run) is an empty vector.

    \param run_id The run to read.
    \return The lines, oldest first; entry 0 is the header.
    */
    std::vector<boost::json::object> RunFile(std::string const& run_id) const;

    /**
    \brief Ensure the run's paths file exists, with the line that names the fields of its
    rows as line 1.

    Exclusive-create, as EnsureRunFile; an existing file is untouched.

    \param run_id The run id.
    \param fields_line Line 1: an object whose `fields` member lists the names of the fields
    of a row, in order.
    */
    void EnsurePathsFile(std::string const& run_id, boost::json::object const& fields_line);

    /**
    \brief Append one row to the run's paths file: the values of the fields its first line
    names, in that order (flushed per row).

    \param run_id The run whose paths file receives the row.
    \param row The row.
    */
    void AppendPathRow(std::string const& run_id, boost::json::array const& row);

    /**
    \brief Every row of the run's paths file, in order, each as an object whose keys are the
    names the file's first line gives its fields.

    A torn final line is skipped and a torn interior line throws, as in Scan.  An absent file
    is an empty vector.  Several rows may have one path's index: the last one counts.

    \param run_id The run to read.
    \return The rows, oldest first.
    \throws ParseError when the first line names no fields, or a row has another number of
    values than there are fields.
    */
    std::vector<boost::json::object> PathRows(std::string const& run_id) const;

    // ---- derived views (rebuildable at will) ----

    /// \brief (Re)write INDEX.txt: one line per run — when, paths done, op, target
    /// description, run id.  Derived from the records, and defensive against malformed ones.
    /// Reads the whole directory, so it runs only when somebody asks: calling it from a solve
    /// makes every solve slower than the one before (ADR-0091).
    void RefreshIndex() const;

    /// \brief One human line: how much is here (record/file/definition counts + path).
    std::string Describe() const;

private:
    std::filesystem::path DefinitionPath(std::string const& kind, std::string const& id,
                                         std::string const& label) const;
    std::optional<std::filesystem::path> FindDefinition(std::string const& id) const;
    void EnsureSessionFile();
    bool CreateWithFirstLine(std::filesystem::path const& path, std::string const& line);
    void AppendLine(std::filesystem::path const& path, std::string const& line);

    /// \brief Close every open file (the session file and the files of runs) while keeping
    /// the session's claim: the next record reopens the same session file.  Called when
    /// the last holder of a lease handed out by Shared() lets go.
    void ReleaseFiles();

    std::filesystem::path root_;        ///< The directory root.
    long pid_;                          ///< The process that created this instance; Shared() never hands it to another.
    std::ofstream session_;             ///< This session's history file (open after first append).
    std::filesystem::path session_path_; ///< Path of the session history file (empty until claimed).
    std::mutex append_mutex_;           ///< Serializes appends: a Shared() instance may be written from several threads.
    std::map<std::filesystem::path, std::uintmax_t> history_read_;  ///< How many bytes of each history file HasRun() has read.
    std::set<std::string> runs_seen_;   ///< The run headers HasRun() found in those bytes.
    std::map<std::filesystem::path, std::ofstream> run_streams_;  ///< Open files of runs (run files and paths files), keyed by path; at most kMaxOpenRunFiles, reopened on demand.

    /// \brief How many files of runs an instance keeps open at once.  A Shared()
    /// instance lives as long as the process, so a sweep of thousands of runs must not
    /// hold a file handle for each.
    static constexpr std::size_t kMaxOpenRunFiles = 16;
};

/**
\brief The archived form of a system definition: a machine-parseable JSON document
`{"schema", "digest", "system", "encoding"}` -- one `json.load` away, like the
config definitions.

The `system` value is the structured parts view (variable groups, path variable,
functions, patches -- see `io::SystemPartsJson`); the `encoding` value is the EXACT
canonical encoding text (`b2sysenc/<n>`, the digest preimage, block structure
preserved).  Classic (Bertini 1) syntax appears nowhere: it is an input/compatibility
format, not an output format.  Verification of a wandering file: extract the encoding
and hash it, e.g. `jq -r .encoding <file> | sha256sum` reproduces `digest`.

\param encoding_text The system's canonical encoding (`System::CanonicalEncodingText()`).
\param digest_hex The system's content digest (64 lowercase hex characters).
\param parts The structured parts view of the same system (presentation only).
\return The pretty-printed JSON document.
*/
std::string SystemEncodingAsJson(std::string const& encoding_text,
                                 std::string const& digest_hex,
                                 boost::json::object const& parts);

/**
\brief A JSON document as the definitions are written: one member or element to a line, indented,
with short arrays of numbers on one line, and a newline at the end.

\param document The document.
\return The text.
*/
std::string PrettyPrintedJson(boost::json::object const& document);

/// \brief The record timestamp, now: `YYYY-MM-DD HH:MM` local time -- the one clock
/// format every record kind uses (run headers, declarations, recall events).
std::string TimeStampNow();

/**
\brief Resolve the ambient records directory from the environment -- the ONE place the
`BERTINI_RECORDS_DIR` semantics live (the CLI and every solver's ambient attach use it).

Recording is OPT-IN for every face of bertini2 (ADR-0091): a non-empty value names the
directory to record into, and turns recording on.  Unset, empty, or `none` means no records.

\return The directory to record to, or nullopt when nobody asked for records.
*/
std::optional<std::string> AmbientRecordsPath();

} // namespace records
} // namespace bertini
