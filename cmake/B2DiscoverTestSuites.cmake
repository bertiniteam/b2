# Registers each top-level Boost.Test suite of a test executable as its own ctest test (#635).
#
# ctest runs this script when it starts (the executable's ctest include file calls it, and only
# when the executable is newer than the list it wrote last), so discovery runs the executables
# in the environment the tests run in.  It reads the executable's test tree
# (`--list_content=DOT`: every unit with its labels, and the edges from the master suite to the
# top-level ones) and writes, to SUITES_FILE, one add_test per enabled top-level suite, named
# <TARGET>/<suite> and run as `<executable> --run_test=<suite>`.  A top-level test case outside
# any suite runs with the suites' complement; an executable with no suite is one test, <TARGET>.
#
# Labels on each test: the executable's name, and those of the suite's Boost.Test labels named in
# KNOWN_LABELS (a suite carries one when its source says
# `BOOST_AUTO_TEST_SUITE(name, * boost::unit_test::label("..."))`):
#   ambient_threads  -- a solve in the suite takes its thread count from BERTINI_NUM_THREADS,
#                       so the suite runs differently in CI's serial and threaded legs.
#   slow             -- seconds rather than milliseconds; ctest starts these first.
#
# Inputs (-D): TEST_EXECUTABLE, TARGET, SUITES_FILE, KNOWN_LABELS (a ;-list).

execute_process(COMMAND "${TEST_EXECUTABLE}" --list_content=DOT
                OUTPUT_VARIABLE out ERROR_VARIABLE err RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "${TEST_EXECUTABLE} --list_content=DOT failed (${rc}):\n${out}${err}")
endif()

# one unit per line: tuN[...,color=<enabled: green>,label="<name>|<file>(<line>)[|labels: @a @b]"];
# and one edge per line: tu1 -> tuN;  (tu1 is the master suite).  A ';' would split a CMake list
# and a '[' or ']' would join its elements, so the statements lose their ';' and the brackets
# become '<' and '>' before the output becomes a list of lines.
set(dot "${out}${err}")
string(REPLACE ";" "" dot "${dot}")
string(REPLACE "[" "<" dot "${dot}")
string(REPLACE "]" ">" dot "${dot}")
string(REPLACE "\n" ";" lines "${dot}")
set(top_level "")
foreach(line IN LISTS lines)
    if(line MATCHES "^(tu[0-9]+)<.*color=([a-z]+),label=\"([^\"]*)\">$")
        set(id "${CMAKE_MATCH_1}")
        set(color_${id} "${CMAKE_MATCH_2}")
        string(REPLACE "|" ";" fields "${CMAKE_MATCH_3}")
        list(GET fields 0 name_${id})
        set(labels_${id} "")
        foreach(field IN LISTS fields)
            if(field MATCHES "^labels: (.*)$")
                string(REPLACE "@" "" field_labels "${CMAKE_MATCH_1}")
                separate_arguments(labels_${id} UNIX_COMMAND "${field_labels}")
            endif()
        endforeach()
        # a test case has a file and line but is not a suite: tell them apart by the edges below
    elseif(line MATCHES "^tu1 -> (tu[0-9]+)$")
        list(APPEND top_level "${CMAKE_MATCH_1}")
    elseif(line MATCHES "^(tu[0-9]+) -> tu[0-9]+$")
        set(has_children_${CMAKE_MATCH_1} TRUE)
    endif()
endforeach()

set(content "# Written by B2DiscoverTestSuites.cmake from `${TARGET} --list_content=DOT`.  Do not edit.\n")
set(suites "")
set(loose_cases "")
foreach(id IN LISTS top_level)
    if(NOT color_${id} STREQUAL "green")
        continue()   # disabled, or a suite with no test cases
    endif()
    if(has_children_${id})
        list(APPEND suites "${id}")
    else()
        list(APPEND loose_cases "${name_${id}}")
    endif()
endforeach()

function(b2_suite_test test_name filter id)
    set(labels "${TARGET}")
    set(cost 1)
    foreach(label IN LISTS KNOWN_LABELS)
        if(id AND label IN_LIST labels_${id})
            list(APPEND labels "${label}")
        endif()
    endforeach()
    if("slow" IN_LIST labels)
        set(cost 100)
    endif()
    set(run "")
    set(environment "")
    if(filter)
        set(run " [=[--run_test=${filter}]=]")
        # the shared test main names its log for the suite, so sibling processes never share one
        string(REPLACE ":" "." log_suffix "${filter}")
        set(environment " ENVIRONMENT [=[BERTINI_TEST_LOG_SUFFIX=_${log_suffix}]=]")
    endif()
    string(APPEND content
        "add_test([=[${test_name}]=] [=[${TEST_EXECUTABLE}]=]${run})\n"
        "set_tests_properties([=[${test_name}]=] PROPERTIES LABELS [=[${labels}]=] COST ${cost}${environment})\n")
    set(content "${content}" PARENT_SCOPE)
endfunction()

if(NOT suites)
    b2_suite_test("${TARGET}" "" "")
else()
    foreach(id IN LISTS suites)
        b2_suite_test("${TARGET}/${name_${id}}" "${name_${id}}" "${id}")
    endforeach()
    if(loose_cases)
        # test cases at the top level, outside any suite: one more test runs them together
        list(JOIN loose_cases ":" joined)
        b2_suite_test("${TARGET}/top_level_cases" "${joined}" "")
    endif()
endif()

file(WRITE "${SUITES_FILE}" "${content}")
