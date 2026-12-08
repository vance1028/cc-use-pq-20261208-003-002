# End-to-end seam feature checks on fixtures/seams.plan:
#  * uninterrupted run vs stop-after-warm + resume produce byte-identical
#    bundles including seams.csv and the checkpoint with seam vouchers;
#  * seams.csv carries one signed voucher per phase and seam, with the long
#    reverse phase flipping the declared cell->case sign;
#  * overlapping and unresolvable seam declarations are rejected with the
#    specific validation diagnostic and leave no bundle behind.
cmake_minimum_required(VERSION 3.16)
if(NOT DEFINED PROGRAM OR NOT DEFINED CASE OR NOT DEFINED ROOT OR NOT DEFINED FIXTURE_DIR)
    message(FATAL_ERROR "PROGRAM, CASE, ROOT and FIXTURE_DIR are required")
endif()
file(REMOVE_RECURSE "${ROOT}")
file(MAKE_DIRECTORY "${ROOT}")

function(replay_seam)
    execute_process(COMMAND "${PROGRAM}" ${ARGN}
        RESULT_VARIABLE code OUTPUT_VARIABLE result ERROR_VARIABLE failure
        TIMEOUT 120)
    if(NOT code EQUAL 0)
        message(FATAL_ERROR "Seam replay failed (${code}): ${failure}\n${result}")
    endif()
    set(result "${result}" PARENT_SCOPE)
endfunction()

replay_seam("${CASE}" --output "${ROOT}/direct")
if(NOT result MATCHES "completed_phases=3 time_ms=1560000 cells=384")
    message(FATAL_ERROR "Unexpected full seam run boundary: ${result}")
endif()

replay_seam("${CASE}" --output "${ROOT}/partial" --stop-after warm)
if(NOT result MATCHES "completed_phases=1 time_ms=60000")
    message(FATAL_ERROR "Unexpected warm stop boundary: ${result}")
endif()

replay_seam("${CASE}" --output "${ROOT}/resumed" --resume "${ROOT}/partial/checkpoint.txt")
if(NOT result MATCHES "completed_phases=3 time_ms=1560000")
    message(FATAL_ERROR "Unexpected resumed seam boundary: ${result}")
endif()

foreach(member summary.csv patches.csv seams.csv field.csv checkpoint.txt)
    file(SHA256 "${ROOT}/direct/${member}" expected)
    file(SHA256 "${ROOT}/resumed/${member}" actual)
    if(NOT expected STREQUAL actual)
        message(FATAL_ERROR "${member} differs after seam resume")
    endif()
endforeach()

file(READ "${ROOT}/direct/seams.csv" seams)
foreach(pattern
    "warm,seam_fit,x,18,0,8,cell,case,cell->case,[0-9.e+]+,[0-9]"
    "warm,seam_gasket,x,18,8,16,cell,case,cell->case,[0-9.e+]+,[0-9]"
    "reverse,seam_fit,x,18,0,8,cell,case,cell->case,[0-9.e+]+,-[0-9]"
    "reverse,seam_gasket,x,18,8,16,cell,case,cell->case,[0-9.e+]+,-[0-9]"
    "cool,seam_fit,x,18,0,8,cell,case,cell->case,[0-9.e+]+,"
    "cool,seam_gasket,x,18,8,16,cell,case,cell->case,[0-9.e+]+,")
    string(REGEX MATCH "${pattern}" matched "${seams}")
    if(NOT matched)
        message(FATAL_ERROR "seams.csv missing expected row pattern: ${pattern}\n${seams}")
    endif()
endforeach()
if(NOT seams MATCHES "into_material_a_J,into_material_b_J")
    message(FATAL_ERROR "seams.csv must expose the two-sided voucher columns")
endif()

execute_process(COMMAND "${PROGRAM}" "${FIXTURE_DIR}/seam-overlap.plan"
    --output "${ROOT}/bad-overlap"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 1 OR NOT failure MATCHES "overlapping seam declaration")
    message(FATAL_ERROR "Overlapping seams were not rejected: code=${code} ${failure}")
endif()
if(EXISTS "${ROOT}/bad-overlap")
    message(FATAL_ERROR "Rejected overlap run published an output directory")
endif()

execute_process(COMMAND "${PROGRAM}" "${FIXTURE_DIR}/seam-badface.plan"
    --output "${ROOT}/bad-face"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 1 OR NOT failure MATCHES "internal x grid line")
    message(FATAL_ERROR "Unresolvable seam was not rejected: code=${code} ${failure}")
endif()
if(EXISTS "${ROOT}/bad-face")
    message(FATAL_ERROR "Rejected bad-face run published an output directory")
endif()

message(STATUS "seam CLI contract and resume replay verified")
