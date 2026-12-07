# Command-line contract of pancake.exe (LGE acceptance check, December 2026):
# - a case in a folder with Korean characters checks and runs (absolute path);
# - --version, --help, a missing case file, a misspelled option value and a
#   missing fluid table give the documented exit codes and name the cause.
# Run with -DSOLVER=<pancake> -DSOURCE_DIR=<repo> -DTEST_DIR=<scratch>.

function(run_solver expected_result)
    execute_process(COMMAND "${SOLVER}" ${ARGN}
        WORKING_DIRECTORY "${run_dir}"
        RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE errors TIMEOUT 120)
    if(NOT result EQUAL expected_result)
        message(FATAL_ERROR "pancake ${ARGN}: expected exit ${expected_result}, got ${result}\n${output}\n${errors}")
    endif()
    set(output "${output}${errors}" PARENT_SCOPE)
endfunction()

file(REMOVE_RECURSE "${TEST_DIR}")
# "해석 폴더" (analysis folder) and a space: the path LGE engineers use.
set(case_root "${TEST_DIR}/해석 폴더")
file(MAKE_DIRECTORY "${case_root}/examples")
file(COPY "${SOURCE_DIR}/fluids/example_vg68_rx" DESTINATION "${case_root}/fluids")
file(READ "${SOURCE_DIR}/examples/example_steady.txt" text)
# A small grid keeps the run to a few seconds.
string(REGEX REPLACE "\nn_theta_global = [0-9]+" "\nn_theta_global = 72" text "${text}")
string(REGEX REPLACE "\nn_z_global = [0-9]+" "\nn_z_global = 24" text "${text}")
set(case "${case_root}/examples/케이스.txt")
file(WRITE "${case}" "${text}")
set(run_dir "${case_root}")

run_solver(0 --version)
if(NOT output MATCHES "^pancake [0-9]+\\.[0-9]+\\.[0-9]+ \\(source [0-9a-f]+")
    message(FATAL_ERROR "--version must print 'pancake <version> (source <id>, built <date>)': ${output}")
endif()
run_solver(0 --help)
if(NOT output MATCHES "Usage:" OR NOT output MATCHES "Exit codes")
    message(FATAL_ERROR "--help must print the usage and the exit codes: ${output}")
endif()

run_solver(0 --check -c "${case}")
if(NOT output STREQUAL "")
    message(FATAL_ERROR "--check of a valid case in a Korean folder must print nothing: ${output}")
endif()
run_solver(0 --print-config -c "${case}")
if(NOT output MATCHES "n_theta_global = 72")
    message(FATAL_ERROR "--print-config must read the case in the Korean folder: ${output}")
endif()

run_solver(1 -c "${case_root}/examples/없는 파일.txt")
if(NOT output MATCHES "cannot open case file")
    message(FATAL_ERROR "A missing case file must be named: ${output}")
endif()

string(REPLACE "motion_model = STEADY_EQUILIBRIUM" "motion_model = STEADY_EQUILIBRUM" typo "${text}")
file(WRITE "${case_root}/examples/typo.txt" "${typo}")
run_solver(1 --check -c "${case_root}/examples/typo.txt")
if(NOT output MATCHES "motion_model: unknown value 'STEADY_EQUILIBRUM'")
    message(FATAL_ERROR "A misspelled option value must be an error naming the key: ${output}")
endif()
run_solver(1 -c "${case_root}/examples/typo.txt")

string(REPLACE "../fluids/example_vg68_rx/solution.csv" "../no_fluids/solution.csv" missing "${text}")
file(WRITE "${case_root}/examples/missing_table.txt" "${missing}")
run_solver(1 --check -c "${case_root}/examples/missing_table.txt")
if(NOT output MATCHES "solution_table_file: .*solution.csv.*cannot open")
    message(FATAL_ERROR "A missing fluid table must be named: ${output}")
endif()
run_solver(1 -c "${case_root}/examples/missing_table.txt")

# A full run of the case in the Korean folder, absolute path, results in the cwd.
run_solver(0 -c "${case}")
if(NOT output MATCHES "Simulation finished successfully" OR NOT output MATCHES "pancake [0-9]")
    message(FATAL_ERROR "The run in the Korean folder must finish and log the version: ${output}")
endif()
if(NOT EXISTS "${case_root}/example_steady_results/flat/results.pvd")
    message(FATAL_ERROR "The run must write its results under the start folder")
endif()
