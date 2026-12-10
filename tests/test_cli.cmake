file(MAKE_DIRECTORY "${TEST_DIR}")
set(config [=[
{
  "spinsys": {
    "euler": {"alpha":0, "beta":0, "gamma":0},
    "spins": {
      "1": {"type":"e", "x":0, "y":0, "z":0, "t1":0.001, "t2":0.000001},
      "2": {"type":"H", "x":3, "y":3, "z":5, "t1":1, "t2":0.001}
    },
    "interactions": [
      {"name":"shielding", "entries":{"id":1, "x":2.00252, "y":2.00252, "z":2.00252,
        "euler":{"alpha":0, "beta":0, "gamma":0}}},
      {"name":"hyperfine", "entries":{"id1":1, "id2":2}}
    ],
    "irradiation":["e"]
  },
  "pulseseq": {
    "increment":1e-9,
    "components":{"mw":{"e":{"frequency":1e6, "phase":0, "offset":null}}},
    "sections":{"drive":{"type":"Pulse", "size":8, "names":["mw"]}},
    "sequence":["drive"]
  },
  "settings": {
    "task":"Intensity",
    "acq":"H",
    "Magnet":{"b0":9.34},
    "Gyrotron":{"em_frequency":263e9},
    "Probe":{"mas_frequency":0, "temperature":100}
  }
}
]=])
set(valid_input "${TEST_DIR}/valid.json")
set(invalid_input "${TEST_DIR}/invalid.json")
set(result_file "${TEST_DIR}/nested results/intensity.result")
set(failed_result_file "${TEST_DIR}/failed.result")
file(WRITE "${valid_input}" "${config}")
string(REPLACE [=["sequence":["drive"]]=] [=["sequence":["missing"]]=] invalid_config "${config}")
file(WRITE "${invalid_input}" "${invalid_config}")
file(REMOVE "${failed_result_file}")

execute_process(
  COMMAND "${DNPSOUP_EXEC}" "${valid_input}" "${result_file}"
  WORKING_DIRECTORY "${TEST_DIR}"
  RESULT_VARIABLE status
  OUTPUT_VARIABLE output
  ERROR_VARIABLE errors
)
if(NOT "${status}" STREQUAL "0")
  message(FATAL_ERROR "Valid simulation failed (${status})\n${output}\n${errors}")
endif()
file(READ "${result_file}" result_before)
if(NOT result_before MATCHES "^# Intensity:[\r\n]+[-+]?[0-9]+(\\.[0-9]+)?([eE][-+]?[0-9]+)?[\r\n]*$")
  message(FATAL_ERROR "Expected a finite intensity, got [${result_before}]")
endif()

foreach(output_file IN ITEMS "${failed_result_file}" "${result_file}")
  execute_process(
    COMMAND "${DNPSOUP_EXEC}" "${invalid_input}" "${output_file}"
    WORKING_DIRECTORY "${TEST_DIR}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE errors
  )
  if(NOT "${status}" STREQUAL "1" OR NOT output MATCHES "unknown section \\[missing\\]")
    message(FATAL_ERROR "Expected an unknown section failure (${status})\n${output}\n${errors}")
  endif()
endforeach()

if(EXISTS "${failed_result_file}")
  message(FATAL_ERROR "Invalid input created a result file")
endif()
file(READ "${result_file}" result_after)
if(NOT "${result_after}" STREQUAL "${result_before}")
  message(FATAL_ERROR "Invalid input changed the previous result")
endif()

# FieldProfile: the sweep may be in "task details" (schema v2) or at the top level (v1).
set(intensity_settings [=["task":"Intensity",]=])
string(REPLACE "${intensity_settings}"
  [=["task":"FieldProfile", "eulers":[{"alpha":0, "beta":0, "gamma":0}], "task details":{"fields":[9.33, 9.34]},]=]
  fp_nested_config "${config}")
string(REPLACE "${intensity_settings}"
  [=["task":"FieldProfile", "eulers":[{"alpha":0, "beta":0, "gamma":0}], "fields":[9.33, 9.34],]=]
  fp_flat_config "${config}")
foreach(form IN ITEMS nested flat)
  file(WRITE "${TEST_DIR}/fp_${form}.json" "${fp_${form}_config}")
  execute_process(
    COMMAND "${DNPSOUP_EXEC}" "${TEST_DIR}/fp_${form}.json" "${TEST_DIR}/fp_${form}.result"
    WORKING_DIRECTORY "${TEST_DIR}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE errors
  )
  if(NOT "${status}" STREQUAL "0")
    message(FATAL_ERROR "FieldProfile (${form} sweep) failed (${status})\n${output}\n${errors}")
  endif()
  file(READ "${TEST_DIR}/fp_${form}.result" fp_${form}_result)
endforeach()
if(NOT fp_nested_result MATCHES "^# Field Profile:\n9\\.3[0-9]*,[^\n]+\n9\\.3[0-9]*,[^\n]+\n$")
  message(FATAL_ERROR "Expected two field points, got [${fp_nested_result}]")
endif()
if(NOT "${fp_nested_result}" STREQUAL "${fp_flat_result}")
  message(FATAL_ERROR "Nested and flat FieldProfile sweeps differ")
endif()

function(run_case name input expected_status)
  set(case_input "${TEST_DIR}/${name}.json")
  set(case_result "${TEST_DIR}/${name}.result")
  file(WRITE "${case_input}" "${input}")
  file(REMOVE "${case_result}")
  execute_process(
    COMMAND "${DNPSOUP_EXEC}" "${case_input}" "${case_result}"
    WORKING_DIRECTORY "${TEST_DIR}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE errors
    TIMEOUT 5
  )
  if(NOT "${status}" STREQUAL "${expected_status}")
    message(FATAL_ERROR "${name} exited with ${status}, expected ${expected_status}\n${output}\n${errors}")
  endif()
  if("${expected_status}" STREQUAL "0")
    file(STRINGS "${case_result}" rows REGEX "^[^#]")
    list(LENGTH rows row_count)
    set("${name}_rows" "${row_count}" PARENT_SCOPE)
  else()
    set("${name}_log" "${output}\n${errors}" PARENT_SCOPE)
  endif()
endfunction()

# Static BuildUp chooses a pulse-sized step when the probe increment is omitted.
string(REPLACE "${intensity_settings}"
  [=["task":"BuildUp", "task details":{"sampling_step_size":1},]=]
  buildup "${config}")
run_case(buildup "${buildup}" 0)
string(REPLACE [=["sampling_step_size":1]=] [=["sampling_step_size":4]=] buildup_sampled "${buildup}")
run_case(buildup_sampled "${buildup_sampled}" 0)
if(NOT buildup_rows EQUAL 9 OR NOT buildup_sampled_rows LESS buildup_rows)
  message(FATAL_ERROR "Expected 9 BuildUp rows and fewer after sampling every fourth point")
endif()

string(REPLACE [=["fields":[9.33, 9.34]]=]
  [=["emr range":{"begin":263e9,"end":263e9,"step":0}]=] fp_single "${fp_nested_config}")
run_case(fp_single "${fp_single}" 0)
if(NOT fp_single_rows EQUAL 1)
  message(FATAL_ERROR "A field profile with equal bounds must emit a single point")
endif()

string(REPLACE [=["end":263e9,"step":0]=]
  [=["end":263000000001,"step":1e-6]=] fp_stalled "${fp_single}")
run_case(fp_stalled "${fp_stalled}" 1)
if(NOT fp_stalled_log MATCHES "FieldProfile range step is too small to advance")
  message(FATAL_ERROR "Expected a diagnostic for a field profile that cannot advance")
endif()

string(REPLACE "${intensity_settings}"
  [=["task":"scan1d", "eulers":[{}], "task details":{"type":"GammaB1","spin":"e","name":"mw","range":{"begin":263e9,"end":263000000001,"step":1e-6}},]=]
  scan_stalled "${config}")
run_case(scan_stalled "${scan_stalled}" 1)
if(NOT scan_stalled_log MATCHES "Scan range step is too small to advance")
  message(FATAL_ERROR "Expected a diagnostic for a scan that cannot advance")
endif()

# BuildUp may leave out "task details"; the sampling step then defaults to 1.
string(REPLACE "${intensity_settings}" [=["task":"BuildUp",]=] buildup_no_details "${config}")
run_case(buildup_no_details "${buildup_no_details}" 0)
if(NOT buildup_no_details_rows EQUAL buildup_rows)
  message(FATAL_ERROR "BuildUp without task details should match a sampling step of 1")
endif()

# Input the shared schema rejects never reaches the simulation.
string(REPLACE [=["temperature":100]=] [=["temperature":100, "temperatur":100]=]
  schema_error "${config}")
run_case(schema_error "${schema_error}" 1)
if(NOT schema_error_log MATCHES "does not match the DNPSOUP input schema"
   OR NOT schema_error_log MATCHES "settings/Probe")
  message(FATAL_ERROR "Expected a schema error naming settings/Probe")
endif()

string(REPLACE [=["settings": {]=] [=["setings": {}, "settings": {]=] extra_root "${config}")
run_case(extra_root "${extra_root}" 1)
if(NOT extra_root_log MATCHES "input/setings:.*not allowed")
  message(FATAL_ERROR "Expected the combined schema to identify the extra top-level key")
endif()

string(REPLACE [=["acq":"H"]=] [=["acq":"C13"]=] missing_acq "${config}")
run_case(missing_acq "${missing_acq}" 1)
if(NOT missing_acq_log MATCHES "settings/acq: 'C13' is not a spin type in spinsys")
  message(FATAL_ERROR "Expected a diagnostic for an acquisition spin absent from the spin system")
endif()

string(REPLACE [=["euler": {"alpha":0, "beta":0, "gamma":0},]=] "" default_euler "${config}")
string(REPLACE [=[,
        "euler":{"alpha":0,"beta":0,"gamma":0}]=] "" default_euler "${default_euler}")
run_case(default_euler "${default_euler}" 0)
string(REPLACE [=["spinsys": {]=] [=["spinsys": {"euler": {"beta":0},]=]
  partial_euler "${default_euler}")
run_case(partial_euler "${partial_euler}" 0)
foreach(case IN ITEMS default_euler partial_euler)
  file(READ "${TEST_DIR}/${case}.result" euler_result)
  if(NOT euler_result STREQUAL result_before)
    message(FATAL_ERROR "Expected zero defaults for the missing Euler angles in ${case}")
  endif()
endforeach()

string(REPLACE [=["frequency":1e6, ]=] "" missing_frequency "${config}")
run_case(missing_frequency "${missing_frequency}" 1)
if(NOT missing_frequency_log MATCHES "pulseseq/components/mw/e:.*frequency")
  message(FATAL_ERROR "Expected the report to identify the missing frequency in channel mw/e")
endif()

foreach(alias IN ITEMS ChirpPulse chirp-pulse)
  string(REPLACE [=["type":"Pulse"]=]
    "\"type\":\"${alias}\", \"span\":1e6, \"spin type\":\"e\"" chirp "${config}")
  run_case("chirp_${alias}" "${chirp}" 0)
endforeach()

# The powder and scan tasks: each must run and write one row per point.
set(two_eulers [=["eulers":[{"alpha":0, "beta":0, "gamma":0}, {"alpha":0.5, "beta":1.2, "gamma":0}], "ncores":2,]=])
foreach(task IN ITEMS PowderBuildUp PowderBuildUpEnhancement)
  string(REPLACE "${intensity_settings}"
    "\"task\":\"${task}\", ${two_eulers} \"task details\":{\"sampling_step_size\":1},"
    "${task}_input" "${config}")
  run_case("${task}" "${${task}_input}" 0)
  if(NOT ${task}_rows EQUAL buildup_rows)
    message(FATAL_ERROR "Expected ${task} to sample like BuildUp (${buildup_rows} rows), got ${${task}_rows}")
  endif()
endforeach()
file(STRINGS "${TEST_DIR}/PowderBuildUpEnhancement.result" enhancement_rows REGEX "^[^#]")
list(GET enhancement_rows 0 first_enhancement)
if(NOT first_enhancement MATCHES "^0,(1|0\\.99999999[0-9]*|1\\.00000000[0-9]*)$")
  message(FATAL_ERROR "A build-up enhancement starts at 1, got [${first_enhancement}]")
endif()

# Field-profile ranges include an end that lies on the step grid, however
# the steps round, and stop before one that does not.
foreach(case IN ITEMS
    "field_on_grid|\"field range\":{\"begin\":9.33,\"end\":9.34,\"step\":0.005}|3"
    "field_off_grid|\"field range\":{\"begin\":9.33,\"end\":9.342,\"step\":0.005}|3"
    "emr_on_grid|\"emr range\":{\"begin\":262.94e9,\"end\":263e9,\"step\":5e6}|13")
  string(REPLACE "|" ";" parts "${case}")
  list(GET parts 0 name)
  list(GET parts 1 sweep)
  list(GET parts 2 expected)
  string(REPLACE [=["fields":[9.33, 9.34]]=] "${sweep}" fp_range "${fp_nested_config}")
  run_case("fp_${name}" "${fp_range}" 0)
  if(NOT fp_${name}_rows EQUAL expected)
    message(FATAL_ERROR "Expected ${expected} points for ${sweep}, got ${fp_${name}_rows}")
  endif()
endforeach()
file(STRINGS "${TEST_DIR}/fp_emr_on_grid.result" emr_rows REGEX "^[^#]")
list(GET emr_rows -1 emr_last)
if(NOT emr_last MATCHES "^263000000000,")
  message(FATAL_ERROR "Expected the emr range to end exactly at 263 GHz, got [${emr_last}]")
endif()

foreach(scan IN ITEMS phase length)
  if(scan STREQUAL "phase")
    set(details [=["type":"EmrPhase", "spin":"e", "name":"mw", "range":{"begin":0, "end":3, "step":1}]=])
  else()
    set(details [=["type":"EmrLength", "name":"drive", "range":{"begin":2, "end":8, "step":3}]=])
  endif()
  string(REPLACE "${intensity_settings}"
    "\"task\":\"scan1d\", ${two_eulers} \"task details\":{${details}},"
    "scan_${scan}" "${config}")
  run_case("scan_${scan}" "${scan_${scan}}" 0)
endforeach()
if(NOT scan_phase_rows EQUAL 3 OR NOT scan_length_rows EQUAL 2)
  message(FATAL_ERROR "Expected 3 phase and 2 length scan points, got ${scan_phase_rows} and ${scan_length_rows}")
endif()

string(REPLACE "${intensity_settings}"
  "\"task\":\"scan2d\", ${two_eulers} \"task details\":{\"type1\":\"EmrPhase\", \"spin1\":\"e\", \"name1\":\"mw\", \"range1\":{\"begin\":0, \"end\":2, \"step\":1}, \"type2\":\"GammaB1\", \"spin2\":\"e\", \"name2\":\"mw\", \"range2\":{\"begin\":1e6, \"end\":4e6, \"step\":1e6}},"
  scan_2d "${config}")
run_case(scan_2d "${scan_2d}" 0)
if(NOT scan_2d_rows EQUAL 6)
  message(FATAL_ERROR "Expected a 2 x 3 scan2d grid, got ${scan_2d_rows} rows")
endif()

string(REPLACE [=["type":"EmrPhase"]=] [=["type":"Field"]=] scan_unknown "${scan_phase}")
run_case(scan_unknown "${scan_unknown}" 1)
if(NOT scan_unknown_log MATCHES "task details/type: 'Field' is not a valid enum value")
  message(FATAL_ERROR "Expected the schema to reject an unknown scan type")
endif()
