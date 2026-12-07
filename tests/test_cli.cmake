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
