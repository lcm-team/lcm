if(NOT DEFINED TEST_EXECUTABLE OR NOT DEFINED MODE OR NOT DEFINED EXPECTED_ERROR)
  message(FATAL_ERROR "TEST_EXECUTABLE, MODE and EXPECTED_ERROR are required")
endif()

execute_process(
  COMMAND "${TEST_EXECUTABLE}" "${MODE}"
  RESULT_VARIABLE exit_status
  OUTPUT_VARIABLE stdout
  ERROR_VARIABLE stderr
  TIMEOUT 10
)

if("${exit_status}" STREQUAL "0")
  message(FATAL_ERROR "${MODE} unexpectedly succeeded")
endif()

string(FIND "${stdout}${stderr}" "${EXPECTED_ERROR}" error_position)
if(error_position EQUAL -1)
  message(FATAL_ERROR "${MODE} did not report the expected field error:\n${stdout}${stderr}")
endif()
