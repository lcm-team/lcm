execute_process(
  COMMAND "${PROGRAM}" "${CASE}"
  RESULT_VARIABLE status
  OUTPUT_VARIABLE output
  ERROR_VARIABLE error
)
if(status EQUAL 0)
  message(FATAL_ERROR "Expected microphysics failure did not occur")
endif()
string(FIND "${output}${error}" "${EXPECTED}" found)
if(found EQUAL -1)
  message(FATAL_ERROR "Unexpected failure: ${output}${error}")
endif()
