# Some inherited physics routines use a bare STOP (exit status zero).
# Require both a successful process and the final completion message.
execute_process(COMMAND "${EXE}"
  RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
message("${output}${errors}")
if(NOT "${status}" STREQUAL "0" OR
   NOT output MATCHES "PASS: WB3b[.]2a boundary characterization")
  message(FATAL_ERROR "Constitutive boundary characterization did not complete")
endif()
