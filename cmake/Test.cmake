# The regression scripts require a fresh output directory on each invocation.
string(RANDOM LENGTH 12 id)
set(out "${CMAKE_CURRENT_BINARY_DIR}/Testing/${NAME}-${id}")
message(STATUS "Results in ${out}")
execute_process(COMMAND "${RSCRIPT}" "${SCRIPT}" "${out}" --exe "${EXE}" ${ARG}
  COMMAND_ERROR_IS_FATAL ANY)
