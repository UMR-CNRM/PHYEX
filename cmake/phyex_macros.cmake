macro(fortran_modules_install)
  # Retrieval of arguments as a list (simple, not named here)
  set(options)
  set(one_value_args TARGET MODULE_DIR INSTALL_DIR)
  set(multi_value_args)
  cmake_parse_arguments(FMI "${options}" "${one_value_args}" "${multi_value_args}" ${ARGN})

  # Checking mandatory arguments
  foreach(arg TARGET MODULE_DIR)
    if(NOT FMI_${arg})
      message(FATAL_ERROR "Missing required argument: ${arg}")
    endif()
  endforeach()

  # Fortran module configuration
  set_target_properties(${FMI_TARGET} PROPERTIES Fortran_MODULE_DIRECTORY ${FMI_MODULE_DIR})
  target_include_directories(${FMI_TARGET} PUBLIC
    $<BUILD_INTERFACE:${FMI_MODULE_DIR}>
  )

  # Optional installation. It can be turned off with the ecbuild option
  # ECBUILD_INSTALL_FORTRAN_MODULES (modules are installed when the option
  # is not defined); the module directory itself is always set up, as it is
  # needed to build
  if(FMI_INSTALL_DIR AND (NOT DEFINED ECBUILD_INSTALL_FORTRAN_MODULES OR ECBUILD_INSTALL_FORTRAN_MODULES))
    target_include_directories(${FMI_TARGET} PUBLIC
      $<INSTALL_INTERFACE:${FMI_INSTALL_DIR}>
    )
    install(DIRECTORY ${FMI_MODULE_DIR}/
      DESTINATION ${FMI_INSTALL_DIR}
      COMPONENT modules
    )
  endif()
endmacro()
