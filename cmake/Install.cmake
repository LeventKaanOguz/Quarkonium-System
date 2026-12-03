# cmake --install: the command line, libqs with its C header, a CMake package
# and a pkg-config file for it, the language bindings and the state files.
include(CMakePackageConfigHelpers)

set(QS_SHARE ${CMAKE_INSTALL_DATADIR}/quarkonium-system)
set(QS_CMAKEDIR ${CMAKE_INSTALL_LIBDIR}/cmake/QuarkoniumSystem)

target_include_directories(qs INTERFACE
  $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/src/capi>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
set_target_properties(qs PROPERTIES PUBLIC_HEADER src/capi/qs.h)

install(TARGETS qs EXPORT QuarkoniumSystemTargets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(TARGETS qs_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

install(EXPORT QuarkoniumSystemTargets NAMESPACE QuarkoniumSystem::
  DESTINATION ${QS_CMAKEDIR})
file(WRITE ${CMAKE_BINARY_DIR}/QuarkoniumSystemConfig.cmake
  "include(\"\${CMAKE_CURRENT_LIST_DIR}/QuarkoniumSystemTargets.cmake\")\n")
write_basic_package_version_file(
  ${CMAKE_BINARY_DIR}/QuarkoniumSystemConfigVersion.cmake
  COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_BINARY_DIR}/QuarkoniumSystemConfig.cmake
  ${CMAKE_BINARY_DIR}/QuarkoniumSystemConfigVersion.cmake
  DESTINATION ${QS_CMAKEDIR})

configure_file(cmake/qs.pc.in ${CMAKE_BINARY_DIR}/qs.pc @ONLY)
install(FILES ${CMAKE_BINARY_DIR}/qs.pc
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)

install(FILES bindings/python/qs.py DESTINATION ${QS_SHARE}/python)
install(FILES bindings/julia/QuarkStructures.jl DESTINATION ${QS_SHARE}/julia)
install(FILES bindings/wolfram/QuarkStructures.wl DESTINATION ${QS_SHARE}/wolfram)
install(DIRECTORY config DESTINATION ${QS_SHARE})
# the rows of the PDG database that the fitted states need (PDG, CC BY 4.0)
install(FILES tests/data/pdg-subset.sqlite DESTINATION ${QS_SHARE}/data)
install(FILES LICENSE README.md CHANGELOG.md CITATION.cff
  DESTINATION ${CMAKE_INSTALL_DATADIR}/doc/quarkonium-system)

# cpack: a binary archive of the install tree, and a source archive
set(CPACK_PACKAGE_NAME quarkonium-system)
set(CPACK_PACKAGE_VERSION ${PROJECT_VERSION})
set(CPACK_GENERATOR TGZ)
set(CPACK_PACKAGE_FILE_NAME
  quarkonium-system-${PROJECT_VERSION}-linux-${CMAKE_SYSTEM_PROCESSOR})
set(CPACK_SOURCE_GENERATOR TGZ)
set(CPACK_SOURCE_PACKAGE_FILE_NAME quarkonium-system-${PROJECT_VERSION}-source)
# data/ holds the full PDG database, which is not redistributed
set(CPACK_SOURCE_IGNORE_FILES
  "/\\\\.git/" "/\\\\.qs-runner/" "/__pycache__/" "/scripts/env\\\\.sh$"
  "^${CMAKE_SOURCE_DIR}/(build|data|results|logs|site)/")
include(CPack)
