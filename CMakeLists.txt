cmake_minimum_required(VERSION 3.24)

project(Triangle)

# triangle 1.6 was the last "official" version; i.e. 1.7 should be good to go:
set(Triangle_VERSION_MAJOR 1)
set(Triangle_VERSION_MINOR 7)
set(Triangle_VERSION_PATCH 0)
set(Triangle_VERSION 1.7.0)

option(TRIANGLE_ENABLE_ACUTE "Enable the aCute extension." ON)
option(TRIANGLE_RENAME_PREDICATES "Rename predicates in case of name conflicts with other libraries (requires git)." OFF)
option(BUILD_SHARED_LIBS "Build libraries as shared libraries." ON)
option(BUILD_TESTING "Enable unit tests." ON)

if(TRIANGLE_RENAME_PREDICATES)
   find_package(Git)
   if(Git_FOUND)
     execute_process(
       COMMAND ${GIT_EXECUTABLE} am --quiet "patches/0001-predicates-naming-conflicts.patch"
       WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
       RESULT_VARIABLE result
       ERROR_QUIET
       OUTPUT_STRIP_TRAILING_WHITESPACE
     )
     if(result EQUAL 0)
       message(STATUS "Applying patch 0001: SUCCESS")
     else()
       message(SEND_ERROR "Applying patch 0001: FAILED")
     endif()
   endif()
endif()

if(BUILD_TESTING)
   enable_testing()
endif()

option(BUILD_EXAMPLES "Enable examples." ON)
if(BUILD_EXAMPLES)
   add_subdirectory(src/examples)
endif()

add_subdirectory(src/Triangle)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
   "${CMAKE_CURRENT_BINARY_DIR}/Triangle/TriangleConfigVersion.cmake"
   VERSION ${Triangle_VERSION}
   COMPATIBILITY AnyNewerVersion
   )

configure_file(src/cmake/TriangleConfig.cmake
   "${CMAKE_CURRENT_BINARY_DIR}/Triangle/TriangleConfig.cmake"
   COPYONLY
   )
install(EXPORT TriangleTargets
   FILE TriangleTargets.cmake
   NAMESPACE Triangle::
   DESTINATION lib/cmake/Triangle
   )
install(
   FILES
   src/cmake/TriangleConfig.cmake
   "${CMAKE_CURRENT_BINARY_DIR}/Triangle/TriangleConfigVersion.cmake"
   DESTINATION lib/cmake/Triangle
   COMPONENT Devel
   )

# uninstall target
if(NOT TARGET uninstall)
	configure_file(
		"${CMAKE_CURRENT_SOURCE_DIR}/src/cmake/cmake_uninstall.cmake.in"
		"${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
		IMMEDIATE @ONLY
		)
	add_custom_target(uninstall
		COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake
		)
endif()
