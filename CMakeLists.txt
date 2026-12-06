cmake_minimum_required(VERSION 3.20)
project(OtimizacaoAletas LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Avisos tratados como erro (papel de "lint" do compilador).
add_compile_options(-Wall -Wextra -Wpedantic -Werror)

find_package(Threads REQUIRED)

file(GLOB ALETAS_SRC CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.cpp)
add_library(aletas STATIC ${ALETAS_SRC})
target_include_directories(aletas PUBLIC ${CMAKE_SOURCE_DIR}/include)
target_include_directories(aletas SYSTEM PUBLIC ${CMAKE_SOURCE_DIR}/third_party)
target_link_libraries(aletas PUBLIC Threads::Threads)
target_compile_definitions(aletas PUBLIC ALETAS_RAIZ="${CMAKE_SOURCE_DIR}")

add_executable(aletas_cli app/main.cpp)
set_target_properties(aletas_cli PROPERTIES OUTPUT_NAME aletas)
target_link_libraries(aletas_cli PRIVATE aletas)

enable_testing()
file(GLOB ALETAS_TESTES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/tests/test_*.cpp)
foreach(arq ${ALETAS_TESTES})
  get_filename_component(nome ${arq} NAME_WE)
  add_executable(${nome} ${arq})
  target_link_libraries(${nome} PRIVATE aletas)
  target_include_directories(${nome} PRIVATE ${CMAKE_SOURCE_DIR}/tests)
  add_test(NAME ${nome} COMMAND ${nome} WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endforeach()
