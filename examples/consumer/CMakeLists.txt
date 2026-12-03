# A program of your own that uses the installed engine:
#   cmake -S examples/consumer -B build/consumer -DCMAKE_PREFIX_PATH=<prefix>
#   cmake --build build/consumer && build/consumer/jpsi
cmake_minimum_required(VERSION 3.20)
project(jpsi LANGUAGES C)
find_package(QuarkoniumSystem 2 REQUIRED)
add_executable(jpsi jpsi.c)
target_link_libraries(jpsi PRIVATE QuarkoniumSystem::qs)
