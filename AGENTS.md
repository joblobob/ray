# Repository Guidelines

## Project Structure & Module Organization
Source lives at the repo root and in luid/. Core app files: main.cpp, ayview.cpp/.h, luid.cpp/.h. Fluid simulation uses C++20 modules: FlipFluid.ixx, mdspan.ixx, and luid/*.ixx. Utility header luid/ParallelForEach.h provides luidParallelForEachIndex for QtConcurrent parallel loops. UI forms: *.ui. Build artifacts go to out/build/ and out/benchmark/. No dedicated tests folder; benchmarks under FluidBenchmark.cpp.

## Build, Test, and Development Commands
Build with CMake + Ninja:
- cmake -S . -B out/build/x64-release -G Ninja -DCMAKE_BUILD_TYPE=Release
- cmake --build out/build/x64-release
Run the app: out/build/x64-release/ray1.exe
Benchmarks: out/benchmark/ray1.exe is a pre-built benchmark build. CMake detects Qt via CMAKE_PREFIX_PATH defaulting to C:/Qt/6.12.0/msvc2022_64.

## Coding Style & Naming Conventions
C++23 with Qt6. Format with .clang-format: indent width 1 using tabs, column limit 150, braces on new lines. Use tabs for indentation. Modules use .ixx and are listed in CMakeLists.txt under FILE_SET cxx_modules. Headers are .h, implementations .cpp. Qt naming for UI classes. Parallel helpers keep thresholds at 512 items.

## Testing Guidelines
No unit test framework configured. Validation is via benchmarks and manual runs. Benchmark outputs are CSVs in out/benchmark/. Name changes should keep module dependency order consistent.

## Commit & Pull Request Guidelines
Git history uses concise conventional prefixes: eature:, ix:, efactor:, 	est:, maintenance:. Messages can be English or French. Pull requests should include a short description, linked issues if any, and screenshots for UI changes. Keep module changes isolated and update CMakeLists.txt when adding sources.
