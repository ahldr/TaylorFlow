export CTEST_NO_TESTS_ACTION := "error"

sanitizer_flags := "-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"

default:
    @just --list

configure:
    cmake -S . -B build -DCMAKE_EXPORT_COMPILE_COMMANDS=ON

build: configure
    cmake --build build --parallel

# run all tests
test: build
    ctest --test-dir build --output-on-failure

# run tests by name or tag, e.g. just only "[interval]"
only filter: build
    ./build/tests {{ quote(filter) }}

# run all tests with ASan and UBSan
sanitize:
    cmake -S . -B build/sanitize -DCMAKE_BUILD_TYPE=Debug \
        -DCMAKE_C_FLAGS="{{ sanitizer_flags }}" \
        -DCMAKE_CXX_FLAGS="{{ sanitizer_flags }}" \
        -DCMAKE_EXE_LINKER_FLAGS="{{ sanitizer_flags }}"
    cmake --build build/sanitize --parallel
    UBSAN_OPTIONS=print_stacktrace=1 ctest --test-dir build/sanitize --output-on-failure

clean:
    rm -rf build

# check formatting with clang-format
lint:
    git ls-files '*.c' '*.cpp' '*.h' '*.hpp' | xargs clang-format --dry-run --Werror

# apply clang-format in place
format:
    git ls-files '*.c' '*.cpp' '*.h' '*.hpp' | xargs clang-format -i

# apply clang-tidy suggestions in place
fix: configure
    find src tests -name '*.cpp' -print0 | xargs -0 clang-tidy-unwrapped -p build --fix --fix-errors --quiet --extra-arg-before=-resource-dir=$(/usr/bin/clang -print-resource-dir) --extra-arg-before=-isysroot$(xcrun --show-sdk-path)

# list open issues, e.g. just issues -l stage:1
issues *args:
    git bug bug -s open {{ args }}
