#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build

CXX_BIN=${CXX:-clang++-14}
SRC="src/main.cpp src/model.cpp src/scenario.cpp src/settling.cpp src/numeric.cpp"

build_column() {
    "$CXX_BIN" -std=c++17 -O2 -Wall -Wextra -pthread -o build/column $SRC
}

case "${1:-}" in
    reference)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra -o build/reference fixture/calibration.cpp
        build/reference "samples/reference-$mode.csv"
        ;;
    inputs)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra -o build/case-input fixture/case_input.cpp
        build/case-input samples/scenarios.csv "$mode"
        ;;
    asan)
        # AddressSanitizer over both the analytic fixture and the full column
        # program (self-test + one scenario case).
        "${CXX:-clang++-14}" -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie -o build/reference-asan fixture/calibration.cpp
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan samples/reference-normal.csv
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan samples/reference-boundary.csv
        "$CXX_BIN" -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie -pthread -o build/column-asan $SRC
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/column-asan selftest
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/column-asan solve samples/scenarios.csv boundary >/dev/null
        ;;
    solve)
        build_column
        build/column solve samples/scenarios.csv "${2:-}"
        ;;
    verify)
        build_column
        build/column verify samples/reference-normal.csv
        build/column verify samples/reference-boundary.csv
        ;;
    selftest)
        build_column
        build/column selftest
        ;;
    unit)
        "$CXX_BIN" -std=c++17 -O2 -Wall -Wextra -pthread -o build/unit tools/unit.cpp src/settling.cpp src/numeric.cpp
        build/unit
        ;;
    all)
        build_column
        build/column selftest
        build/column verify samples/reference-normal.csv
        build/column verify samples/reference-boundary.csv
        build/column solve samples/scenarios.csv
        ;;
    check)
        "$CXX_BIN" -std=c++17 -O2 -Wall -Wextra -pthread -o build/check tools/check.cpp src/model.cpp src/scenario.cpp src/settling.cpp src/numeric.cpp
        build/check samples/reference-normal.csv samples/reference-boundary.csv samples/scenarios.csv
        ;;
    *) echo 'Usage: sh run.sh reference normal|boundary | inputs normal|boundary | asan | solve [case] | verify | selftest | unit | check | all' >&2; exit 2;;
esac
