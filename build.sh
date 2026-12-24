#!/bin/bash
# Builds build/breakdown.
#
#   ./build.sh [RATTLE_FOLDER]   with the Rattle compiler. RATTLE_FOLDER is the folder rattle/ of its source,
#                                by default ../../rattle-toolchain/rattle. The build is not proved.
#   ./build.sh --proved          the same with its proof of memory safety. It needs Bazelisk, as `bazelisk` or as the
#                                variable BAZELISK, and the compiler where MODULE.bazel says.
#   ./build.sh --rust            with the Rust compiler (tested with nightly 2026-08-15).
#
# The variable RATTLE can name another compiler than RATTLE_FOLDER/build/rattle.
set -euo pipefail
folder=${1:+$(realpath "$1" 2> /dev/null || true)}
cd "$(dirname "$(realpath "$0")")"
mkdir -p build

if [ "${1:-}" = --rust ]; then
  rustc --edition 2024 -C opt-level=3 --crate-name breakdown -o build/breakdown src/main.rs
  exit
fi

if [ "${1:-}" = --proved ]; then
  bazelisk=${BAZELISK:-$(command -v bazelisk || realpath ../../rattle-toolchain/bazel-bin/bazelisk)}
  # The outputs stay in the compiler's folder
  output=$(realpath ../../rattle-toolchain/bazel-bin)
  BAZELISK_HOME=$output/cache "$bazelisk" --output_user_root="$output/output" build //:breakdown
  install -m 755 bazel-bin/breakdown build/breakdown
  exit
fi

folder=$(realpath "${folder:-../../rattle-toolchain/rattle}")
rattle=${RATTLE:-$folder/build/rattle}
[ -x "$rattle" ] || rattle=$folder/build/stage2/rattle
[ -x "$rattle" ] || { echo "error: there is no Rattle compiler in $folder/build" >&2; exit 1; }

library() { echo "$1=$folder/library/$1/src/lib.rt${2:-}"; }
"$rattle" build --unproved -O3 --crate-name breakdown --output build/breakdown.new \
  --library-crates core,os,access,heap,global,alloc,std \
  "$(library core)" "$(library os ,core)" "$(library access ,core,os)" "$(library heap ,core,access,os)" \
  "$(library global ,core)" "$(library alloc ,core,global)" "$(library std ,core,access,alloc,global,heap,os)" \
  breakdown=src/main.rs,core,std
mv build/breakdown.new build/breakdown
