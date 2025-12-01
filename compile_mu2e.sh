#!/usr/bin/env bash
#
# compile_mu2e.sh - improved, safer compile script for the repository
#
# Usage (once after cloning and after mu2e environment setup):
#   mu2einit
#   muse setup HEAD
#   ./compile_mu2e.sh
#
# Subsequent rebuilds after source edits:
#   cd run_dir
#   make -j ${NPROCS:-8}
#
set -euo pipefail

# Configuration: adjust these if your spack prefixes differ
BUILD_DIR="run_dir"
SRC_DIR="../src"
NPROCS="${NPROCS:-8}"   # allow override by exporting NPROCS before running

echo "Starting compile script"
echo "Build directory: ${BUILD_DIR}"
echo "Source directory for CMake: ${SRC_DIR}"
echo "Parallel jobs: ${NPROCS}"
echo ""

# Sanity checks
if ! command -v spack &>/dev/null; then
  echo "Warning: 'spack' not found in PATH. If you are not using spack to manage dependencies, "
  echo "make sure required libraries are available in your environment."
fi

# Create and enter build directory (out-of-source build)
mkdir -p "${BUILD_DIR}"
cd "${BUILD_DIR}"

# Get spack install prefixes (if available) and set include/lib variables.
get_prefix() {
  local pkg="$1"
  if command -v spack &>/dev/null; then
    spack location -i "${pkg}" 2>/dev/null || true
  fi
}

GCC_PREFIX="$(get_prefix gcc || true)"
VDT_PREFIX="$(get_prefix vdt || true)"
JSON_PREFIX="$(get_prefix nlohmann-json || true)"
CLHEP_PREFIX="$(get_prefix clhep || true)"
ROOT_PREFIX="$(get_prefix root || true)"  # kept for completeness

# Build lists for CMake and runtime library path. Only add when non-empty.
CMAKE_PREFIX_PATH=""
LD_PATHS=()

if [[ -n "${GCC_PREFIX}" ]]; then
  CMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH}${GCC_PREFIX};"
  if [[ -d "${GCC_PREFIX}/lib" ]]; then LD_PATHS+=("${GCC_PREFIX}/lib"); fi
  if [[ -d "${GCC_PREFIX}/lib64" ]]; then LD_PATHS+=("${GCC_PREFIX}/lib64"); fi
fi
if [[ -n "${VDT_PREFIX}" ]]; then
  CMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH}${VDT_PREFIX};"
  if [[ -d "${VDT_PREFIX}/lib" ]]; then LD_PATHS+=("${VDT_PREFIX}/lib"); fi
  if [[ -d "${VDT_PREFIX}/lib64" ]]; then LD_PATHS+=("${VDT_PREFIX}/lib64"); fi
fi
if [[ -n "${JSON_PREFIX}" ]]; then
  CMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH}${JSON_PREFIX};"
  if [[ -d "${JSON_PREFIX}/lib" ]]; then LD_PATHS+=("${JSON_PREFIX}/lib"); fi
  if [[ -d "${JSON_PREFIX}/lib64" ]]; then LD_PATHS+=("${JSON_PREFIX}/lib64"); fi
fi
if [[ -n "${CLHEP_PREFIX}" ]]; then
  CMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH}${CLHEP_PREFIX};"
  if [[ -d "${CLHEP_PREFIX}/lib" ]]; then LD_PATHS+=("${CLHEP_PREFIX}/lib"); fi
  if [[ -d "${CLHEP_PREFIX}/lib64" ]]; then LD_PATHS+=("${CLHEP_PREFIX}/lib64"); fi
fi
if [[ -n "${ROOT_PREFIX}" ]]; then
  CMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH}${ROOT_PREFIX};"
  if [[ -d "${ROOT_PREFIX}/lib" ]]; then LD_PATHS+=("${ROOT_PREFIX}/lib"); fi
  if [[ -d "${ROOT_PREFIX}/lib64" ]]; then LD_PATHS+=("${ROOT_PREFIX}/lib64"); fi
fi

# Export CMAKE_PREFIX_PATH so CMake can search these prefixes
if [[ -n "${CMAKE_PREFIX_PATH}" ]]; then
  export CMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH%;;}"  # trim trailing semicolon if any
  echo "CMAKE_PREFIX_PATH set to: ${CMAKE_PREFIX_PATH}"
fi

# Build LD_LIBRARY_PATH from discovered library paths, keeping existing value
if [[ ${#LD_PATHS[@]} -gt 0 ]]; then
  NEW_LD="$(printf "%s:" "${LD_PATHS[@]}")${LD_LIBRARY_PATH:-}"
  NEW_LD="${NEW_LD//::/:}"
  export LD_LIBRARY_PATH="${NEW_LD}"
  echo "LD_LIBRARY_PATH set/updated with spack libs."
fi

# Run CMake to configure the project.
: "${CMAKE_BUILD_TYPE:=Release}"
echo "Configuring project with CMAKE_CXX_STANDARD=20 and CMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}"
cmake "${SRC_DIR}" \
  -DCMAKE_CXX_STANDARD=20 \
  -DCMAKE_BUILD_TYPE="${CMAKE_BUILD_TYPE}" \
  ${CMAKE_PREFIX_PATH:+-DCMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH}"}

# Build. Use cmake --build so it works with any generator.
echo "Building (parallel jobs=${NPROCS})"
cmake --build . -- -j "${NPROCS}"

echo ""
echo "Build complete. Build artifacts are in $(pwd)."
echo "To rebuild after changes: cd ${BUILD_DIR} && make -j ${NPROCS}  (or cmake --build . -- -j ${NPROCS})"