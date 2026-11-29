#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export PATH="$HOME/.cargo/bin:/opt/homebrew/bin:$PATH"

OS="$(uname -s)"
EXTRA_CPPFLAGS=""
EXTRA_LDFLAGS=""

if [[ "$OS" == "Darwin" ]]; then
    if [[ -f /opt/homebrew/include/libdeflate.h ]]; then
        EXTRA_CPPFLAGS="-I/opt/homebrew/include"
        EXTRA_LDFLAGS="-L/opt/homebrew/lib"
    elif [[ -f /usr/local/include/libdeflate.h ]]; then
        EXTRA_CPPFLAGS="-I/usr/local/include"
        EXTRA_LDFLAGS="-L/usr/local/lib"
    fi
fi

export CPPFLAGS="${EXTRA_CPPFLAGS} ${CPPFLAGS:-}"
export LDFLAGS="${EXTRA_LDFLAGS} ${LDFLAGS:-}"
export CFLAGS="-O3 -g -Wall"

echo "=== Configuring bundled htslib-1.25 with mandatory libdeflate ==="
(
    cd htslib-1.25
    ./configure --with-libdeflate
)

echo "=== Verifying HAVE_LIBDEFLATE in htslib-1.25/config.h ==="
if ! grep -q '^#define HAVE_LIBDEFLATE 1' htslib-1.25/config.h; then
    echo "ERROR: libdeflate was not enabled in htslib-1.25/config.h. Install libdeflate headers/library first." >&2
    exit 1
fi

echo "=== Configuring AkitaVCF (strict non-GSL MIT/Expat) ==="
./configure --disable-libgsl --with-htslib=htslib-1.25

if [[ "$OS" == "Darwin" ]]; then
    NCPU="$(sysctl -n hw.ncpu)"
else
    NCPU="$(nproc)"
fi

echo "=== Building Rust akitavcf-core and akitavcf binary (-O3, -j${NCPU}) ==="
make -j"${NCPU}" akitavcf

echo "=== Verifying dynamic linkage (0 libgsl, mandatory libdeflate) ==="
if [[ "$OS" == "Darwin" ]]; then
    LINK_OUT="$(otool -L ./akitavcf)"
else
    LINK_OUT="$(ldd ./akitavcf)"
fi
echo "$LINK_OUT"

if echo "$LINK_OUT" | grep -qi "gsl"; then
    echo "ERROR: Forbidden libgsl linkage detected!" >&2
    exit 1
fi

if ! echo "$LINK_OUT" | grep -qi "libdeflate"; then
    echo "ERROR: Mandatory libdeflate linkage missing from akitavcf!" >&2
    exit 1
fi

echo "=== AkitaVCF version ==="
./akitavcf --version
echo "=== Build and linkage verification PASSED ==="
