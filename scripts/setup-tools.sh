#!/bin/bash
# One-time setup script for dRNA-seq pipeline
# Run this once before using the pipeline: pixi run setup
# Do NOT run this in parallel from multiple nodes

set -euo pipefail

# Get the directory where this script is located, then go to repo root
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# ============================================================================
# Configuration
# ============================================================================
DORADO_VERSION="${DORADO_VERSION:-$(awk '/^dorado_version:/ {print $2}' "${REPO_ROOT}/config/config-base.yml")}"
DORADO_MODEL="${DORADO_MODEL:-$(awk '/^dorado_model:/ {print $2}' "${REPO_ROOT}/config/config-base.yml")}"
CUDA_VERSION="${CUDA_VERSION:-cu124}"
DORADO_DIR="${REPO_ROOT}/resources/tools/dorado/${DORADO_VERSION}"
MODEL_DIR="${REPO_ROOT}/resources/models"

ESCPOD_VERSION="${ESCPOD_VERSION:-$(awk '/^escpod_version:/ {print $2}' "${REPO_ROOT}/config/config-base.yml")}"
ESCPOD_DIR="${REPO_ROOT}/resources/tools/escpod/${ESCPOD_VERSION}"
# Pinned checksums of the release tarballs (the release's SHA256SUMS.txt), pinned
# rather than fetched beside the tarball so a re-tagged upstream release is caught.
# They belong to escpod_version in config-base.yml: bump them together.
ESCPOD_SHA256_x86_64_linux="74638516e41755e94c1b3b7d6c2df147e88798a1af37a715be7934ee1bdfcbb2"
ESCPOD_SHA256_aarch64_linux="9a560cd29ac93974b3f8a306849e1223522f98daf84f6a7bc0bff05866e3b215"
ESCPOD_SHA256_x86_64_darwin="0abeed9dfb084b44af0b68b705148391ba1988085b40e867fed7107fe1439060"
ESCPOD_SHA256_aarch64_darwin="6bd57d4d452711ae2e9f12eb5b5989e89a9c1c43d10e1277de18b55e43114981"

# ============================================================================
# Helper Functions
# ============================================================================
detect_platform() {
    local system machine
    system=$(uname -s | tr '[:upper:]' '[:lower:]')
    machine=$(uname -m | tr '[:upper:]' '[:lower:]')

    case "${machine}" in
        arm64|aarch64) arch="arm64" ;;
        x86_64|amd64|x64) arch="x64" ;;
        *) echo "Error: Unsupported architecture: ${machine}" >&2; return 1 ;;
    esac

    case "${system}" in
        linux) os_suffix="linux-${arch}"; file_ext="tar.gz" ;;
        darwin) os_suffix="osx-${arch}"; file_ext="zip" ;;
        *) echo "Error: Unsupported OS: ${system}" >&2; return 1 ;;
    esac

    echo "${os_suffix}|${file_ext}"
}

download_dorado() {
    local platform_info os_suffix file_ext url tmpfile
    platform_info=$(detect_platform) || return 1
    os_suffix="${platform_info%|*}"
    file_ext="${platform_info#*|}"
    url="https://cdn.oxfordnanoportal.com/software/analysis/dorado-${DORADO_VERSION}-${os_suffix}.${file_ext}"
    tmpfile="/tmp/dorado.${file_ext}"

    echo "Downloading dorado ${DORADO_VERSION} for ${os_suffix}..."
    mkdir -p "${DORADO_DIR}"

    if ! curl -L -o "${tmpfile}" "${url}"; then
        echo "Error: Failed to download dorado from ${url}" >&2
        return 1
    fi

    echo "Extracting dorado..."
    if [ "${file_ext}" = "tar.gz" ]; then
        tar -xzf "${tmpfile}" -C "${DORADO_DIR}" --strip-components=1
    elif [ "${file_ext}" = "zip" ]; then
        local tmpdir="${DORADO_DIR}_temp"
        unzip -o "${tmpfile}" -d "${tmpdir}"
        mv "${tmpdir}"/*/* "${DORADO_DIR}/"
        rm -rf "${tmpdir}"
    fi

    rm -f "${tmpfile}"
    chmod +x "${DORADO_DIR}/bin/dorado"
    echo "Dorado installed to ${DORADO_DIR}"
}

escpod_target() {
    # Rust target triple of the release artifacts; the Linux builds are static
    # musl, so they run whatever the host glibc.
    local system machine
    system=$(uname -s | tr '[:upper:]' '[:lower:]')
    machine=$(uname -m | tr '[:upper:]' '[:lower:]')

    case "${machine}" in
        arm64|aarch64) machine="aarch64" ;;
        x86_64|amd64|x64) machine="x86_64" ;;
        *) echo "Error: Unsupported architecture: ${machine}" >&2; return 1 ;;
    esac

    case "${system}" in
        linux) echo "${machine}-unknown-linux-musl" ;;
        darwin) echo "${machine}-apple-darwin" ;;
        *) echo "Error: Unsupported OS: ${system}" >&2; return 1 ;;
    esac
}

download_escpod() {
    local target url tmpfile expected actual
    target=$(escpod_target) || return 1

    case "${target}" in
        x86_64-unknown-linux-musl)  expected="${ESCPOD_SHA256_x86_64_linux}" ;;
        aarch64-unknown-linux-musl) expected="${ESCPOD_SHA256_aarch64_linux}" ;;
        x86_64-apple-darwin)        expected="${ESCPOD_SHA256_x86_64_darwin}" ;;
        aarch64-apple-darwin)       expected="${ESCPOD_SHA256_aarch64_darwin}" ;;
        *) echo "Error: no pinned checksum for target ${target}" >&2; return 1 ;;
    esac

    url="https://github.com/rnabioco/escapepod-rs/releases/download/v${ESCPOD_VERSION}/escpod-v${ESCPOD_VERSION}-${target}.tar.gz"
    tmpfile="$(mktemp -t escpod.XXXXXX.tar.gz)"

    echo "Downloading escpod ${ESCPOD_VERSION} for ${target}..."
    if ! curl -fL -o "${tmpfile}" "${url}"; then
        echo "Error: Failed to download escpod from ${url}" >&2
        rm -f "${tmpfile}"
        return 1
    fi

    actual=$(sha256sum "${tmpfile}" | awk '{print $1}')
    if [ "${actual}" != "${expected}" ]; then
        echo "Error: escpod checksum mismatch for ${target}" >&2
        echo "  expected ${expected}" >&2
        echo "  actual   ${actual}" >&2
        rm -f "${tmpfile}"
        return 1
    fi

    mkdir -p "${ESCPOD_DIR}/bin"
    # The tarball holds the bare `escpod` binary.
    tar -xzf "${tmpfile}" -C "${ESCPOD_DIR}/bin"
    rm -f "${tmpfile}"
    chmod +x "${ESCPOD_DIR}/bin/escpod"
    echo "escpod installed to ${ESCPOD_DIR}"
}

download_model() {
    local model_path="${MODEL_DIR}/${DORADO_MODEL}"
    echo "Downloading dorado model ${DORADO_MODEL}..."
    mkdir -p "${MODEL_DIR}"

    if ! "${DORADO_DIR}/bin/dorado" download --model "${DORADO_MODEL}" --models-directory "${MODEL_DIR}"; then
        echo "Error: Failed to download model ${DORADO_MODEL}" >&2
        return 1
    fi

    touch "${model_path}/.downloaded"
    echo "Model installed to ${model_path}"
}

# ============================================================================
# Dorado Setup
# ============================================================================
echo "=== Checking dorado ==="
if [ -x "${DORADO_DIR}/bin/dorado" ]; then
    echo "Dorado already installed at ${DORADO_DIR}"
else
    download_dorado
fi

echo "=== Checking dorado model ==="
if [ -d "${MODEL_DIR}/${DORADO_MODEL}" ]; then
    echo "Model already installed at ${MODEL_DIR}/${DORADO_MODEL}"
else
    download_model
fi

# ============================================================================
# escpod (LDX demultiplexing)
# ============================================================================
# `escpod demux` is the CTC-CRF barcode demultiplexer behind `ldx.enabled`. The
# model it needs is vendored in resources/models/demux/, not downloaded. The CPU
# build installed here is what `ldx.gpu: false` uses; a GPU build is not fetched
# (point `ldx.escpod` at one if you set `ldx.gpu: true`).
echo "=== Checking escpod ==="
if [ -x "${ESCPOD_DIR}/bin/escpod" ]; then
    echo "escpod already installed at ${ESCPOD_DIR}"
else
    download_escpod
fi

# ============================================================================
# Modification Models
# ============================================================================
download_mod_models() {
    local mod_bases="${MODIFIED_BASES:-m5C_2OmeC inosine_m6A_2OmeA pseU_2OmeU 2OmeG}"
    for mod in ${mod_bases}; do
        local mod_model="${DORADO_MODEL}_${mod}@v1"
        local mod_path="${MODEL_DIR}/${mod_model}"
        if [ -d "${mod_path}" ]; then
            echo "  Modification model ${mod_model} already exists"
            continue
        fi
        echo "  Downloading ${mod_model}..."
        if ! "${DORADO_DIR}/bin/dorado" download --model "${mod_model}" --models-directory "${MODEL_DIR}"; then
            echo "Error: Failed to download modification model ${mod_model}" >&2
            return 1
        fi
    done
}

echo "=== Checking modification models ==="
download_mod_models

# ============================================================================
# Remora Setup (via uv)
# ============================================================================
echo "=== Checking remora ==="
if python -c "import remora" 2>/dev/null; then
    echo "Remora already installed"
else
    echo "Installing PyTorch with CUDA support (${CUDA_VERSION})..."
    uv pip install torch --index-url "https://download.pytorch.org/whl/${CUDA_VERSION}"

    echo "Installing remora dependencies (excluding pyarrow/numpy to preserve conda versions)..."
    uv pip install plotnine statsmodels thop

    echo "Installing ont-remora from GitHub..."
    uv pip install --no-deps "git+https://github.com/nanoporetech/remora.git"

    echo "Remora installed successfully"
fi

# ============================================================================
# Pod5 Setup (via uv — bioconda version is outdated)
# ============================================================================
echo "=== Checking pod5 ==="
POD5_MIN_VERSION="0.3.36"
current_pod5=$(python -c "import pod5; print(pod5.__version__)" 2>/dev/null || echo "0.0.0")
if python -c "from packaging.version import Version; exit(0 if Version('${current_pod5}') >= Version('${POD5_MIN_VERSION}') else 1)" 2>/dev/null; then
    echo "Pod5 ${current_pod5} already installed (>= ${POD5_MIN_VERSION})"
else
    echo "Installing pod5 >= ${POD5_MIN_VERSION}..."
    uv pip install --no-deps "pod5>=${POD5_MIN_VERSION}"
    # pod5 needs 'deprecated' but --no-deps skips it
    uv pip install deprecated
    echo "Pod5 installed successfully"
fi

# ============================================================================
# WarpDemuX Setup (via uv)
# ============================================================================
echo "=== Checking WarpDemuX ==="
if python -c "import warpdemux" 2>/dev/null; then
    echo "WarpDemuX already installed"
else
    echo "Cloning WarpDemuX..."
    [ -d resources/tools/WarpDemuX ] || git clone --recursive https://github.com/KleistLab/WarpDemuX.git resources/tools/WarpDemuX
    echo "Installing WarpDemuX..."
    uv pip install -e resources/tools/WarpDemuX
    echo "WarpDemuX installed successfully"
fi

# ============================================================================
# Reconcile pyarrow: ensure pip hasn't overridden conda's version
# ============================================================================
echo "=== Reconciling pyarrow with conda ==="
CONDA_PYARROW_VERSION=$(pixi list pyarrow 2>/dev/null \
    | awk '/^pyarrow[[:space:]]/ {print $2}')
if [ -n "${CONDA_PYARROW_VERSION}" ]; then
    PIP_PYARROW_VERSION=$(python -c "import pyarrow; print(pyarrow.__version__)" 2>/dev/null || echo "")
    if [ "${PIP_PYARROW_VERSION}" != "${CONDA_PYARROW_VERSION}" ]; then
        echo "pyarrow mismatch: pip has ${PIP_PYARROW_VERSION}, conda expects ${CONDA_PYARROW_VERSION}"
        echo "Force-reinstalling pyarrow==${CONDA_PYARROW_VERSION}..."
        uv pip install --force-reinstall "pyarrow==${CONDA_PYARROW_VERSION}"
    else
        echo "pyarrow ${PIP_PYARROW_VERSION} matches conda — OK"
    fi
fi

echo "=== Setup complete ==="
