#!/usr/bin/env bash
#
# Build Boost (incl. Boost.Python) + eigenpy for ONE CPython tag into /opt/deps/<tag> and tar it.
#
# Run inside the manylinux container, ONE tag per invocation, so build-ci-image.yml can fan the
# per-CPython builds across a matrix (parallel) instead of a serial Dockerfile loop.  The assembly
# Dockerfile then just COPYs the resulting tarballs in.  Recipe mirrors the wheel job's historical
# CIBW_BEFORE_BUILD_LINUX exactly.
#
# Usage (from the repo root, cwd mounted at /work):
#   docker run --rm -v "$PWD:/work" -w /work -e BOOST_VERSION -e EIGEN_VERSION -e EIGENPY_VERSION \
#     -e JRL_CMAKEMODULES_VERSION \
#     quay.io/pypa/manylinux_2_34_x86_64 bash docker/manylinux-deps/build-python-deps.sh cp312-cp312
#
# Emits ./deps-<tag>.tar.gz (paths rooted at opt/deps/<tag>, so the image extracts it with -C /).

set -euxo pipefail
TAG="${1:?usage: build-python-deps.sh <cpXY-cpXY>}"
: "${BOOST_VERSION:?}"; : "${EIGEN_VERSION:?}"; : "${EIGENPY_VERSION:?}"; : "${JRL_CMAKEMODULES_VERSION:?}"
OUT="$PWD"   # mounted workspace, before we cd away

yum install -y wget gmp-devel mpfr-devel libmpc-devel libtool >/dev/null
yum clean all

# Eigen -> /usr/local, needed only to BUILD eigenpy here (the assembly image ships its own copy for
# the bertini compile; the tarball carries only /opt/deps/<tag>).  Headers only: Eigen 5 would
# otherwise install its BLAS and LAPACK libraries, which nothing here builds, and the install fails.
cd /tmp
wget -q "https://gitlab.com/libeigen/eigen/-/archive/${EIGEN_VERSION}/eigen-${EIGEN_VERSION}.tar.gz"
tar xzf "eigen-${EIGEN_VERSION}.tar.gz"
cmake -S "eigen-${EIGEN_VERSION}" -B /tmp/eigen-bld -DCMAKE_INSTALL_PREFIX=/usr/local -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=OFF -DEIGEN_BUILD_TESTING=OFF -DEIGEN_BUILD_DOC=OFF -DEIGEN_BUILD_BLAS=OFF -DEIGEN_BUILD_LAPACK=OFF
cmake --install /tmp/eigen-bld

PY="/opt/python/${TAG}/bin/python"
[ -x "$PY" ] || { echo "missing interpreter: $PY"; exit 1; }
"$PY" -m pip install -q numpy scipy
PREFIX="/opt/deps/${TAG}"
PY_VER="$("$PY" -c 'import sys;print(f"{sys.version_info.major}.{sys.version_info.minor}")')"
PY_INC="$("$PY" -c 'import sysconfig;print(sysconfig.get_path("include"))')"
PY_LIB="$("$PY" -c 'import sysconfig;print(sysconfig.get_config_var("LIBDIR") or "")')"

cd /tmp
BU="boost_$(echo "${BOOST_VERSION}" | tr . _)"
wget -q "https://archives.boost.io/release/${BOOST_VERSION}/source/${BU}.tar.bz2"
tar xjf "${BU}.tar.bz2"
cd "${BU}"
./bootstrap.sh --with-python="$PY" --prefix="$PREFIX"
printf 'using python : %s : %s : %s : %s ;\n' "$PY_VER" "$PY" "$PY_INC" "$PY_LIB" > user-config.jam
./b2 install -j"$(nproc)" --user-config=user-config.jam python="$PY_VER" --without-mpi

# eigenpy 4 has no release tarball: GitHub's archive of its tag, which carries no jrl-cmakemodules.
# Left alone, eigenpy's CMake fetches jrl-cmakemodules' `master` branch, so the pinned version is
# handed to it instead (JRL_CMAKEMODULES_SOURCE_DIR).
cd /tmp
wget -q -O eigenpy.tar.gz "https://github.com/stack-of-tasks/eigenpy/archive/refs/tags/v${EIGENPY_VERSION}.tar.gz"
wget -q -O jrl-cmakemodules.tar.gz "https://github.com/jrl-umi3218/jrl-cmakemodules/archive/refs/tags/v${JRL_CMAKEMODULES_VERSION}.tar.gz"
tar xzf eigenpy.tar.gz
tar xzf jrl-cmakemodules.tar.gz
cmake -S "eigenpy-${EIGENPY_VERSION}" -B /tmp/eigenpy-bld \
  -DJRL_CMAKEMODULES_SOURCE_DIR="/tmp/jrl-cmakemodules-${JRL_CMAKEMODULES_VERSION}" \
  -DCMAKE_PREFIX_PATH="$PREFIX" -DCMAKE_INSTALL_PREFIX="$PREFIX" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON -DPython_EXECUTABLE="$PY" -DPython3_EXECUTABLE="$PY" \
  -DBUILD_TESTING=OFF -DCMAKE_INSTALL_DO_STRIP=ON
cmake --build /tmp/eigenpy-bld -j2 --target install

find "$PREFIX" -name '*.so*' -type f -exec strip --strip-unneeded {} + 2>/dev/null || true

tar czf "${OUT}/deps-${TAG}.tar.gz" -C / "opt/deps/${TAG}"
chmod a+r "${OUT}/deps-${TAG}.tar.gz"
ls -lh "${OUT}/deps-${TAG}.tar.gz"
