#  Copyright (C) 2017-2027 Theodore Chang
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

# arm64/Rocky.Pre.Dockerfile - Build dependencies for ARM64 architecture
# 
# Creates a base image with ARM64-specific dependencies (OpenBLAS, TBB, VTK)
# compiled for Rocky Linux 10 on ARM64.
# 
# Build: docker build -f arm64/Rocky.Pre.Dockerfile -t tlcfem/suanpan-env:latest .
FROM almalinux:10

RUN dnf install -y epel-release && crb enable
RUN dnf install -y gcc g++ gfortran cmake wget git hdf5-devel libglvnd-devel && dnf clean all

# part 1: openblas
# change the following configurations to match your needs
RUN git clone --depth 1 --branch v0.3.33 https://github.com/OpenMathLib/OpenBLAS.git openblas-build && cd openblas-build && \
    make TARGET=ARMV8 DYNAMIC_ARCH=1 BINARY=64 USE_THREAD=1 USE_OPENMP=1 NUM_THREADS=20 NO_SHARED=1 NO_CBLAS=1 NO_LAPACKE=1 GEMM_MULTITHREAD_THRESHOLD=64 && \
    cd .. && mkdir OpenBLAS && cp openblas-build/*.a OpenBLAS && rm -r openblas-build

# part 2: tbb
RUN mkdir tbb-build && cd tbb-build && \
    git clone --depth 1 --branch v2022.3.0 https://github.com/oneapi-src/oneTBB.git && \
    cmake -DCMAKE_BUILD_TYPE=Release -DTBB_TEST=OFF ./oneTBB && cmake --build . --target install --config Release --parallel "$(nproc)"

# part 3: vtk
RUN mkdir vtk-build && cd vtk-build && \
    wget -q https://www.vtk.org/files/release/9.7/VTK-9.7.3.tar.gz && tar xf VTK-9.7.3.tar.gz && \
    cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF ./VTK-9.7.3 && \
    cmake --build . --target install --config Release --parallel "$(nproc)" && \
    cd .. && rm -r vtk-build
