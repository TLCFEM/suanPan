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

# arm64/Rocky.Dockerfile - Build ARM64 suanPan binary
# 
# Uses tlcfem/suanpan-env:latest as base, compiles suanPan with ARM64 support
# and creates a minimal runtime image for deployment on ARM64 systems.
# 
# Build: docker build -f arm64/Rocky.Dockerfile -t tlcfem/suanpan-arm64:latest .
FROM tlcfem/suanpan-env:latest AS build

# part 3: suanpan
RUN git clone --recurse-submodules --depth 1 --branch dev https://github.com/TLCFEM/suanPan.git && cd suanPan && mkdir build && cd build && \
    cmake -DCMAKE_BUILD_TYPE=Release -DSP_ENABLE_SYSLIB=ON -DSP_OPENBLAS_PATH=/OpenBLAS/libopenblas.a -DSP_BUILD_PARALLEL=ON -DSP_ENABLE_HDF5=ON -DSP_ENABLE_VTK=ON -DSP_ENABLE_AVX2=OFF .. && make -j"$(nproc)"

FROM almalinux:10

RUN dnf install -y epel-release && crb enable && dnf install -y libgomp hdf5 libX11

COPY --from=build /tbb-build /tbb-build

RUN find /tbb-build -name "libtbb*.so*" -exec cp {} /usr/local/lib64 \; && rm -r tbb-build

COPY --from=build /suanPan/build/suanPan /usr/local/bin/suanPan

RUN ln -s /usr/local/bin/suanPan /usr/local/bin/suanpan
RUN ln -s /usr/local/bin/suanPan /usr/local/bin/sp

RUN sp -v
