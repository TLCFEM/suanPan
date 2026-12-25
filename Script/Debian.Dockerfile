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

# Debian.Dockerfile - Build suanPan on Debian 12
# 
# Compiles suanPan with Intel oneAPI MKL and creates a Debian DEB package.
# Includes VTK for visualization support.
# 
# Build: docker build -f Debian.Dockerfile -t tlcfem/suanpan-debian:latest .
FROM debian:12 AS build

RUN apt-get update -y && apt-get install -y --no-install-recommends wget gnupg ca-certificates gcc g++ gfortran cmake git libxt-dev freeglut3-dev libxcursor-dev file dpkg-dev && rm -rf /var/lib/apt/lists/*

RUN wget -q https://registrationcenter-download.intel.com/akdlm/IRC_NAS/21985c73-68ae-4909-bbd5-0727107dbeef/intel-onemkl-2026.2.2.8_offline.sh && sh ./intel-onemkl-2026.2.2.8_offline.sh -a --silent --eula accept && rm ./intel-onemkl-2026.2.2.8_offline.sh

RUN mkdir vtk-build && cd vtk-build && \
    wget -q https://www.vtk.org/files/release/9.7/VTK-9.7.3.tar.gz && tar xf VTK-9.7.3.tar.gz && \
    cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF ./VTK-9.7.3 && \
    make install -j"$(nproc)" && cd .. && rm -r vtk-build

RUN git clone --recurse-submodules -b dev --depth 1 https://github.com/TLCFEM/suanPan.git && cd suanPan && \
    ./Script/linux-dependency.sh ubuntu-22.04 && \
    mkdir build && cd build && \
    cmake \
    -DBUILD_PACKAGE=DEB \
    -DCMAKE_BUILD_TYPE=Release \
    -DSP_BUILD_PARALLEL=ON \
    -DSP_ENABLE_AVX2=OFF \
    -DSP_ENABLE_HDF5=ON \
    -DSP_ENABLE_IOMP=OFF \
    -DSP_ENABLE_MKL=ON \
    -DSP_ENABLE_SHARED_MKL=OFF \
    -DSP_ENABLE_VTK=ON \
    -DCMAKE_INSTALL_PREFIX=/suanPan-debian12 \
    .. && \
    make package -j"$(nproc)" && cp suanPan*.deb / && \
    make install && tar -C /suanPan-debian12 -czf /suanPan-debian12.tar.gz . && \
    cd / && rm -r suanPan

FROM debian:12

COPY --from=build /suanPan*.deb /
COPY --from=build /suanPan-debian12.tar.gz /

RUN apt-get update -y && apt-get install -y --no-install-recommends coreutils ./suanPan*.deb && rm ./suanPan*.deb && rm -rf /var/lib/apt/lists/*

RUN ln -s /usr/bin/suanPan /usr/bin/suanpan
RUN ln -s /usr/bin/suanPan /usr/bin/sp

RUN sp -v
