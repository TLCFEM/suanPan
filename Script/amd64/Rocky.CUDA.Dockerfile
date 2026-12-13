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

# amd64/Rocky.CUDA.Dockerfile - Build CUDA-enabled suanPan binary
# 
# Uses tlcfem/suanpan-env:cuda as base, compiles suanPan with CUDA and MKL
# support, and creates a minimal runtime RPM package for GPU deployment.
# 
# Build: docker build -f amd64/Rocky.CUDA.Dockerfile -t tlcfem/suanpan-cuda:latest .
FROM tlcfem/suanpan-env:cuda AS build

RUN git clone --recurse-submodules --branch dev --depth 1 https://github.com/TLCFEM/suanPan.git && cd suanPan && mkdir build && cd build && \
    cmake -DCMAKE_BUILD_TYPE=Release -DSP_BUILD_PARALLEL=ON -DSP_ENABLE_HDF5=ON -DSP_ENABLE_AVX2=OFF -DSP_ENABLE_VTK=ON -DSP_ENABLE_MKL=ON -DSP_ENABLE_IOMP=OFF -DSP_ENABLE_SHARED_MKL=OFF -DSP_ENABLE_CUDA=ON -DBUILD_PACKAGE=RPM .. && make package -j"$(nproc)" && cp suanPan*.rpm / && \
    cd / && rm -r suanPan

FROM nvidia/cuda:13.5.0-devel-rockylinux9

COPY --from=build /suanPan*.rpm /

RUN dnf install ./suanPan*.rpm -y && \
    dnf clean all && rm ./suanPan*.rpm

RUN ln -s /usr/bin/suanPan /usr/bin/suanpan
RUN ln -s /usr/bin/suanPan /usr/bin/sp

RUN sp -v
