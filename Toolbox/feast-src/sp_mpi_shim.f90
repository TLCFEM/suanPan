/*******************************************************************************
 * Copyright (C) 2017-2026 Theodore Chang
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/

! FEAST is compiled with the same integer width as the BLAS library it calls (ILP64 in a
! 64-bit indexing build), but MPI libraries are standard 32-bit. The MPI calls of FEAST are
! redirected here by the preprocessor. This file is compiled with default (32-bit) integers,
! so the actual MPI calls use the standard ABI, while the arguments handed over by FEAST are
! 64-bit integers that are truncated on the way in and widened on the way out.
!
! Fortran passes scalars by reference, so reading the low four bytes of a 64-bit integer
! argument yields the value as long as it fits in a 32-bit integer, which is always the case
! for counts, ranks, tags, communicators and datatype/operation handles.
!
! Buffers are forwarded untouched. Integer arrays are sent as MPI_INTEGER8 because FEAST
! declares them as default integers, which are eight bytes wide.

subroutine sp_mpi_allreduce(sendbuf, recvbuf, count, dtype, op, comm, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: sendbuf, recvbuf, ierr
    integer(8) :: count, dtype, op, comm
    integer(4) :: c4, d4, o4, m4, i4

    c4 = int(count, 4)
    d4 = int(dtype, 4)
    o4 = int(op, 4)
    m4 = int(comm, 4)

    if(d4 == MPI_INTEGER) d4 = MPI_INTEGER8

    ! MPI_IN_PLACE is declared in a common block, whose layout depends on the integer width of
    ! the translation unit. Comparing the address of the send buffer against the address the
    ! 32-bit view of that common block reserves for MPI_IN_PLACE identifies the in-place form.
    ! The second comparison covers MPICH, where MPI_IN_PLACE follows the eight byte MPI_BOTTOM
    ! and thus shares its address with the 32-bit MPI_STATUS_IGNORE.
    if(loc(sendbuf) == loc(MPI_IN_PLACE) .or. loc(sendbuf) == loc(MPI_STATUS_IGNORE)) then
        call MPI_ALLREDUCE(MPI_IN_PLACE, recvbuf, c4, d4, o4, m4, i4)
    else
        call MPI_ALLREDUCE(sendbuf, recvbuf, c4, d4, o4, m4, i4)
    end if

    ierr = int(i4, 8)
end subroutine sp_mpi_allreduce

subroutine sp_mpi_bcast(buf, count, dtype, root, comm, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: buf, ierr
    integer(8) :: count, dtype, root, comm
    integer(4) :: c4, d4, r4, m4, i4

    c4 = int(count, 4)
    d4 = int(dtype, 4)
    r4 = int(root, 4)
    m4 = int(comm, 4)

    if(d4 == MPI_INTEGER) d4 = MPI_INTEGER8

    call MPI_BCAST(buf, c4, d4, r4, m4, i4)

    ierr = int(i4, 8)
end subroutine sp_mpi_bcast

subroutine sp_mpi_barrier(comm, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: comm, ierr
    integer(4) :: m4, i4

    m4 = int(comm, 4)

    call MPI_BARRIER(m4, i4)

    ierr = int(i4, 8)
end subroutine sp_mpi_barrier

subroutine sp_mpi_comm_rank(comm, rank, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: comm, rank, ierr
    integer(4) :: m4, r4, i4

    m4 = int(comm, 4)

    call MPI_COMM_RANK(m4, r4, i4)

    rank = int(r4, 8)
    ierr = int(i4, 8)
end subroutine sp_mpi_comm_rank

subroutine sp_mpi_comm_size(comm, nprocs, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: comm, nprocs, ierr
    integer(4) :: m4, n4, i4

    m4 = int(comm, 4)

    call MPI_COMM_SIZE(m4, n4, i4)

    nprocs = int(n4, 8)
    ierr = int(i4, 8)
end subroutine sp_mpi_comm_size

subroutine sp_mpi_comm_split(comm, color, key, newcomm, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: comm, color, key, newcomm, ierr
    integer(4) :: m4, c4, k4, n4, i4

    m4 = int(comm, 4)
    c4 = int(color, 4)
    k4 = int(key, 4)

    call MPI_COMM_SPLIT(m4, c4, k4, n4, i4)

    newcomm = int(n4, 8)
    ierr = int(i4, 8)
end subroutine sp_mpi_comm_split

subroutine sp_mpi_isend(buf, count, dtype, dest, tag, comm, request, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: buf, ierr
    integer(8) :: count, dtype, dest, tag, comm, request
    integer(4) :: c4, d4, t4, g4, m4, r4, i4

    c4 = int(count, 4)
    d4 = int(dtype, 4)
    t4 = int(dest, 4)
    g4 = int(tag, 4)
    m4 = int(comm, 4)

    if(d4 == MPI_INTEGER) d4 = MPI_INTEGER8

    call MPI_ISEND(buf, c4, d4, t4, g4, m4, r4, i4)

    request = int(r4, 8)
    ierr = int(i4, 8)
end subroutine sp_mpi_isend

subroutine sp_mpi_recv(buf, count, dtype, source, tag, comm, status, ierr)
    implicit none
    include 'mpif.h'

    integer(8) :: buf, ierr
    integer(8) :: count, dtype, source, tag, comm
    integer(8) :: status(MPI_STATUS_SIZE)
    integer(4) :: c4, d4, s4, g4, m4, i4
    integer(4) :: s4_status(MPI_STATUS_SIZE)

    c4 = int(count, 4)
    d4 = int(dtype, 4)
    s4 = int(source, 4)
    g4 = int(tag, 4)
    m4 = int(comm, 4)

    if(d4 == MPI_INTEGER) d4 = MPI_INTEGER8

    call MPI_RECV(buf, c4, d4, s4, g4, m4, s4_status, i4)

    status = int(s4_status, 8)
    ierr = int(i4, 8)
end subroutine sp_mpi_recv
