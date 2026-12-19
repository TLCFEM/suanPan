!  Copyright (C) 2017-2027 Theodore Chang
!
!  This program is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  This program is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
!  You should have received a copy of the GNU General Public License
!  along with this program.  If not, see <https://www.gnu.org/licenses/>.

module omp_lib
    implicit none
contains
    integer function omp_get_max_threads()
        omp_get_max_threads = 1
    end function omp_get_max_threads
    subroutine omp_set_num_threads(n)
        integer, intent(in) :: n
    end subroutine omp_set_num_threads
    integer function omp_get_thread_num()
        omp_get_thread_num = 0
    end function omp_get_thread_num
    double precision function omp_get_wtime()
        integer(8) :: count, rate
        call system_clock(count, rate)
        omp_get_wtime = dble(count) / dble(max(1_8, rate))
    end function omp_get_wtime
end module omp_lib
