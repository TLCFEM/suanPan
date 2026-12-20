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

target_sources(${PROJECT_NAME} PRIVATE
        argument.cpp
        async_print.cpp
        command.cpp
        Expression.cpp
        ExpressionParser.cpp
        HDF5Wrapper.cpp
        IntegrationPlan.cpp
        misc.cpp
        resampling.cpp
        tensor.cpp
        utility.cpp
)

if (SP_ENABLE_MPI)
    target_sources(${PROJECT_NAME} PRIVATE eigen_parpack.cpp eigen_pfeast.cpp)
else ()
    target_sources(${PROJECT_NAME} PRIVATE eigen_arpack.cpp eigen_feast.cpp)
endif ()

set(SP_ARGUMENT_COMPILE_DEFINITIONS)

if (SP_ENABLE_AOCL)
    list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AOCL)
endif ()

if (SUANPAN_DATE)
    list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_DATE=${SUANPAN_DATE})
endif ()

if (SP_AMD64)
    if (SP_ENABLE_AVX512)
        list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AVX512)
    elseif (SP_ENABLE_AVX2)
        list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AVX2)
    elseif (SP_ENABLE_AVX)
        list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AVX)
    endif ()
else ()
    list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_NEON)
endif ()

if (SP_ARGUMENT_COMPILE_DEFINITIONS)
    set_property(SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/argument.cpp
            TARGET_DIRECTORY ${PROJECT_NAME}
            APPEND PROPERTY COMPILE_DEFINITIONS "${SP_ARGUMENT_COMPILE_DEFINITIONS}"
    )
endif ()
