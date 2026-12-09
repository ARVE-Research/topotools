module parametersmod

use iso_fortran_env

implicit none

integer, parameter :: i1 = int8    ! 1 byte integer
integer, parameter :: i2 = int16   ! 2 byte integer
integer, parameter :: i4 = int32   ! 4 byte integer
integer, parameter :: i8 = int64   ! 8 byte integer
integer, parameter :: sp = real32  ! 4 byte real
integer, parameter :: dp = real64  ! 8 byte real

integer, parameter :: stdin  = input_unit
integer, parameter :: stdout = output_unit
integer, parameter :: stderr = error_unit

real(sp), parameter :: pi_sp = 3.1415926_sp
real(dp), parameter :: pi_dp = 3.14159265358979323846_dp

real(dp), parameter :: pir_dp = pi_dp / 180._dp
real(sp), parameter :: pir_sp = pi_sp / 180._sp

integer(i2), parameter :: missing_i2 = -32768
real(sp),    parameter :: missing_sp =  -9999.

end module parametersmod
