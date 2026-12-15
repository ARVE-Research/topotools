module statsmod

implicit none

public :: median
public :: stdev
public :: circle_mean
public :: circle_stdev

! module to calculate median and standard deviation of an input vector

! ----------------------------------------------------------------------------------------
! interfaces for overloaded functions

interface median

  module procedure median_i2,median_sp

end interface median

! --

interface stdev

  module procedure stdev_i2,stdev_sp

end interface stdev

! ----------------------------------------------------------------------------------------

contains

! -----------

function median_i2(vals)

  use parametersmod, only : i2

  implicit none

  integer(i2), dimension(:), intent(in) :: vals
  integer(i2)                           :: median_i2

  ! --

  median_i2 = nint(median_sp(real(vals)),i2)

end function median_i2

! -----------

function median_sp(vals)

use parametersmod, only : sp
use sortmod,       only : sort

implicit none

real(sp), dimension(:)  :: vals
real(sp)                :: median_sp

integer :: n
integer :: i

! ---

n = size(vals)

i = 1 + n / 2

call sort(vals)

if (mod(n,2) == 1) then ! there are a odd number of values

  median_sp = vals(i)

else if (i > 1) then

  median_sp = 0.5 * (vals(i-1) + vals(i))
  
else 

  write(0,*)'something weird is going on',n,i
  stop

end if

end function median_sp

! -----------

function stdev_i2(vals)

use parametersmod, only : i2,sp

implicit none

integer(i2), dimension(:), intent(in)  :: vals
integer(i2)                            :: stdev_i2

! --

stdev_i2 = nint(stdev_sp(real(vals)),i2)

end function stdev_i2

! -----------

function stdev_sp(vals)

use parametersmod, only : i4,sp

implicit none

real(sp), dimension(:), intent(in)  :: vals
real(sp) :: stdev_sp

integer :: n

real(sp) :: rn
real(sp) :: mean

! --

n = size(vals)

rn = 1. / real(n)

mean = rn * sum(vals)

stdev_sp = sqrt(rn * sum((vals - mean)**2))

end function stdev_sp

! -----------

function circle_mean(vals)

  ! Reference: (Wikipedia) Mean of circular quantities

  use parametersmod, only : i4,sp,missing_sp,d2r => pir_sp

  implicit none

  real(sp), dimension(:), intent(in)  :: vals
  real(sp) :: circle_mean

  integer(i4) :: n

  real(sp) :: sin_sum
  real(sp) :: cos_sum

  n = size(vals)

  sin_sum = sum(sin(vals * d2r))

  cos_sum = sum(cos(vals * d2r))

  ! ---

  if (sin_sum == 0. .and. cos_sum == 0.) then !  all vectors cancalled out, atan2(0,0) is undefined

    circle_mean = missing_sp

  else

    circle_mean = atan2((sin_sum/n), (cos_sum/n))

    circle_mean = circle_mean / d2r

    ! ---

    if (circle_mean < 0.) then

      circle_mean = circle_mean + 360. ! Convert from atan2 to degrees north

    end if

    ! ---

  end if

  ! circle_mean = max(circle_mean, 0.) ! Correct for rounding error

end function circle_mean

! -----------

function circle_stdev(vals)

  !  Reference: (Wikipedia) Directional statistics & wrapped normal distribution; 
  !  https://ncss-wpengine.netdna-ssl.com/wp-content/themes/ncss/pdf/Procedures/NCSS/Circular_Data_Analysis.pdf
  
  use parametersmod, only : i4,sp,missing_sp,d2r => pir_sp
  
  implicit none

  real(sp), dimension(:), intent(in)  :: vals
  real(sp) :: circle_stdev

  integer(i4) :: n
  real(sp) :: r

  real(sp) :: sin_sum
  real(sp) :: cos_sum

  n = size(vals)

  sin_sum = sum(sin(vals * d2r))

  cos_sum = sum(cos(vals * d2r))

  r = sqrt((sin_sum ** 2) + (cos_sum ** 2))

  ! ---

  if (r == 0.) then

    circle_stdev = missing_sp

  else

    r = -2. * log(r / real(n))

    r = max(r, 0.) ! Correct for rounding error

    r = sqrt(r) / d2r

    circle_stdev = r

  end if

end function circle_stdev

! -----------

end module statsmod
