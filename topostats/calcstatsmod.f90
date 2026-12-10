module calcstatsmod

use parametersmod, only : i2,i4,sp,dp

implicit none

public  :: calcstats
private :: median_stdev

integer, parameter :: nclasses_slope  = 14
integer, parameter :: nclasses_aspect =  8
integer, parameter :: nclasses_cti    = 13
integer, parameter :: nclasses_hand   = 11

! ------------------------------------------------

type classbin
  real(sp), dimension(nclasses_slope)  :: slope_bin
  real(sp), dimension(nclasses_aspect) :: aspect_bin
  real(sp), dimension(nclasses_cti)    :: cti_bin
  real(sp), dimension(nclasses_hand)   :: hand_bin
end type classbin

! ------------------------------------------------

type statvals
  real(sp) :: elev_med
  real(sp) :: elev_std
  real(sp) :: slope_med
  real(sp) :: slope_std
  real(sp) :: aspect_med
  real(sp) :: aspect_std
  real(sp) :: cti_med
  real(sp) :: cti_std
  real(sp) :: hand_med
  real(sp) :: hand_std
  real(sp) :: areafrac
  real(sp), dimension(nclasses_slope)  :: classfrac_slope
  real(sp), dimension(nclasses_aspect) :: classfrac_aspect
  real(sp), dimension(nclasses_cti)    :: classfrac_cti
  real(sp), dimension(nclasses_cti)    :: classfrac_hand
end type statvals

! ------------------------------------------------

contains

! -------------------------------------------------------------------------------

subroutine calcstats(area,elev,slope,aspect,cti,hand,llim,stats)

use parametersmod, only : sp,missing => missing_sp

implicit none

real(sp), dimension(:,:), intent(in)  :: area
real(sp), dimension(:,:), intent(in)  :: elev
real(sp), dimension(:,:), intent(in)  :: slope
real(sp), dimension(:,:), intent(in)  :: aspect
real(sp), dimension(:,:), intent(in)  :: cti
real(sp), dimension(:,:), intent(in)  :: hand
type(classbin),           intent(in)  :: llim
type(statvals),           intent(out) :: stats

! --

! logical,  allocatable, dimension(:,:) :: valid
! real(sp), allocatable, dimension(:)   :: blockvect
real(sp), allocatable, dimension(:)   :: areavect

integer :: xlen
integer :: ylen
integer :: nv

real(sp) :: validarea

integer :: i

! -------------------------------------------------------------------------------
! areafrac

stats%areafrac = sum(area,mask=elev /= missing) / sum(area)

! -----------
! median and stdev for elevation, slope, aspect, cti, hand

call median_stdev(elev,stats%elev_med,stats%elev_std)

call median_stdev(slope,stats%slope_med,stats%slope_std)

call median_stdev(aspect,stats%aspect_med,stats%aspect_std,circle=.true.)

call median_stdev(cti,stats%cti_med,stats%cti_std)

call median_stdev(hand,stats%hand_med,stats%hand_std)

! -----------
! area fractions for slope, aspect, cti, and hand

! ---
! slope

if (all(slope == missing)) then
  
  stats%classfrac_slope = missing

else

  validarea = sum(area,mask=slope /= missing)
  
  ! zero slope
  
  stats%classfrac_slope(1) = sum(area,mask=slope == 0.) / validarea
  
  ! all other classes
  
  do i = 2,nclasses_slope-1
    stats%classfrac_slope(i) = sum(area,mask=slope > llim%slope_bin(i) .and. slope <= llim%slope_bin(i+1)) / validarea
  end do
  
  ! top class
  
  i = nclasses_slope
  
  stats%classfrac_slope(i) = sum(area,mask=slope > llim%slope_bin(i)) / validarea
  
  ! correct for rounding error
  
  stats%classfrac_slope = min(max(0.,stats%classfrac_slope),1.)

end if

! ---
! aspect

if (all(aspect == missing)) then

  stats%classfrac_aspect = missing

else

  validarea = sum(area,mask=aspect /= missing)

  ! first aspect class
  
  stats%classfrac_aspect(1) = (sum(area,mask=aspect >= 0. .and. aspect <= llim%aspect_bin(1)) &
                              + sum(area,mask=aspect > llim%aspect_bin(8) .and. aspect <= 360.)) / validarea
  
  ! all other classes
  
  do i = 2,nclasses_aspect
    stats%classfrac_aspect(i) = sum(area,mask=aspect > llim%aspect_bin(i-1) .and. aspect <= llim%aspect_bin(i)) / validarea
  end do
  
  ! correct for rounding error
  
  stats%classfrac_aspect = min(max(0.,stats%classfrac_aspect),360.)

end if

! ---
! cti

if (all(cti == missing)) then

  stats%classfrac_cti = missing

else

  validarea = sum(area,mask=cti /= missing)

  ! first cti class
  
  stats%classfrac_cti(1) = sum(area,mask=cti >= 0. .and. cti <= llim%cti_bin(1)) / validarea
  
  ! all other classes
  
  do i = 2,nclasses_cti-1
    stats%classfrac_cti(i) = sum(area,mask=cti > llim%cti_bin(i-1) .and. cti <= llim%cti_bin(i)) / validarea
  end do
  
  i = nclasses_cti
  
  stats%classfrac_cti(i) = sum(area,mask=cti > llim%cti_bin(i)) / validarea

end if

! ---
! hand

if (all(hand == missing)) then

  stats%classfrac_hand = missing

else

  validarea = sum(area,mask=hand /= missing)

  ! first hand class
  
  stats%classfrac_hand(1) = sum(area,mask=hand >= 0. .and. hand <= llim%hand_bin(1)) / validarea
  
  ! all other classes
  
  do i = 2, nclasses_hand-1
    stats%classfrac_hand(i) = sum(area,mask=hand > llim%hand_bin(i-1) .and. hand <= llim%hand_bin(i)) / validarea
  end do
  
  i = nclasses_hand
  
  stats%classfrac_hand(i) = sum(area,mask=hand > llim%hand_bin(i)) / validarea

end if

end subroutine calcstats

! -------------------------------------------------------------------------------

subroutine median_stdev(ivar,med,std,circle)

use parametersmod, only : sp,missing => missing_sp
use statsmod,      only : median,stdev,circle_mean,circle_stdev

implicit none

! arguments

real(sp), dimension(:,:), intent(in)  :: ivar
real(sp),                 intent(out) :: med
real(sp),                 intent(out) :: std
logical, optional,        intent(in)  :: circle

! local variable

logical :: docircle

! ---

docircle = .false.

if (present(circle)) docircle = circle

if (all(ivar == missing)) then

  med = missing
  std = missing
  
else if (docircle) then

  med = circle_mean(pack(ivar, mask=ivar /= missing))
  std = circle_stdev(pack(ivar,mask=ivar /= missing))

else

  med = median(pack(ivar,mask=ivar /= missing))
  std = stdev(pack(ivar, mask=ivar /= missing))

end if

end subroutine median_stdev

! -------------------------------------------------------------------------------

end module calcstatsmod
