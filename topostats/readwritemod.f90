module readwritemod

implicit none

public :: putlonlat
public :: readvar
public :: writevar2d
public :: writevar3d

interface writevar
  module procedure writevar2d,writevar3d
end interface writevar

contains

! -------------------------------------------------------------------------------------------------

subroutine putlonlat(ofid,id_olon,id_olat,lon,lat,srtx,srty)

use parametersmod, only : i4,sp,dp
use netcdf
use typesizes
use netcdfmod,     only : ncstat,handle_err

implicit none

integer, intent(in) :: ofid
integer, intent(in) :: id_olon
integer, intent(in) :: id_olat
real(dp), dimension(:), intent(in) :: lon
real(dp), dimension(:), intent(in) :: lat
integer, intent(in) :: srtx
integer, intent(in) :: srty

! ---

ncstat = nf90_put_var(ofid,id_olon,lon,start=[srtx])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,id_olat,lat,start=[srty])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

end subroutine putlonlat

! -------------------------------------------------------------------------------------------------

subroutine readvar(ifid,varname,pos,ovar)

use parametersmod, only : i2,sp,missing_sp
use netcdf
use netcdfmod,     only : ncstat,handle_err

implicit none

! arguments

integer,                  intent(in)  :: ifid
character(*),             intent(in)  :: varname
integer,  dimension(2),   intent(in)  :: pos
real(sp), dimension(:,:), intent(out) :: ovar

! local variables

integer(i2), allocatable, dimension(:,:) :: ivar

integer  :: missing_i2
real(sp) :: scale_factor
real(sp) :: add_offset

integer :: varid

integer :: xlen
integer :: ylen

integer :: vartype

! --------

ncstat = nf90_inq_varid(ifid,varname,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inquire_variable(ifid,varid,xtype=vartype)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

if (vartype == nf90_float) then

  ncstat = nf90_get_var(ifid,varid,ovar,start=pos)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)

else if (vartype == nf90_short) then

  xlen = size(ovar,dim=1)
  ylen = size(ovar,dim=2)
  
  allocate(ivar(xlen,ylen))

  ncstat = nf90_get_att(ifid,varid,'missing_value',missing_i2)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ncstat = nf90_get_att(ifid,varid,'scale_factor',scale_factor)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ncstat = nf90_get_att(ifid,varid,'add_offset',add_offset)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ncstat = nf90_get_var(ifid,varid,ivar,start=pos)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  where (ivar /= missing_i2) 
    ovar = real(ivar) * scale_factor + add_offset
  elsewhere
    ovar = missing_sp
  end where

else

  write(0,*)'error: can only read data types nf90_float or nf90_short'
  stop

end if

end subroutine readvar

! -------------------------------------------------------------------------------------------------

subroutine writevar2d(ofid,varname,ivar,pos)

use parametersmod, only : i2,i4,sp,missing_sp,missing_i2
use netcdf
use netcdfmod,     only : ncstat,handle_err

implicit none

! arguments

integer,                  intent(in) :: ofid
character(*),             intent(in) :: varname
real(sp), dimension(:,:), intent(in) :: ivar
integer,  dimension(2),   intent(in) :: pos

! local variables

integer(i2), allocatable, dimension(:,:) :: ovar

real(sp) :: scale_factor
real(sp) :: add_offset

integer(i4), dimension(2) :: valid_range
real(sp),    dimension(2) :: input_range
real(sp),    dimension(2) :: actual_range

integer :: varid

integer :: xlen
integer :: ylen

integer :: vartype

! --------

ncstat = nf90_inq_varid(ofid,varname,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inquire_variable(ofid,varid,xtype=vartype)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

if (vartype == nf90_float) then

  ncstat = nf90_put_var(ofid,varid,ivar,start=pos)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)

else if (vartype == nf90_short) then

  ncstat = nf90_get_att(ofid,varid,'scale_factor',scale_factor)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ncstat = nf90_get_att(ofid,varid,'add_offset',add_offset)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ncstat = nf90_get_att(ofid,varid,'actual_range',actual_range)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ! ---
  
  if (any(ivar /= missing_sp))  then
  
    input_range(1) = minval(ivar,mask=ivar /= missing_sp)
    input_range(2) = maxval(ivar,mask=ivar /= missing_sp)
    
    valid_range = nint((input_range - add_offset) / scale_factor)
    
    if (valid_range(1) < -32767 .or. valid_range(2) > 32767) then
      write(0,*)'error: input range exceeds valid range for ',trim(varname)
      write(0,*)input_range
      write(0,*)valid_range
      stop
    end if  
  
  end if

  ! ---
  
  xlen = size(ivar,dim=1)
  ylen = size(ivar,dim=2)
  
  allocate(ovar(xlen,ylen))
  
  where (ivar /= missing_sp)
    ovar = nint((ivar - add_offset) / scale_factor,i2)
  elsewhere
    ovar = missing_i2
  end where
  
  actual_range(1) = min(actual_range(1),minval(ivar,mask=ivar /= missing_sp))
  actual_range(2) = max(actual_range(2),maxval(ivar,mask=ivar /= missing_sp))

!   actual_range(1) = min(actual_range(1),minval(ovar * scale_factor + add_offset,mask=ovar /= missing_i2))
!   actual_range(2) = max(actual_range(2),maxval(ovar * scale_factor + add_offset,mask=ovar /= missing_i2))
  
  ! ---
  
  ncstat = nf90_put_var(ofid,varid,ovar,start=pos)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)
  
  ncstat = nf90_put_att(ofid,varid,'actual_range',actual_range)
  if (ncstat/=nf90_noerr) call handle_err(ncstat)

else 

  write(0,*)'error: can only write data types nf90_float or nf90_short'
  stop

end if

end subroutine writevar2d

! -------------------------------------------------------------------------------------------------

subroutine writevar3d(ofid,varname,ivar,pos)

use parametersmod, only : i2,i4,sp,missing_sp,missing_i2
use netcdf
use netcdfmod,     only : ncstat,handle_err

implicit none

! arguments

integer,                    intent(in) :: ofid
character(*),               intent(in) :: varname
real(sp), dimension(:,:,:), intent(in) :: ivar
integer,  dimension(3),     intent(in) :: pos

! local variables

integer(i2), allocatable, dimension(:,:,:) :: ovar

real(sp) :: scale_factor
real(sp) :: add_offset

integer(i4), dimension(2) :: valid_range
real(sp),    dimension(2) :: input_range
real(sp),    dimension(2) :: actual_range

integer :: varid

integer :: xlen
integer :: ylen
integer :: zlen

! --------

ncstat = nf90_inq_varid(ofid,varname,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(ofid,varid,'actual_range',actual_range)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ---

if (any(ivar /= missing_sp))  then

  input_range(1) = minval(ivar,mask=ivar /= missing_sp)
  input_range(2) = maxval(ivar,mask=ivar /= missing_sp)
  
  valid_range = nint((input_range - add_offset) / scale_factor)
  
  if (valid_range(1) < -32767 .or. valid_range(2) > 32767) then
    write(0,*)'error: input range exceeds valid range for ',trim(varname)
    write(0,*)input_range
    write(0,*)valid_range
    stop
  end if  

end if

! ---

xlen = size(ivar,dim=1)
ylen = size(ivar,dim=2)
zlen = size(ivar,dim=3)

allocate(ovar(xlen,ylen,zlen))

where (ivar /= missing_sp)
  ovar = nint((ivar - add_offset) / scale_factor,i2)
elsewhere
  ovar = missing_i2
end where

actual_range(1) = min(actual_range(1),minval(ivar,mask=ivar /= missing_sp))
actual_range(2) = max(actual_range(2),maxval(ivar,mask=ivar /= missing_sp))

! actual_range(1) = min(actual_range(1),minval(ovar * scale_factor + add_offset,mask=ovar /= missing_i2))
! actual_range(2) = max(actual_range(2),maxval(ovar * scale_factor + add_offset,mask=ovar /= missing_i2))

! ---

ncstat = nf90_put_var(ofid,varid,ovar,start=pos)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',actual_range)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

end subroutine writevar3d

! -------------------------------------------------------------------------------------------------

subroutine fixrange(ofid,varname,llim,ulim)

use parametersmod, only : sp
use netcdf
use netcdfmod,     only : ncstat,handle_err

implicit none

integer,            intent(in) :: ofid
character(*),       intent(in) :: varname
real(sp), optional, intent(in) :: llim
real(sp), optional, intent(in) :: ulim

integer :: varid
real(sp), dimension(2) :: actual_range

! ---

ncstat = nf90_inq_varid(ofid,varname,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(ofid,varid,'actual_range',actual_range)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

if (present(llim)) actual_range(1) = max(llim,actual_range(1))

if (present(ulim)) actual_range(2) = min(ulim,actual_range(2))

ncstat = nf90_put_att(ofid,varid,'actual_range',actual_range)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

end subroutine fixrange

! -------------------------------------------------------------------------------------------------

end module readwritemod
