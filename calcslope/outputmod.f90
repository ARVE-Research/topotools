module outputmod

use parametersmod, only : i2,i4,sp

implicit none

public :: genoutfile
public :: putlonlat

contains

! -------------------------------------------------------------------------------------------------

subroutine genoutfile(outfile,id,chunks,ofid)

use parametersmod, only : i4,sp,dp
use netcdf
use typesizes
use netcdfmod,     only : ncstat,handle_err
use coordsmod,     only : index

implicit none

! arguments

character(*), intent(in)  :: outfile
type(index),  intent(in)  :: id
integer, dimension(:), intent(in) :: chunks
integer,      intent(out) :: ofid

! parameters

real(sp),    parameter :: missing  =  -9999.
integer(i2), parameter :: missing_i2 = -32768

!local variables

integer(i4) :: dimid
integer(i4) :: varid

!real(dp), allocatable, dimension(:) :: lon
!real(dp), allocatable, dimension(:) :: lat

real(dp), dimension(2) :: xrange
real(dp), dimension(2) :: yrange

!integer :: i

character(8)  :: today
character(10) :: now

integer(i4), allocatable, dimension(:) :: dimids

integer, parameter :: ndims = 2

real(sp) :: scale_factor
real(sp) :: add_offset

! ---

xrange = [id%minlon,id%maxlon]
yrange = [id%minlat,id%maxlat]

! ---

!write(0,'(a,a)')'creating output file: ',trim(outfile)

!write(0,*)'create',id%countx,id%county

ncstat = nf90_create(outfile,nf90_hdf5,ofid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'title','DEM slope file')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

call date_and_time(today,now)

ncstat = nf90_put_att(ofid,nf90_global,'created',today//' '//now(1:4))
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'Conventions','CF-1.11')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'node_offset',1)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

!write(0,*)'added global atts'

! -----------
!dimensions

allocate(dimids(ndims))

! ----
! lon

ncstat = nf90_def_dim(ofid,'lon',id%countx,dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

dimids(1) = dimid

ncstat = nf90_def_var(ofid,'lon',nf90_double,dimid,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','longitude')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','degrees_east')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',xrange)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! lat

ncstat = nf90_def_dim(ofid,'lat',id%county,dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

dimids(2) = dimid

ncstat = nf90_def_var(ofid,'lat',nf90_double,dimid,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','latitude')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','degrees_north')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',yrange)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! dem (lon,lat)

ncstat = nf90_def_var(ofid,'elev',nf90_float,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','elevation above mean sea level')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','m')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! slope (lon,lat)

scale_factor = 0.0001
add_offset   = 0.

ncstat = nf90_def_var(ofid,'slope',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','terrain slope')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','rad')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! aspect (lon,lat)

scale_factor = 0.01
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'aspect',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','terrain aspect; flat ground set to missing')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','degrees_north')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! topographic wetness index CTI (lon,lat)

scale_factor = 0.0005
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'cti',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','topographic wetness index (CTI)')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','index')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'method','using GA2 algorithm from Marthews et al., HESS, 2015')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! height above nearest drainage HAND (lon,lat)

scale_factor = 0.1
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'hand',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','height above nearest drainage')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','m')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! profile curvature (lon,lat)

scale_factor = 0.001
add_offset   = 0. 

ncstat = nf90_def_var(ofid,'profc',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','profile curvature')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','100 rad m-1')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! tangential curvature (lon,lat)

scale_factor = 0.001
add_offset   = 0. 

ncstat = nf90_def_var(ofid,'tangc',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','tangential curvature')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','100 rad m-1')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! plan curvature (lon,lat)

scale_factor = 0.001
add_offset   = 0. 

ncstat = nf90_def_var(ofid,'planc',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','plan curvature')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','100 rad m-1')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'scale_factor',scale_factor)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'add_offset',add_offset)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'missing_value',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'_FillValue',missing_i2)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',[9999.,-9999.])
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----

ncstat = nf90_enddef(ofid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

end subroutine genoutfile

! -------------------------------------------------------------------------------------------------

subroutine putlonlat(ofid,id_olon,id_olat,lon,lat,srtx,srty)

use parametersmod, only : i4,sp,dp
use netcdf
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

subroutine writevar(ofid,varname,ivar,pos)

use parametersmod, only : i2,i4,sp,missing_sp
use netcdf
use netcdfmod,     only : ncstat,handle_err

implicit none

! arguments

integer,                  intent(in) :: ofid
character(*),             intent(in) :: varname
real(sp), dimension(:,:), intent(in) :: ivar
integer,  dimension(2),   intent(in) :: pos

! parameters

! local variables

integer(i2), allocatable, dimension(:,:) :: ovar

integer(i2) :: missing_i2

real(sp) :: scale_factor
real(sp) :: add_offset

integer(i4), dimension(2) :: valid_range
real(sp),    dimension(2) :: input_range
real(sp),    dimension(2) :: actual_range

integer :: varid

integer :: xlen
integer :: ylen

! --------

ncstat = nf90_inq_varid(ofid,varname,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(ofid,varid,'missing_value',missing_i2)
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

allocate(ovar(xlen,ylen))

where (ivar /= missing_sp)
  ovar = nint((ivar - add_offset) / scale_factor,i2)
elsewhere
  ovar = missing_i2
end where

actual_range(1) = min(actual_range(1),minval(real(ovar) * scale_factor + add_offset,mask=ovar /= missing_i2))
actual_range(2) = max(actual_range(2),maxval(real(ovar) * scale_factor + add_offset,mask=ovar /= missing_i2))

! ---

ncstat = nf90_put_var(ofid,varid,ovar,start=pos)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'actual_range',actual_range)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

end subroutine writevar

! -------------------------------------------------------------------------------------------------

end module outputmod
