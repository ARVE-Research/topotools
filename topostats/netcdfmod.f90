module netcdfmod

implicit none

public :: handle_err
public :: genoutfile

integer :: ncstat

contains

! -------------------------------------------------------------------------------------------------

subroutine handle_err(ncstat)

use netcdf

implicit none

!Internal subroutine - checks error status after each netcdf call,
!prints out text message each time an error code is returned. 

integer, intent (in) :: ncstat
    
if(ncstat /= nf90_noerr) then 
  write(0,*)trim(nf90_strerror(ncstat))
  stop
end if

end subroutine handle_err

! -------------------------------------------------------------------------------------------------

subroutine genoutfile(jobfile,outfile,id,llim,chunks,ofid)

use parametersmod, only : i4,sp,dp,missing_sp,missing_i2
use netcdf
use typesizes
use coordsmod,     only : index
use calcstatsmod,  only : classbin

implicit none

! arguments

character(*),               intent(in)  :: jobfile
character(*),               intent(in)  :: outfile
type(index),                intent(in)  :: id
type(classbin),             intent(in)  :: llim
integer,      dimension(:), intent(in)  :: chunks
integer,                    intent(out) :: ofid

! local variables

integer(i4) :: dimid
integer(i4) :: varid

! real(dp), allocatable, dimension(:) :: lon
! real(dp), allocatable, dimension(:) :: lat

real(dp), dimension(2) :: xrange
real(dp), dimension(2) :: yrange

integer :: nclass_slope
integer :: nclass_aspect
integer :: nclass_cti
integer :: nclass_hand

character(8)  :: today
character(10) :: now

integer(i4), allocatable, dimension(:) :: dimids
integer(i4),              dimension(3) :: dims

integer, parameter :: ndims = 6

real(sp) :: scale_factor
real(sp) :: add_offset

! ---

nclass_slope  = size(llim%slope_bin)
nclass_aspect = size(llim%aspect_bin)
nclass_cti    = size(llim%cti_bin)
nclass_hand    = size(llim%hand_bin)

xrange = [id%minlon,id%maxlon]
yrange = [id%minlat,id%maxlat]

! -------------------------------------------------------------------------------------------------
! global attributes

! write(0,'(a,a)')'creating output file: ',trim(outfile)
! write(0,*)'create',id%countx,id%county

ncstat = nf90_create(outfile,nf90_hdf5,ofid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'title','topographic statistics')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

call date_and_time(today,now)

ncstat = nf90_put_att(ofid,nf90_global,'created',today//' '//now(1:4))
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'Conventions','CF 1.11')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'node_offset',1)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,nf90_global,'source_files',trim(jobfile))
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! write(0,*)'added global atts'

! -------------------------------------------------------------------------------------------------
! dimensions and coordinate variables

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
! slope classes

ncstat = nf90_def_dim(ofid,'slopeclass',nclass_slope,dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

dimids(3) = dimid

ncstat = nf90_def_var(ofid,'slopeclass',nf90_float,dimid,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','lower limit of slope class threshold')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','rad')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! aspect classes

ncstat = nf90_def_dim(ofid,'aspectclass',nclass_aspect,dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

dimids(4) = dimid

ncstat = nf90_def_var(ofid,'aspectclass',nf90_float,dimid,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','lower limit of aspect class threshold')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','degrees_north')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! cti classes

ncstat = nf90_def_dim(ofid,'cticlass',nclass_cti,dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

dimids(5) = dimid

ncstat = nf90_def_var(ofid,'cticlass',nf90_float,dimid,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','lower limit of cti class threshold')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','index')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ----
! hand classes

ncstat = nf90_def_dim(ofid,'handclass',nclass_hand,dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

dimids(6) = dimid

ncstat = nf90_def_var(ofid,'handclass',nf90_float,dimid,varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','lower limit of hand class threshold')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','m')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! -------------------------------------------------------------------------------------------------
! regular variables

! ice-free land fraction (lon,lat)

scale_factor = 2.e-5
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'landf',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','ice-free land fraction')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','fraction')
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
! elevation (lon,lat)

scale_factor = 0.3
add_offset   = 0.

ncstat = nf90_def_var(ofid,'elev',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','median elevation above mean sea level')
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
! slope (lon,lat)

scale_factor = 0.0001
add_offset   = 0.

ncstat = nf90_def_var(ofid,'slope',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','median terrain slope')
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

ncstat = nf90_put_att(ofid,varid,'long_name','median terrain aspect; flat ground set to missing')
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

ncstat = nf90_put_att(ofid,varid,'long_name','median topographic wetness index (CTI)')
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

ncstat = nf90_put_att(ofid,varid,'long_name','median height above nearest drainage (HAND)')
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
! standard deviation of elevation (lon,lat)

scale_factor = 0.1
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'elev_stdev',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','standard deviation of elevation')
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
! standard deviation of slope (lon,lat)

scale_factor = 0.0001
add_offset   = 0.

ncstat = nf90_def_var(ofid,'slope_stdev',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','standard deviation of terrain slope')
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
! standard deviation of aspect (lon,lat)

scale_factor = 0.01
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'aspect_stdev',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','standard deviation of terrain aspect')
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
! standard deviation of cti (lon,lat)

scale_factor = 0.0005
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'cti_stdev',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','standard deviation of topographic wetness index (CTI)')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','index')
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
! standard deviation of HAND (lon,lat)

scale_factor = 0.1
add_offset   = scale_factor * 32767. 

ncstat = nf90_def_var(ofid,'hand_stdev',nf90_short,dimids(1:2),varid,chunksizes=chunks(1:2),deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','standard deviation of height above nearest drainage (HAND)')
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
! slope class fraction (lon,lat,slopeclass)

scale_factor = 2.e-5
add_offset   = scale_factor * 32767. 

dims = [dimids(1), dimids(2), dimids(3)]

ncstat = nf90_def_var(ofid,'slope_classfrac',nf90_short,dims,varid,chunksizes=chunks,deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','fraction of the gridcell in each slope class')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','fraction')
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
! aspect class fraction (lon,lat,aspectclass)

scale_factor = 2.e-5
add_offset   = scale_factor * 32767. 

dims = [dimids(1), dimids(2), dimids(4)]

ncstat = nf90_def_var(ofid,'aspect_classfrac',nf90_short,dims,varid,chunksizes=chunks,deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','fraction of the gridcell in each aspect class')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','fraction')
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
! cti class fraction (lon,lat,cticlass)

scale_factor = 2.e-5
add_offset   = scale_factor * 32767. 

dims = [dimids(1), dimids(2), dimids(5)]

ncstat = nf90_def_var(ofid,'cti_classfrac',nf90_short,dims,varid,chunksizes=chunks,deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','fraction of the gridcell in each topographic wetness index class')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','fraction')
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
! HAND class fraction (lon,lat,handclass)

scale_factor = 2.e-5
add_offset   = scale_factor * 32767. 

dims = [dimids(1), dimids(2), dimids(6)]

ncstat = nf90_def_var(ofid,'hand_classfrac',nf90_short,dims,varid,chunksizes=chunks,deflate_level=1,shuffle=.true.)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'long_name','fraction of the gridcell in each height above nearest drainage (HAND) class')
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_att(ofid,varid,'units','fraction')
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

end module netcdfmod
