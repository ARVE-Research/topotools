program topostats

! compile with Makefile
! ./topostats jobfile.namelist 100/120/10/30 60 30 test.nc

use parametersmod, only : i1,i2,i4,sp,dp,missing_sp,pi => pi_sp
use netcdfmod,     only : ncstat,handle_err,genoutfile
use netcdf
use coordsmod,     only : index,parsecoords
use statsmod,      only : median,stdev
use utilitiesmod,  only : iminloc,cellarea,overprint
use calcstatsmod,  only : nclasses_slope,nclasses_aspect,nclasses_cti,nclasses_hand,classbin,statvals,calcstats !,calcstats_aspect
use calcfracmod,   only : calcfrac
use readwritemod,  only : readvar,writevar,fixrange

implicit none

character(100) :: jobfile
character(200) :: demfile
character(200) :: slopefile
character(100) :: outfile

integer :: sfid
integer :: dfid
integer :: ofid

integer :: dimid
integer :: varid
integer :: xvarid
integer :: yvarid

integer :: xpos_out
integer :: ypos_out

integer :: ompchunk = 8

integer, parameter :: maxchunklen = 2896

real(dp), allocatable, dimension(:)   :: lon
real(dp), allocatable, dimension(:)   :: lat

real(dp), allocatable, dimension(:)   :: lon_out
real(dp), allocatable, dimension(:)   :: lat_out

real(sp), allocatable, dimension(:,:) :: area

real(sp), allocatable, dimension(:,:) :: elev_in
real(sp), allocatable, dimension(:,:) :: slope_in
real(sp), allocatable, dimension(:,:) :: aspect_in
real(sp), allocatable, dimension(:,:) :: cti_in
real(sp), allocatable, dimension(:,:) :: hand_in

real(sp), allocatable, dimension(:,:,:) :: var3d

! real(sp), allocatable, dimension(:,:,:) :: classfrac_slope
! real(sp), allocatable, dimension(:,:,:) :: classfrac_aspect
! real(sp), allocatable, dimension(:,:,:) :: classfrac_cti
! real(sp), allocatable, dimension(:,:,:) :: classfrac_hand

real(dp), dimension(2) :: hpx

integer, parameter :: pixchunkmaxf = 10 ! max number of input chunks to read at once (along one side)
integer :: pixchunkmax

integer, dimension(2) :: pixpix
! integer, dimension(2) :: pixchunk

integer :: a,b
integer :: i,j
integer :: x,y
! integer :: g,h
integer :: m,n
integer :: xlen
integer :: ylen
integer :: p,q,r,s
integer :: k

type(classbin) :: llim
type(statvals), allocatable, dimension(:,:) :: stats

integer, dimension(2) :: sblock_in
integer, dimension(2) :: nblock_out  ! number of output block
integer, dimension(2) :: sblock_out  ! size of the output block

integer, dimension(3) :: schunk_out  ! size of the output chunk for netcdf
integer, dimension(3) :: nchunk_out  ! number of chunks in the output file

real(sp), dimension(2) :: resratio

integer :: xoffset
integer :: yoffset

integer :: startx
integer :: starty

character(80) :: coordstring

type(index) :: in
type(index) :: out

! resolutions in seconds

real(dp) :: xres_in
real(dp) :: yres_in
real(dp) :: xres_out
real(dp) :: yres_out

real(dp), dimension(2) :: lonrange
real(dp), dimension(2) :: latrange

character(80) :: status_line

character(10) :: outres

integer, dimension(2) :: nblkchk

namelist  / joboptions /  demfile,slopefile

! -------------------------------------------------------------------------------------
! set up the bounds for the variable bin classes

call calcfrac(llim)

! --------

call getarg(1,jobfile)
call getarg(2,coordstring)
call getarg(3,outres)         ! output file resolution in arc seconds
call getarg(4,outfile)

open(10,file=jobfile,status='old')
read(10,nml=joboptions)
close(10)

! parse the coordinate string

call parsecoords(coordstring,in)

! parse the output resolution

read(outres,*)xres_out

yres_out = xres_out

! ---
! open input files

ncstat = nf90_open(demfile,nf90_nowrite,dfid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_open(slopefile,nf90_nowrite,sfid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ---
! get dimension sizes and input resolution

ncstat = nf90_inq_dimid(sfid,'lon',dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inquire_dimension(sfid,dimid,len=xlen)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_dimid(sfid,'lat',dimid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inquire_dimension(sfid,dimid,len=ylen)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ---

ncstat = nf90_inq_varid(sfid,'lon',xvarid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(sfid,xvarid,'actual_range',lonrange)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_varid(sfid,'lat',yvarid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_att(sfid,yvarid,'actual_range',latrange)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

xres_in = 3600. * (lonrange(2) - lonrange(1)) / real(xlen)  ! units arc seconds
yres_in = 3600. * (latrange(2) - latrange(1)) / real(ylen)

! ---
! get indices then repurpose lon and lat

allocate(lon(xlen))
allocate(lat(ylen))

ncstat = nf90_get_var(sfid,xvarid,lon)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_get_var(sfid,yvarid,lat)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

in%startx = iminloc(abs(in%minlon - lon))  ! start-x
in%starty = iminloc(abs(in%minlat - lat))  ! start-y

in%endx = iminloc(abs(in%maxlon - lon))    ! end-x
in%endy = iminloc(abs(in%maxlat - lat))    ! end-y

! adjust the nodes to select if the nearest node automatically selected is outside the area of interest

if (lon(in%startx) < in%minlon) in%startx = in%startx + 1
if (lon(in%endx)   > in%maxlon) in%endx   = in%endx   - 1

if (lat(in%starty) < in%minlat) in%starty = in%starty + 1
if (lat(in%endy)   > in%maxlat) in%endy   = in%endy   - 1

in%countx = 1 + in%endx - in%startx  ! add one to include the start and end points
in%county = 1 + in%endy - in%starty

deallocate(lon)
deallocate(lat)

! ---
! get the input file chunksizes

ncstat = nf90_inq_varid(sfid,'elev',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inquire_variable(sfid,varid,chunksizes=sblock_in)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! maximum number of input pixels in one output chunk (along one dimension)
! should be even multiple of the input file chunk size

pixchunkmax = sblock_in(1) * pixchunkmaxf

resratio(1) = xres_in / xres_out
resratio(2) = yres_in / yres_out

pixpix = 1. / resratio

out%minlon = in%minlon
out%maxlon = in%maxlon
out%minlat = in%minlat
out%maxlat = in%maxlat

out%countx = in%countx * resratio(1)
out%county = in%county * resratio(2)

! limit the block size for the input data to a maximum of 12,000 x 12,000 input pixels (about 1Gb)

sblock_in(1) = min(in%countx,pixchunkmax)
sblock_in(2) = min(in%county,pixchunkmax)

! the output chunk size will be set to the input block size

sblock_out(1:2) = sblock_in * resratio
! sblock_out(3)   = 1

nblock_out(1) = out%countx / sblock_out(1)
nblock_out(2) = out%county / sblock_out(2)

! ---

write(0,*)'total input pixels:     ',in%countx,in%county
write(0,*)'total output pixels:    ',out%countx,out%county
write(0,*)'input read block size:  ',sblock_in
write(0,*)'output block size:      ',sblock_out
write(0,*)'input pixels per opixel:',pixpix
write(0,*)'pixchunkmax:            ',pixchunkmax
write(0,*)'number of output blocks:',nblock_out

if (out%countx > maxchunklen) then
  schunk_out(1) = out%countx / (1 + out%countx / maxchunklen)
else
  schunk_out(1) = out%countx
end if

if (out%county > maxchunklen) then
  schunk_out(2) = out%county / (1 + out%county / maxchunklen)
else
  schunk_out(2) = out%county
end if

schunk_out(3) = 1

nchunk_out(1) = out%countx / schunk_out(1)
nchunk_out(2) = out%county / schunk_out(2)
nchunk_out(3) = nclasses_slope

write(0,*)'output chunk size:      ',schunk_out
write(0,*)'num output chunks:      ',nchunk_out

! number of output blocks per output chunk

nblkchk = schunk_out(1:2) / sblock_out

write(0,*)'num outblocks per chunk:',nblkchk

! ---
! generate output file

call genoutfile(jobfile,outfile,out,llim,schunk_out,ofid)

! ---
! allocate working storage

allocate(lat(sblock_in(2)))
allocate(area(sblock_in(1),sblock_in(2)))
allocate(elev_in(sblock_in(1),sblock_in(2)))
allocate(slope_in(sblock_in(1),sblock_in(2)))
allocate(aspect_in(sblock_in(1),sblock_in(2)))
allocate(cti_in(sblock_in(1),sblock_in(2)))
allocate(hand_in(sblock_in(1),sblock_in(2)))

allocate(stats(sblock_out(1),sblock_out(2)))

allocate(var3d(sblock_out(1),sblock_out(2),14))

! allocate(classfrac_slope(sblock_out(1),sblock_out(2),nclasses_slope))
! allocate(classfrac_aspect(sblock_out(1),sblock_out(2),nclasses_aspect))
! allocate(classfrac_cti(sblock_out(1),sblock_out(2),nclasses_cti))
! allocate(classfrac_hand(sblock_out(1),sblock_out(2),nclasses_hand))

! ---
! calculate median elevation and slope and standard deviations

do y = 1,nblock_out(2)

  yoffset = (y-1) * sblock_out(2) * pixpix(2)

  do x = 1,nblock_out(1)

    write(status_line,'(a,i0,a,i0)')' working on row: ',y,' col: ',x
    call overprint(trim(status_line))

!     write(*,'(a,i5,a,i5)')' working on row: ',y,' col: ',x

    xoffset = (x-1) * sblock_out(1) * pixpix(1)

    ! output grid offset

    b = 1 + (y-1) * sblock_out(2)
    a = 1 + (x-1) * sblock_out(1)

    ! set output structure to default values

    stats%elev_med   = missing_sp
    stats%elev_std   = missing_sp
    stats%slope_med  = missing_sp
    stats%slope_std  = missing_sp
    stats%aspect_med = missing_sp
    stats%aspect_std = missing_sp
    stats%cti_med    = missing_sp
    stats%cti_std    = missing_sp
    stats%hand_med   = missing_sp
    stats%hand_std   = missing_sp
    stats%landf   = missing_sp

    do k = 1,nclasses_slope
      stats%classfrac_slope(k) = missing_sp
    end do

    do k = 1,nclasses_aspect
      stats%classfrac_aspect(k) = missing_sp
    end do

    do k = 1,nclasses_cti
      stats%classfrac_cti(k) = missing_sp
    end do

    do k = 1,nclasses_hand
      stats%classfrac_hand(k) = missing_sp
    end do

    ! ---

    startx = in%startx + xoffset
    starty = in%starty + yoffset

    ! ---
    ! read block of input data

    ncstat = nf90_get_var(sfid,yvarid,lat,start=[starty])
    if (ncstat/=nf90_noerr) call handle_err(ncstat)

    call readvar(sfid,'elev',[startx,starty],elev_in)

    call readvar(sfid,'slope',[startx,starty],slope_in)

    call readvar(sfid,'aspect',[startx,starty],aspect_in)

    call readvar(sfid,'cti',[startx,starty],cti_in)

    call readvar(dfid,'hand',[startx,starty],hand_in)

    ! ---

!     write(0,*)'nclasses_slope',size(slope_in)

    if (all(elev_in == missing_sp)) cycle

    ! calculate input cell area

    do k = 1,sblock_in(2)
      area(:,k) = cellarea(lat(k),[xres_in,yres_in])
    end do

    ! ---
    ! calculate stats for each output pixel in this input block

    ompchunk = min(1,sblock_out(2))

    ! $OMP PARALLEL DEFAULT(SHARED) PRIVATE(m,n,p,q,r,s,xpos_out,ypos_out)
    ! $OMP DO SCHEDULE(DYNAMIC,ompchunk)

    do n = 1,sblock_out(2)

      ! print *, omp_get_thread_num(), 'sblock_out:', n, sblock_out, ompchunk

      do m = 1,sblock_out(1)

        p = 1 + pixpix(1) * (m-1)
        q = p + pixpix(1) - 1
        r = 1 + pixpix(2) * (n-1)
        s = r + pixpix(2) - 1

        if (all(elev_in(p:q,r:s) == missing_sp)) cycle

        call calcstats(area(p:q,r:s),elev_in(p:q,r:s),slope_in(p:q,r:s),aspect_in(p:q,r:s),cti_in(p:q,r:s),hand_in(p:q,r:s),llim,stats(m,n))
        
      end do
    end do

    ! $OMP END DO NOWAIT
    ! $OMP END PARALLEL

    ! ---
    ! write the output chunk

    call writevar(ofid,'landf',stats%landf,[a,b])

    call writevar(ofid,'elev',stats%elev_med,[a,b])
    call writevar(ofid,'elev_stdev',stats%elev_std,[a,b])

    call writevar(ofid,'slope',stats%slope_med,[a,b])
    call writevar(ofid,'slope_stdev',stats%slope_std,[a,b])

    call writevar(ofid,'aspect',stats%aspect_med,[a,b])
    call writevar(ofid,'aspect_stdev',stats%aspect_std,[a,b])

    call writevar(ofid,'cti',stats%cti_med,[a,b])
    call writevar(ofid,'cti_stdev',stats%cti_std,[a,b])

    call writevar(ofid,'hand',stats%hand_med,[a,b])
    call writevar(ofid,'hand_stdev',stats%hand_std,[a,b])

    do k = 1, nclasses_slope
      var3d(:,:,k) = stats%classfrac_slope(k)
    end do
    
    call writevar(ofid,'slope_classfrac',var3d(:,:,1:nclasses_slope),[a,b,1])

    do k = 1, nclasses_aspect
      var3d(:,:,k) = stats%classfrac_aspect(k)
    end do

    call writevar(ofid,'aspect_classfrac',var3d(:,:,1:nclasses_aspect),[a,b,1])

    do k = 1, nclasses_cti
      var3d(:,:,k) = stats%classfrac_cti(k)
    end do

    call writevar(ofid,'cti_classfrac',var3d(:,:,1:nclasses_cti),[a,b,1])

    do k = 1, nclasses_hand
      var3d(:,:,k) = stats%classfrac_hand(k)
    end do

    call writevar(ofid,'hand_classfrac',var3d(:,:,1:nclasses_hand),[a,b,1])

  end do    ! output chunks
end do

write(0,*)

! write the output longitude and latitude and slope classes

allocate(lon_out(out%countx))
allocate(lat_out(out%county))

xres_out = xres_out / 3600.  ! convert to degrees from seconds
yres_out = yres_out / 3600.

hpx = [0.5 * xres_out, 0.5 * yres_out]

lon_out = [(out%minlon + real(i-1) * xres_out + hpx(1),i=1,out%countx)]
lat_out = [(out%minlat + real(i-1) * yres_out + hpx(2),i=1,out%county)]

ncstat = nf90_inq_varid(ofid,'lon',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,varid,lon_out)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_varid(ofid,'lat',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,varid,lat_out)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_varid(ofid,'slopeclass',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,varid,llim%slope_bin)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_varid(ofid,'aspectclass',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,varid,llim%aspect_bin)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_varid(ofid,'cticlass',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,varid,llim%cti_bin)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_inq_varid(ofid,'handclass',varid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_put_var(ofid,varid,llim%hand_bin)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

! ---

call fixrange(ofid,'landf',llim = 0.,ulim = 1.)
call fixrange(ofid,'elev_stdev',llim = 0.)
call fixrange(ofid,'slope',llim = 0.,ulim = pi/2.)
call fixrange(ofid,'slope_stdev',llim = 0.,ulim = pi/2.)
call fixrange(ofid,'aspect',llim = 0.,ulim = 360.)
call fixrange(ofid,'aspect_stdev',llim = 0.,ulim = 360.)
call fixrange(ofid,'cti',llim = 0.)
call fixrange(ofid,'cti_stdev',llim = 0.)
call fixrange(ofid,'hand',llim = 0.)
call fixrange(ofid,'hand_stdev',llim = 0.)
call fixrange(ofid,'slope_classfrac',llim = 0.,ulim = 1.)
call fixrange(ofid,'aspect_classfrac',llim = 0.,ulim = 1.)
call fixrange(ofid,'cti_classfrac',llim = 0.,ulim = 1.)
call fixrange(ofid,'hand_classfrac',llim = 0.,ulim = 1.)

! ---
! close

write(0,*)'finished!'

ncstat = nf90_close(sfid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_close(dfid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

ncstat = nf90_close(ofid)
if (ncstat/=nf90_noerr) call handle_err(ncstat)

end program topostats
