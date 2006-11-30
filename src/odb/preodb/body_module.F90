MODULE body_module

USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

public
save

INTEGER(KIND=JPIM), parameter :: mdi = 2147483647

type in_attr_t
  INTEGER(KIND=JPIM) :: andate, antime

  INTEGER(KIND=JPIM) :: lat, lon, seqno, modoro

  INTEGER(KIND=JPIM) :: varno, obsvalue, biascorr
  INTEGER(KIND=JPIM) :: fg_depar, an_depar, fg_error, obs_error
end type in_attr_t

type out_attr_t
  INTEGER(KIND=JPIM) :: utc, month, year, day_mask
  INTEGER(KIND=JPIM) :: varname, varno, grid_type, inc_degrees, inc_km
  INTEGER(KIND=JPIM) :: grpname, obstype, codetype, sensor
  INTEGER(KIND=JPIM) :: press_chan_min, press_chan_max
  INTEGER(KIND=JPIM) :: pressure_mask, channel_mask, ozone_pressure_mask
  INTEGER(KIND=JPIM) :: total_min_obsvalue, total_max_obsvalue, total_numobs
  INTEGER(KIND=JPIM) :: off2hdr, len2hdr

  INTEGER(KIND=JPIM) :: boxid, lat, lon, modoro
  INTEGER(KIND=JPIM) :: off2body, len2body

  INTEGER(KIND=JPIM) :: numobs, press
  INTEGER(KIND=JPIM) :: obsvalue
  INTEGER(KIND=JPIM) :: biascorr
  INTEGER(KIND=JPIM) :: fg_depar, sumsq_fg_depar
  INTEGER(KIND=JPIM) :: an_depar, sumsq_an_depar
  INTEGER(KIND=JPIM) :: fg_error
  INTEGER(KIND=JPIM) :: obs_error
end type out_attr_t

type body_t
  character(len=8) :: label

  INTEGER(KIND=JPIM) :: nvars
  character(len=32), pointer :: chvar(:,:)    ! nvars x 3

  logical, pointer :: is_new(:)               ! nvars

  INTEGER(KIND=JPIM) :: grid_type                      ! 1=full grid, 2=reduced equidistant grid

  logical :: only_obsvalue                    ! For data from PREODB

  logical :: reverse_press
  logical :: is_satellite
  logical :: is_scatt
  logical, pointer :: calc_biascorr(:)        ! nvars

  INTEGER(KIND=JPIM), pointer :: day_mask(:)           ! nvars

  INTEGER(KIND=JPIM) :: obstype
  INTEGER(KIND=JPIM) :: codetype
  INTEGER(KIND=JPIM) :: sensor

  INTEGER(KIND=JPIM) :: nx, ny
  REAL(KIND=JPRB) :: zlatinc, inc_km
  REAL(KIND=JPRB), pointer :: zloninc(:)               ! grid_type=1:   1
                                              ! grid_type=2:  nx
  INTEGER(KIND=JPIM) :: nspots                         ! grid_type=1:  nx * ny
                                              ! grid_type=2:  nplonsum(nx) + nplon(nx)

  INTEGER(KIND=JPIM), pointer :: nplon(:), nplonsum(:) ! nx ; allocated for grid_type=2 only

  REAL(KIND=JPRB), pointer :: lat(:)                   ! nspots
  REAL(KIND=JPRB), pointer :: lon(:)                   ! nspots
  REAL(KIND=JPRB), pointer :: modoro(:)                ! nspots

  INTEGER(KIND=JPIM) :: nplev
  INTEGER(KIND=JPIM), pointer :: plev(:)               ! nplev

  REAL(KIND=JPRB), pointer :: total_min_obsvalue(:)    ! nvars
  REAL(KIND=JPRB), pointer :: total_max_obsvalue(:)    ! nvars
  INTEGER(KIND=JPIM), pointer :: press_chan_mask(:)    ! nvars
  INTEGER(KIND=JPIM), pointer :: press_chan_min(:)     ! nvars
  INTEGER(KIND=JPIM), pointer :: press_chan_max(:)     ! nvars

  INTEGER(KIND=JPIM), pointer :: numobs(:,:,:)         ! nspots x nplev x nvars
  INTEGER(KIND=JPIM), pointer :: numobs_sumlev_new(:,:)! nspots x nvars
  INTEGER(KIND=JPIM), pointer :: numobs_sumlev_old(:,:)! nspots x nvars

  REAL(KIND=JPRB), pointer :: obsvalue(:,:,:)      ! nspots x nplev x nvars

  REAL(KIND=JPRB), pointer :: biascorr(:,:,:)      ! nspots x nplev x nvars

  REAL(KIND=JPRB), pointer :: fg_depar(:,:,:)      ! nspots x nplev x nvars
  REAL(KIND=JPRB), pointer :: sumsq_fg_depar(:,:,:)    ! nspots x nplev x nvars

  REAL(KIND=JPRB), pointer :: an_depar(:,:,:)      ! nspots x nplev x nvars
  REAL(KIND=JPRB), pointer :: sumsq_an_depar(:,:,:)    ! nspots x nplev x nvars

  REAL(KIND=JPRB), pointer :: fg_error(:,:,:)      ! nspots x nplev x nvars
  REAL(KIND=JPRB), pointer :: obs_error(:,:,:)     ! nspots x nplev x nvars

  INTEGER(KIND=JPIM) :: nviewsin
  character(len=32), pointer :: chviewin(:)   ! nviewsin

  INTEGER(KIND=JPIM) :: nviewsout
  character(len=32), pointer :: chviewout(:)  ! nviewsout

  type(in_attr_t)  :: in
  type(out_attr_t) :: out
end type body_t

INTEGER(KIND=JPIM) :: ndbases
type(body_t), allocatable, target :: b(:)

INTEGER(KIND=JPIM), parameter :: nstdpress = 20
INTEGER(KIND=JPIM) :: press_hpa(nstdpress)

INTEGER(KIND=JPIM), parameter :: nstdpress_sbuv = 7
INTEGER(KIND=JPIM) :: press_hpa_sbuv(nstdpress_sbuv)

INTEGER(KIND=JPIM), parameter :: maxchan = 31
INTEGER(KIND=JPIM) :: channel_no(maxchan)

PUBLIC :: b_alloc
PUBLIC :: b_init_elem
PUBLIC :: b_initial_state
PUBLIC :: b_gather
PUBLIC :: b_update

CONTAINS

SUBROUTINE b_alloc(ndb)
implicit none
INTEGER(KIND=JPIM), intent(in) :: ndb
INTEGER(KIND=JPIM) :: j

allocate(b(ndb))
ndbases = ndb

press_hpa(:) = (/       mdi,    &      ! MSL-only
     1000,  925,  850,  700,  500,  400,  300,  250,  200,  150, &
      100,   70,   50,   30,   20,   10,    5,    2,    0/)

press_hpa_sbuv(:) = (/ 12, 99, 198, 396, 792, 1583, mdi /)

do j=1,maxchan
  channel_no(j) = j
enddo

END SUBROUTINE b_alloc


SUBROUTINE b_init_elem(hin, hout, &
                       k,cdname, &
                       obstype, codetype, sensor, &
                       grid_type, zlatinc, zloninc, &
                       plev, &
                       cdvar, cdviewin, cdviewout)
use odb_module
implicit none
INTEGER(KIND=JPIM), intent(in)          :: hin, hout, k
character(len=*), intent(in) :: cdname
INTEGER(KIND=JPIM), intent(in)          :: obstype, codetype, sensor, grid_type 
REAL(KIND=JPRB), intent(in)             :: zlatinc, zloninc
INTEGER(KIND=JPIM), intent(in)          :: plev(:)
character(len=*), intent(in) :: cdvar(:,:), cdviewin(:), cdviewout(:)

REAL(KIND=JPRB), parameter :: radians = 0.01745329251994329576d0
REAL(KIND=JPRB), parameter :: r_earth_km = 6371d0
REAL(KIND=JPRB), parameter :: pi = radians * 180d0
REAL(KIND=JPRB), parameter :: perim_eq_km = (2 * pi) * r_earth_km
REAL(KIND=JPRB) :: inc_km, perim_lat_km
REAL(KIND=JPRB) :: zlat, zlon
INTEGER(KIND=JPIM) :: nattrs, nspots, nvars, nplev, id, nx, ny
INTEGER(KIND=JPIM) :: nviewsin, nviewsout
INTEGER(KIND=JPIM) :: j, jx, jy, nra, nrows, ncols, rc
INTEGER(KIND=JPIM), allocatable :: idxattr(:)
character(len=32), allocatable :: chattr(:)
type(body_t), pointer :: p

p => b(k)

p%label = cdname

p%nvars = size(cdvar,dim=1)
nvars = p%nvars
allocate(p%chvar(nvars,size(cdvar,dim=2))) ; p%chvar(:,:) = cdvar(:,:)

p%obstype = obstype
p%codetype = codetype
p%sensor = sensor

p%only_obsvalue = (p%label == 'SURFACE')

p%reverse_press = (p%obstype == 7 .AND. &
                   p%codetype == 206 .AND. &
                   p%label == 'SBUV')

p%is_satellite = (p%obstype == 7 .AND. (p%codetype == 210 .OR. p%codetype == 215))
p%is_satellite = p%is_satellite .AND. (size(plev) > 0)

p%is_scatt = (p%obstype == 9)

allocate(p%is_new(nvars)) ; p%is_new(:) = .TRUE.

allocate(p%calc_biascorr(nvars)) ; p%calc_biascorr(:) = .FALSE.
do j=1,nvars
  p%calc_biascorr(j) = (&
      (p%obstype == 7 .AND. cdvar(j,1) == '$rawbt') .OR. &
      (p%obstype == 5 .AND. cdvar(j,1) == '$t'))
enddo

allocate(p%day_mask(nvars)) ; p%day_mask(:) = 0

p%grid_type = grid_type

p%zlatinc = zlatinc
p%nx = max(1,int(180/zlatinc))
nx = p%nx

p%inc_km = (perim_eq_km * zlatinc)/360
inc_km = p%inc_km

if (p%grid_type == 1) then ! full grid
  allocate(p%zloninc(1))
  p%zloninc(1) = zloninc
  p%ny = max(1,int(360/zloninc))
  ny = p%ny
  p%nspots = nx * ny
else if (p%grid_type == 2) then ! reduced equidistant grid
  allocate(p%nplon(nx))
  allocate(p%nplonsum(nx))
  allocate(p%zloninc(nx))
  do jx=1,nx
    zlat = 90 - (jx-0.5d0) * zlatinc
    perim_lat_km = perim_eq_km * cos(radians * zlat)
    ny = max(1,int(perim_lat_km / inc_km))
    p%zloninc(jx) = 360d0/ny
    p%nplon(jx) = ny
    p%nplonsum(jx) = sum(p%nplon(1:jx-1))
  enddo
  p%ny = 0
  ny = p%ny
  p%nspots = p%nplonsum(nx) + p%nplon(nx)
endif

nspots = p%nspots

allocate(p%modoro(nspots)) ; p%modoro(:) = 0

allocate(p%lat(nspots))
allocate(p%lon(nspots))

j = 0
do jx=1,nx
  zlat = 90 - (jx-0.5d0) * p%zlatinc
  if (p%grid_type == 1) then
    ny = p%ny
    id = 1
  else if (p%grid_type == 2) then
    ny = p%nplon(jx)
    id = jx
  endif
  do jy=1,ny
    zlon = (jy-1) * p%zloninc(id)
    if (zlon > 180) zlon = zlon - 360
    j = j + 1
    p%lat(j) = zlat
    p%lon(j) = zlon
  enddo
enddo


if (p%is_satellite) then
  p%nplev = min(size(plev),maxchan)
  nplev = p%nplev
  allocate(p%plev(nplev))
  p%plev(1:nplev) = plev(1:nplev)
else
  p%nplev = max(2,size(plev))
  nplev = p%nplev
  allocate(p%plev(nplev))
  if (size(plev) > 0) then
    p%plev(1:nplev) = plev(1:nplev)
  else
    p%plev(1) = mdi ! The default
    p%plev(2) =   0 ! ... to get the range correct
  endif
endif

allocate(p%total_min_obsvalue(nvars)) ; p%total_min_obsvalue(:) = mdi
allocate(p%total_max_obsvalue(nvars)) ; p%total_max_obsvalue(:) = mdi
allocate(p%press_chan_mask(nvars)) ; p%press_chan_mask(:) = 0
allocate(p%press_chan_min(nvars)) ; p%press_chan_min(:) =  mdi
allocate(p%press_chan_max(nvars)) ; p%press_chan_max(:) = -mdi

nplev = nplev - 1
if (p%is_satellite) nplev = nplev + 1

nra = nspots
if (mod(nspots,2) == 0) nra = nra + 1
allocate(p%numobs_sumlev_new(nra,nvars)) ; p%numobs_sumlev_new(:,:) = 0
allocate(p%numobs_sumlev_old(nra,nvars)) ; p%numobs_sumlev_old(:,:) = 0

nra = nspots
if (mod(nspots*nplev,2) == 0) nra = nra + 1

allocate(p%numobs(nra,nplev,nvars)) ; p%numobs(:,:,:) = 0

allocate(p%obsvalue(nra,nplev,nvars)) ; p%obsvalue(:,:,:) = 0

allocate(p%biascorr(nra,nplev,nvars))
do j=1,nvars
  if (p%calc_biascorr(j)) then
    p%biascorr(:,:,j) = 0
  else
    p%biascorr(:,:,j) = mdi
  endif
enddo

allocate(p%fg_depar(nra,nplev,nvars)) ; p%fg_depar(:,:,:) = 0
allocate(p%sumsq_fg_depar(nra,nplev,nvars)) ; p%sumsq_fg_depar(:,:,:) = 0

allocate(p%an_depar(nra,nplev,nvars)) ; p%an_depar(:,:,:) = 0
allocate(p%sumsq_an_depar(nra,nplev,nvars)) ; p%sumsq_an_depar(:,:,:) = 0

allocate(p%fg_error(nra,nplev,nvars)) ; p%fg_error(:,:,:) = 0
allocate(p%obs_error(nra,nplev,nvars)) ; p%obs_error(:,:,:) = 0

p%nviewsin = size(cdviewin)
nviewsin = p%nviewsin
allocate(p%chviewin(nviewsin)) ; p%chviewin(:) = cdviewin(:)
do j=1,nviewsin
  rc = ODB_addview(hin, cdviewin(j))
enddo

p%nviewsout = size(cdviewout)
nviewsout = p%nviewsout
allocate(p%chviewout(nviewsout)) ; p%chviewout(:) = cdviewout(:)
do j=1,nviewsout
  rc = ODB_addview(hout, cdviewout(j))
enddo

nattrs = 50 ! Enough ?!
allocate(idxattr(nattrs)) ; idxattr(:) = 0
allocate(chattr(nattrs))  ; chattr(:) = ' '

chattr(1) = 'andate@desc'
chattr(2) = 'antime@desc'
idxattr(1:2) = 0
rc = ODB_varindex(hin, cdviewin(1), chattr(1:2), idxattr(1:2))
CALL IDXCHECK(2,cdviewin(1))
p%in%andate = idxattr(1)
p%in%antime = idxattr(2)

chattr(1) = 'lat@hdr'
chattr(2) = 'lon@hdr'
idxattr(1:2) = 0
rc = ODB_varindex(hin, cdviewin(2), chattr(1:2), idxattr(1:2))
CALL IDXCHECK(2,cdviewin(2))
p%in%lat = idxattr(1)
p%in%lon = idxattr(2)

if (p%only_obsvalue) then
  chattr(1) = 'lat@hdr'
  chattr(2) = 'lon@hdr'
  chattr(3) = 'obsvalue@body'
  chattr(4) = 'varno@body'
  chattr(5) = 'seqno@hdr'
  idxattr(1:5) = 0
  rc = ODB_varindex(hin, cdviewin(3), chattr(1:5), idxattr(1:5))
  CALL IDXCHECK(5,cdviewin(3))
  p%in%lat = idxattr(1)
  p%in%lon = idxattr(2)
  p%in%obsvalue = idxattr(3)
  p%in%varno = idxattr(4)
  p%in%seqno = idxattr(5)
else
  chattr(1) = 'lat@hdr'
  chattr(2) = 'lon@hdr'
  chattr(3) = 'obsvalue@body'
  chattr(4) = 'fg_depar@update'
  chattr(5) = 'an_depar@update'
  chattr(6) = 'fg_error@errstat'
  chattr(7) = 'obs_error@errstat'
  chattr(8) = 'biascorr@body'
  chattr(9) = 'seqno@hdr'
  chattr(10) = 'varno@body'
  chattr(11) = 'modoro@hdr'
  idxattr(1:11) = 0
  rc = ODB_varindex(hin, cdviewin(3), chattr(1:11), idxattr(1:11))
  CALL IDXCHECK(11,cdviewin(3))
  p%in%lat = idxattr(1)
  p%in%lon = idxattr(2)
  p%in%obsvalue = idxattr(3)
  p%in%fg_depar = idxattr(4)
  p%in%an_depar = idxattr(5)
  p%in%fg_error = idxattr(6)
  p%in%obs_error = idxattr(7)
  p%in%biascorr = idxattr(8)
  p%in%seqno = idxattr(9)
  p%in%varno = idxattr(10)
  p%in%modoro = idxattr(11)
endif

chattr(1) = 'utc@desc'
chattr(2) = 'varname@desc'
chattr(3) = 'varno@desc'
chattr(4) = 'grpname@desc'
chattr(5) = 'obstype@desc'
chattr(6) = 'codetype@desc'
chattr(7) = 'sensor@desc'
chattr(8) = 'LINKOFFSET(hdr)@desc'
chattr(9) = 'LINKLEN(hdr)@desc'
chattr(10) = 'min_press_chan@desc'
chattr(11) = 'max_press_chan@desc'
chattr(12) = 'pressure_mask@desc'
chattr(13) = 'channel_mask@desc'
chattr(14) = 'ozone_pressure_mask@desc'
chattr(15) = 'total_numobs@desc'
chattr(16) = 'day_mask@desc'
chattr(17) = 'month@desc'
chattr(18) = 'year@desc'
chattr(19) = 'total_min_obsvalue@desc'
chattr(20) = 'total_max_obsvalue@desc'
chattr(21) = 'grid_type@desc'
chattr(22) = 'inc_degrees@desc'
chattr(23) = 'inc_km@desc'
idxattr(1:23) = 0
rc = ODB_varindex(hout, cdviewout(1), chattr(1:23), idxattr(1:23))
CALL IDXCHECK(23,cdviewout(1))
p%out%utc = idxattr(1)
p%out%varname = idxattr(2)
p%out%varno = idxattr(3)
p%out%grpname = idxattr(4)
p%out%obstype = idxattr(5)
p%out%codetype = idxattr(6)
p%out%sensor = idxattr(7)
p%out%off2hdr = idxattr(8)
p%out%len2hdr = idxattr(9)
p%out%press_chan_min = idxattr(10)
p%out%press_chan_max = idxattr(11)
p%out%pressure_mask = idxattr(12)
p%out%channel_mask = idxattr(13)
p%out%ozone_pressure_mask = idxattr(14)
p%out%total_numobs = idxattr(15)
p%out%day_mask = idxattr(16)
p%out%month = idxattr(17)
p%out%year = idxattr(18)
p%out%total_min_obsvalue = idxattr(19)
p%out%total_max_obsvalue = idxattr(20)
p%out%grid_type = idxattr(21)
p%out%inc_degrees = idxattr(22)
p%out%inc_km = idxattr(23)

chattr(1) = 'lat@hdr'
chattr(2) = 'lon@hdr'
chattr(3) = 'LINKOFFSET(body)@hdr'
chattr(4) = 'LINKLEN(body)@hdr'
chattr(5) = 'boxid@hdr'
chattr(6) = 'modoro@hdr'
idxattr(1:6) = 0
rc = ODB_varindex(hout, cdviewout(2), chattr(1:6), idxattr(1:6))
CALL IDXCHECK(6,cdviewout(2))
p%out%lat = idxattr(1)
p%out%lon = idxattr(2)
p%out%off2body = idxattr(3)
p%out%len2body = idxattr(4)
p%out%boxid = idxattr(5)
p%out%modoro = idxattr(6)

chattr(1) = 'numobs@body'
chattr(2) = 'press@body'
chattr(3) = 'obsvalue@body'
chattr(4) = 'biascorr@body'
chattr(5) = 'fg_depar@body'
chattr(6) = 'sumsq_fg_depar@body'
chattr(7) = 'an_depar@body'
chattr(8) = 'sumsq_an_depar@body'
chattr(9) = 'fg_error@body'
chattr(10) = 'obs_error@body'
chattr(11) = 'boxid@hdr'
chattr(12) = 'modoro@hdr'
idxattr(1:12) = 0
rc = ODB_varindex(hout, cdviewout(3), chattr(1:12), idxattr(1:12))
CALL IDXCHECK(12,cdviewout(3))
p%out%numobs = idxattr(1)
p%out%press = idxattr(2)
p%out%obsvalue = idxattr(3)
p%out%biascorr = idxattr(4)
p%out%fg_depar = idxattr(5)
p%out%sumsq_fg_depar = idxattr(6)
p%out%an_depar = idxattr(7)
p%out%sumsq_an_depar = idxattr(8)
p%out%fg_error = idxattr(9)
p%out%obs_error = idxattr(10)
p%out%boxid = idxattr(11)
p%out%modoro = idxattr(12)

deallocate(idxattr)
deallocate(chattr)

CONTAINS

SUBROUTINE IDXCHECK(nc, viewname)
implicit none
INTEGER(KIND=JPIM)         , intent(in) :: nc
character(len=*), intent(in) :: viewname
write(0,*) 'View="'//trim(viewname)//'"'
do j=1,nc
  write(0,*) trim(chattr(j))//' => ',idxattr(j)
enddo
if (ANY(idxattr(1:nc) == 0)) then
  CALL ODB_abort('B_INIT_ELEM', &
                 'Some indices not found for view="'//trim(viewname)//'"')
endif
write(0,*)
END SUBROUTINE IDXCHECK


END SUBROUTINE b_init_elem


SUBROUTINE b_initial_state(hin, hout, &
                           utc, &
                           k, grpname, obstype, codetype, sensor)
use odb_module
implicit none
INTEGER(KIND=JPIM), intent(in) :: hin, hout, k
INTEGER(KIND=JPIM), intent(inout) :: utc
INTEGER(KIND=JPIM), intent(in) :: obstype, codetype, sensor
character(len=*), intent(in) :: grpname
character(len=8) :: a8, varname
REAL(KIND=JPRB) :: h8
logical :: error, day_done
INTEGER(KIND=JPIM) :: ivec(8), nvars, nplev, press
REAL(KIND=JPRB)    :: dvec(2)
INTEGER(KIND=JPIM) :: j, jp, nra, nrows, ncols, rc
INTEGER(KIND=JPIM) :: jvar, jlev, jspot, nspots
INTEGER(KIND=JPIM), save :: andate = 0
INTEGER(KIND=JPIM), save :: antime = 0
INTEGER(KIND=JPIM), save :: day_of_month = 0
INTEGER(KIND=JPIM), save :: month = 0
INTEGER(KIND=JPIM), save :: year = 0
INTEGER(KIND=JPIM) :: varno(2)
character(len=32) :: viewname
REAL(KIND=JPRB), allocatable :: desc(:,:)
REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
type(body_t), pointer :: p

p => b(k)

if (utc == -1) then ! i.e. uninitialized
  !-- Calculate UTC, if necessary
  viewname = p%chviewin(1)
  write(0,*)'B_INITIAL_STATE: Executing view="'//trim(viewname)//'" ...'
  rc = ODB_select(hin, viewname, nrows, ncols, nra=nra, poolno=1)
  allocate(desc(nra,0:ncols))
  rc = ODB_get(hin, viewname, desc, nrows, poolno=1)
  andate = desc(1,p%in%andate)
  antime = desc(1,p%in%antime)
  utc = antime/10000
  deallocate(desc)
  rc = ODB_cancel(hin, viewname, poolno=1)
  write(0,1001)'B_INITIAL_STATE: UTC=',utc,' of ',andate,antime
  day_of_month = mod(andate,100)
  month = mod(andate/100,100)
  year = andate/10000
 1001 format(1x,a,i2.2,a,i8.8,2x,i6.6)
endif

nspots = p%nspots

nvars = p%nvars
VAR_LOOP: do jvar=1,nvars
  varname = p%chvar(jvar,3)

  varno(1) = ODB_getval(hout, p%chvar(jvar,1))
  varno(2) = ODB_getval(hout, p%chvar(jvar,2))

!  jp = jvar * (utc/6 + 1)  ! Pool number in concern
  jp = jvar  ! Pool number in concern

  write(0,'(1x,a,i3,a,i3,a,2i4)') &
      '>>Processing ',jvar,' out of ',nvars,&
      ' variable "'//trim(varname)//'" : varnos=',varno(:)
  write(0,*)'>>POSTODB poolno = ',jp

  viewname = p%chviewout(1)
  write(0,*)'>>Executing view="'//trim(viewname)//'" ...'
  rc = ODB_select(hout, viewname, nrows, ncols, nra=nra, poolno=jp)

  p%is_new(jvar) = (nrows == 0)

  if (p%is_new(jvar)) then ! Create single @DESC record for this (UTC,varno)
    nrows = 1
    nra = nrows + mod(nrows+1,2)
    allocate(desc(nra,0:ncols)) ; desc(:,:) = 0
    desc(1,p%out%utc) = utc
    desc(1,p%out%month) = month
    desc(1,p%out%year) = year
    a8 = varname
    h8 = transfer(adjustr(a8), h8)
    desc(1,p%out%varname) = h8
    desc(1,p%out%varno) = varno(1)
    a8 = grpname
    h8 = transfer(adjustr(a8), h8)
    desc(1,p%out%grpname) = h8
    desc(1,p%out%obstype) = obstype
    desc(1,p%out%codetype) = codetype
    desc(1,p%out%sensor) = sensor
    desc(1,p%out%off2hdr) = 0
    desc(1,p%out%len2hdr) = 0
    desc(1,p%out%press_chan_min) = mdi
    desc(1,p%out%press_chan_max) = -mdi
    desc(1,p%out%pressure_mask) = 0
    desc(1,p%out%channel_mask) = 0
    desc(1,p%out%ozone_pressure_mask) = 0
    desc(1,p%out%total_min_obsvalue) = mdi
    desc(1,p%out%total_max_obsvalue) = -mdi
    desc(1,p%out%total_numobs) = 0
    desc(1,p%out%grid_type) = p%grid_type
    desc(1,p%out%inc_degrees) = p%zlatinc
    desc(1,p%out%inc_km) = p%inc_km
    p%day_mask(jvar) = ibset(0,day_of_month-1)
    desc(1,p%out%day_mask) = p%day_mask(jvar)
    write(0,*)'>>Creating record @DESC for (poolno,UTC,varno,obstype,codetype,sensor)=',&
                                            jp,utc,varno(1),obstype,codetype,sensor
    rc = ODB_put(hout, '@desc', desc, nrows, poolno=jp)
  else ! Already exists => check consistency of its @DESC record
    allocate(desc(nra,0:ncols))
    rc = ODB_get(hout, viewname, desc, nrows, poolno=jp)
    day_done = btest(int(desc(1,p%out%day_mask)), day_of_month-1)
    error = .FALSE.
    error = error .OR. (nrows /= 1)
    error = error .OR. (desc(1,p%out%utc) /= utc)
    error = error .OR. (desc(1,p%out%month) /= month)
    error = error .OR. (desc(1,p%out%year) /= year)
    error = error .OR. (desc(1,p%out%varno) /= varno(1))
    error = error .OR. (desc(1,p%out%obstype) /= obstype)
    error = error .OR. (desc(1,p%out%codetype) /= codetype)
    error = error .OR. (desc(1,p%out%sensor) /= sensor)
    error = error .OR. (desc(1,p%out%grid_type) /= p%grid_type)
    error = error .OR. (day_done)
    error = error .OR. (desc(1,p%out%inc_degrees) /= p%zlatinc)
    error = error .OR. (desc(1,p%out%inc_km) /= p%inc_km)
    if (error) then
      ivec(:) = desc(1,(/p%out%utc,p%out%month,p%out%year, &
                         p%out%varno,p%out%obstype,p%out%codetype,p%out%sensor, &
                         p%out%grid_type/))
      dvec(:) = desc(1,(/p%out%inc_degrees, p%out%inc_km/))
      write(0,1000) 'Expecting: ',1, utc, month, year, &
                    varno(1), obstype, codetype, sensor, &
                    p%grid_type, p%zlatinc, p%inc_km, &
                    day_of_month, .FALSE.
      write(0,1000) '  But got: ', nrows, ivec(:), dvec(:), day_of_month, day_done
 1000 format(1x,a,'Nrows=',i3,', UTC=',i2.2, &
             ', Month=',i2,' , Year=',i4, &
             ', Varno=',i4,' , OBSTYPE/CDTYPE/SENSOR=',3i4, &
             ', Grid_type=',i2,', Inc(degrees,km)=',f5.2,1x,f7.2, &
             '; day#',i2.2,'_done ? ',L1)
      CALL ODB_abort('B_INITIAL_STATE', &
                     'Inconsistent data in @DESC : varname="'//trim(varname)// &
                     '", grpname="'//trim(grpname)//'"; poolno in RC.', &
                     jp)
    endif
  endif

  p%total_min_obsvalue(jvar) = desc(1,p%out%total_min_obsvalue)
  p%total_max_obsvalue(jvar) = desc(1,p%out%total_max_obsvalue)
  p%press_chan_min(jvar) = desc(1,p%out%press_chan_min)
  p%press_chan_max(jvar) = desc(1,p%out%press_chan_max)
  if (p%is_satellite) then
    p%press_chan_mask(jvar) = desc(1,p%out%channel_mask)
  else
    if (p%label == 'SBUV') then
      p%press_chan_mask(jvar) = desc(1,p%out%ozone_pressure_mask)
    else
      p%press_chan_mask(jvar) = desc(1,p%out%pressure_mask)
    endif
  endif
  p%day_mask(jvar) = ior(int(desc(1,p%out%day_mask)),ibset(0,day_of_month-1))

  deallocate(desc)
  rc = ODB_cancel(hout, viewname, poolno=jp)

  write(0,'(1x,a,b32.31,5x,i4)') '>>Day mask : ',p%day_mask(jvar), day_of_month


  if (p%is_new(jvar)) cycle VAR_LOOP


  !-- body, one per pressure level available --
  viewname = p%chviewout(3)

  nplev = p%nplev - 1
  if (p%is_satellite) nplev = nplev + 1
  write(0,*)'>>Executing view="'//trim(viewname)//'" ',nplev,' times'

  rc = ODB_setval(hout, '$utc', utc, viewname)
  rc = ODB_setval(hout, '$varno', varno(1), viewname)
  rc = ODB_setval(hout, '$obstype', obstype, viewname)
  rc = ODB_setval(hout, '$codetype', codetype, viewname)
  rc = ODB_setval(hout, '$sensor', sensor, viewname)

  LEVEL_LOOP: do jlev=1,nplev
    press = p%plev(jlev)
    rc = ODB_setval(hout, '$press', press, viewname)

    rc = ODB_select(hout, viewname, nrows, ncols, nra=nra, poolno=jp)

    write(0,'(1x,a,i2,a,i12,a,i10)') &
      '  No. of rows for ',jlev,'.-pressure (hPa) or channel = ',press,' : ',nrows

    allocate(body(nra, 0:ncols))
    rc = ODB_get(hout, viewname, body, nrows, poolno=jp)

    do j=1,nrows
      jspot = body(j,p%out%boxid)
      if (jspot <= 0) cycle

      p%numobs(jspot,jlev,jvar) = body(j,p%out%numobs)

      p%obsvalue(jspot,jlev,jvar) = body(j,p%out%obsvalue)

      p%biascorr(jspot,jlev,jvar) = body(j,p%out%biascorr)

      p%fg_depar(jspot,jlev,jvar) = body(j,p%out%fg_depar)
      p%sumsq_fg_depar(jspot,jlev,jvar) = body(j,p%out%sumsq_fg_depar)

      p%an_depar(jspot,jlev,jvar) = body(j,p%out%an_depar)
      p%sumsq_an_depar(jspot,jlev,jvar) = body(j,p%out%sumsq_an_depar)

      p%fg_error(jspot,jlev,jvar) = body(j,p%out%fg_error)
      p%obs_error(jspot,jlev,jvar) = body(j,p%out%obs_error)
    enddo

    deallocate(body)

    rc = ODB_cancel(hout, viewname, poolno=jp)
  enddo LEVEL_LOOP

  rc = ODB_swapout(hout, '*', save=.TRUE., poolno=jp)

  do jspot=1,nspots
    p%numobs_sumlev_old(jspot,jvar) = sum(p%numobs(jspot,1:nplev,jvar))
    p%numobs_sumlev_new(jspot,jvar) = p%numobs_sumlev_old(jspot,jvar)
  enddo
  
enddo VAR_LOOP

END SUBROUTINE b_initial_state




SUBROUTINE b_gather(hin, &
                    kp, &
                    k, obstype, codetype, sensor)
use odb_module
implicit none
INTEGER(KIND=JPIM), intent(in) :: hin, k, kp
INTEGER(KIND=JPIM), intent(in) :: obstype, codetype, sensor
character(len=8) :: varname
INTEGER(KIND=JPIM) :: nvars, nplev, pmax, pmin, channel_no, pref
INTEGER(KIND=JPIM) :: j, nra, nrows, ncols, rc
INTEGER(KIND=JPIM) :: jvar, jlev, jspot, valid_boxids
INTEGER(KIND=JPIM) :: andate, antime
INTEGER(KIND=JPIM) :: varno(2)
INTEGER(KIND=JPIM), allocatable :: boxid(:)
REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
character(len=32) :: viewname
character(len=128) :: chfmt
type(body_t), pointer :: p
INTEGER(KIND=JPIM) :: numobs, n
REAL(KIND=JPRB) :: obsvalue, biascorr, fg_depar, an_depar, fg_error, obs_error, modoro
REAL(KIND=JPRB) :: avg, zmean, zvalue, average
avg(zmean, zvalue, n) = ((n-1) * zmean + zvalue)/n

write(0,*)'B_GATHER: ECMA poolno = ',kp

p => b(k)

nvars = p%nvars
VAR_LOOP: do jvar=1,nvars
  varname = p%chvar(jvar,3)

  varno(1) = ODB_getval(hin, p%chvar(jvar,1))
  varno(2) = ODB_getval(hin, p%chvar(jvar,2))

  write(0,'(1x,a,i3,a,i3,a,2i4)') &
      '>>Processing ',jvar,' out of ',nvars,&
      ' variable "'//trim(varname)//'" : varnos=',varno(:)

  nplev = p%nplev - 1
  if (p%is_satellite) nplev = nplev + 1
  viewname = p%chviewin(3)
  write(0,*)'>>Executing view="'//trim(viewname)//'" ',nplev,' times'

  !-- body, one per pressure level available --
  rc = ODB_setval(hin, '$varno1', varno(1), viewname)
  rc = ODB_setval(hin, '$varno2', varno(2), viewname)
  rc = ODB_setval(hin, '$obstype', obstype, viewname)
  rc = ODB_setval(hin, '$codetype', codetype, viewname)
  rc = ODB_setval(hin, '$sensor', sensor, viewname)

  LEVEL_LOOP: do jlev=1,nplev
    if (p%is_satellite) then
      channel_no = p%plev(jlev)
      rc = ODB_setval(hin, '$channel_no', channel_no, viewname)
      pref = channel_no
    else
      if (p%reverse_press) then
        pmax = p%plev(jlev+1)
        pmin = p%plev(jlev)
        pref = pmin
      else
        pmax = p%plev(jlev)
        pmin = p%plev(jlev+1)
        pref = pmax
      endif
      rc = ODB_setval(hin, '$press_max' , pmax, viewname)
      rc = ODB_setval(hin, '$press_min' , pmin, viewname)
    endif

    rc = ODB_select(hin, viewname, nrows, ncols, nra=nra, poolno=kp)

    if (p%is_satellite) then
      write(0,'(1x,a,i2,a,i10)') &
        '  No. of rows for channel#',channel_no,' : ',nrows
    else
      if (p%reverse_press) then
        write(0,'(1x,a,i2,a,i12," ..",i4,a,i10)') &
          '  No. of rows for pressure (hPa), ',jlev,'.-range=(',pmax,pmin,'] : ',nrows
      else
        write(0,'(1x,a,i2,a,i12," ..",i4,a,i10)') &
          '  No. of rows for pressure (hPa), ',jlev,'.-range=[',pmax,pmin,') : ',nrows
      endif
    endif

    allocate(body(nra, 0:ncols))
    rc = ODB_get(hin, viewname, body, nrows, poolno=kp)

    if (.not.p%only_obsvalue) then
      CALL rad2deg_latlon(0, &
                          body, nra, nrows, ncols, &
                          p%in%lat, p%in%lon)
    endif

    allocate(boxid(nrows))

    if (p%grid_type == 1) then
      CALL get_boxids1(0, p%nx, p%ny, p%nspots, &
                       p%zlatinc, p%zloninc(1), &
                       body, nra, nrows, ncols, &
                       p%in%lat, p%in%lon, &
                       boxid)
    else if (p%grid_type == 2) then
      CALL get_boxids2(0, p%nx, p%nspots, &
                       p%nplonsum, p%nplon, &
                       p%zlatinc, p%zloninc, &
                       body, nra, nrows, ncols, &
                       p%in%lat, p%in%lon, &
                       boxid)
    endif

    if (p%is_scatt) then
      CALL select_scatt_wind(0, &
                             body, nra, nrows, ncols, &
                             p%in%seqno, p%in%varno, p%in%fg_depar, &
                             varno(1), & ! Either u or v
                             boxid)
    endif

    valid_boxids = 0
    do j=1,nrows
      jspot = boxid(j)
      if (jspot <= 0) cycle
      valid_boxids = valid_boxids + 1

      p%numobs(jspot,jlev,jvar) = p%numobs(jspot,jlev,jvar) + 1
      numobs = p%numobs(jspot,jlev,jvar)

      obsvalue = body(j,p%in%obsvalue)
      p%obsvalue(jspot,jlev,jvar) = avg(p%obsvalue(jspot,jlev,jvar),obsvalue,numobs)

      if (p%only_obsvalue) cycle

      biascorr = body(j,p%in%biascorr)
      if (p%calc_biascorr(jvar) .and. abs(biascorr) /= mdi) then
        p%biascorr(jspot,jlev,jvar) = avg(p%biascorr(jspot,jlev,jvar),biascorr,numobs)
      endif

      fg_depar = body(j,p%in%fg_depar)
      p%fg_depar(jspot,jlev,jvar) = avg(p%fg_depar(jspot,jlev,jvar),fg_depar,numobs)
      p%sumsq_fg_depar(jspot,jlev,jvar) = p%sumsq_fg_depar(jspot,jlev,jvar) + fg_depar * fg_depar

      an_depar = body(j,p%in%an_depar)
      p%an_depar(jspot,jlev,jvar) = avg(p%an_depar(jspot,jlev,jvar),an_depar,numobs)
      p%sumsq_an_depar(jspot,jlev,jvar) = p%sumsq_an_depar(jspot,jlev,jvar) + an_depar * an_depar

      fg_error = body(j,p%in%fg_error)
      p%fg_error(jspot,jlev,jvar) = avg(p%fg_error(jspot,jlev,jvar),fg_error,numobs)

      obs_error = body(j,p%in%obs_error)
      p%obs_error(jspot,jlev,jvar) = avg(p%obs_error(jspot,jlev,jvar),obs_error,numobs)

      modoro = body(j,p%in%modoro)
      p%modoro(jspot) = avg(p%modoro(jspot),modoro,numobs)
    enddo

    if (valid_boxids > 0) then
      p%press_chan_mask(jvar) = ior(p%press_chan_mask(jvar), ibset(0,jlev-1))
      p%press_chan_min(jvar) = min(p%press_chan_min(jvar), pref)
      p%press_chan_max(jvar) = max(p%press_chan_max(jvar), pref)
      do j=1,nrows
        jspot = boxid(j)
        if (jspot <= 0) cycle
        p%total_min_obsvalue(jvar) = min(p%total_min_obsvalue(jvar), p%obsvalue(jspot,jlev,jvar))
        p%total_max_obsvalue(jvar) = max(p%total_max_obsvalue(jvar), p%obsvalue(jspot,jlev,jvar))
      enddo
    endif

    deallocate(boxid)
    deallocate(body)

    rc = ODB_cancel(hin, viewname, poolno=kp)
  enddo LEVEL_LOOP
  if (nplev < 10) then
    write(chfmt,'(a,i1,a)') "(1x,a,b32.",nplev,")"
  else
    write(chfmt,'(a,i2,a)') "(1x,a,b32.",nplev,")"
  endif
  write(0,fmt=trim(chfmt)) &
    '  Pressure level/channel number mask : ', p%press_chan_mask(jvar)
enddo VAR_LOOP

END SUBROUTINE b_gather


subroutine b_update(hout, &
                    utc, &
                    k, obstype, codetype, sensor)
use odb_module
implicit none
INTEGER(KIND=JPIM), intent(in) :: hout, k, utc
INTEGER(KIND=JPIM), intent(in) :: obstype, codetype, sensor
logical, allocatable :: new_spot(:)
character(len=8) :: varname
character(len=32) :: viewname, tablename
INTEGER(KIND=JPIM) :: nvars, nplev, pref, nrows_body, nrows_hdr, nrows_tmp
INTEGER(KIND=JPIM) :: j, jp, nra, nrows, ncols, rc, nloop
INTEGER(KIND=JPIM) :: jvar, jlev, jspot, total_numobs, varno_1
INTEGER(KIND=JPIM) :: numobs_old, numobs_new, nspots, update_count
REAL(KIND=JPRB), allocatable :: desc(:,:), hdr(:,:), body(:,:)
type(body_t), pointer :: p
integer, parameter :: offset = -2

p => b(k)

nspots = p%nspots
allocate(new_spot(nspots))

nvars = p%nvars
VAR_LOOP: do jvar=1,nvars
  jp = jvar

  varname = p%chvar(jvar,3)
  varno_1 = ODB_getval(hout, p%chvar(jvar,1))

  write(0,*)'B_UPDATE: Variable = "'//trim(varname)//'", varno, poolno = ',varno_1, jp

  nplev = p%nplev - 1
  if (p%is_satellite) nplev = nplev + 1

  do jspot=1,nspots
    p%numobs_sumlev_new(jspot,jvar) = sum(p%numobs(jspot,1:nplev,jvar))
    new_spot(jspot) = (p%numobs_sumlev_new(jspot,jvar)  > 0 .AND. &
                       p%numobs_sumlev_old(jspot,jvar) == 0)
  enddo

  total_numobs = sum(p%numobs_sumlev_new(1:nspots,jvar))

  nloop = nplev
  if (p%is_new(jvar)) nloop = 0

  !== Update existing (if any) body-entries first

  viewname = p%chviewout(3)
  write(0,*)'%%Executing view="'//trim(viewname)//'" ',nloop,' times'

  rc = ODB_setval(hout, '$utc', utc, viewname)
  rc = ODB_setval(hout, '$varno', varno_1, viewname)
  rc = ODB_setval(hout, '$obstype', obstype, viewname)
  rc = ODB_setval(hout, '$codetype', codetype, viewname)
  rc = ODB_setval(hout, '$sensor', sensor, viewname)

  LEVEL_LOOP: do jlev=1,nloop
    pref = p%plev(jlev)
    rc = ODB_setval(hout, '$press', pref, viewname)
    write(0,*)'%%Reference level#',jlev,' : ',pref

    rc = ODB_select(hout, viewname, nrows, ncols, nra=nra, poolno=jp)
    write(0,*)'%% nrows, ncols=',nrows, ncols

    if (nrows > 0) then
      allocate(body(nra, 0:ncols))

      update_count = 0
      if (nrows > 0) rc = ODB_get(hout, viewname, body, nrows, poolno=jp)

      do j=1,nrows
        jspot = body(j,p%out%boxid)

        numobs_old = body(j,p%out%numobs)
        numobs_new = p%numobs(jspot,jlev,jvar)

        if (numobs_new > numobs_old) then
          update_count = update_count + 1

          body(j,p%out%numobs) = numobs_new

          body(j,p%out%obsvalue) = p%obsvalue(jspot,jlev,jvar)

          body(j,p%out%biascorr) = p%biascorr(jspot,jlev,jvar)

          body(j,p%out%fg_depar) = p%fg_depar(jspot,jlev,jvar)
          body(j,p%out%sumsq_fg_depar) = p%sumsq_fg_depar(jspot,jlev,jvar)

          body(j,p%out%an_depar) = p%an_depar(jspot,jlev,jvar)
          body(j,p%out%sumsq_an_depar) = p%sumsq_an_depar(jspot,jlev,jvar)

          body(j,p%out%fg_error) = p%fg_error(jspot,jlev,jvar)
          body(j,p%out%obs_error) = p%obs_error(jspot,jlev,jvar)
        endif
      enddo

      if (update_count > 0) then
        write(0,*)'%%Updating ',update_count,' body-rows'
        rc = ODB_put(hout, viewname, body, nrows, poolno=jp)
      endif
      deallocate(body)
    endif

    rc = ODB_cancel(hout, viewname, poolno=jp)
  enddo LEVEL_LOOP

  !== Append possible new entries (full levels) to @BODY

  tablename = '@body'
  rc = ODB_getsize(hout, tablename, nrows, ncols, poolno=jp)
  nrows_body = nrows ! Remember this for @HDR offset

  nrows = 0    
  do jspot=1,nspots
    if (new_spot(jspot)) nrows = nrows + nplev
  enddo

  write(0,*)'%% nrows_body, nrows=',nrows_body,nrows

  if (nrows > 0) then
    nra = nrows + mod(nrows+1,2)
    allocate(body(nra, 0:ncols))

    j = 0
    do jspot=1,nspots
      if (.not.new_spot(jspot)) cycle
      do jlev=1,nplev
        j = j + 1
        body(j,p%out%numobs+offset) = p%numobs(jspot,jlev,jvar)

        body(j,p%out%press+offset) = p%plev(jlev)
    
        body(j,p%out%obsvalue+offset) = p%obsvalue(jspot,jlev,jvar)
    
        body(j,p%out%biascorr+offset) = p%biascorr(jspot,jlev,jvar)
    
        body(j,p%out%fg_depar+offset) = p%fg_depar(jspot,jlev,jvar)
        body(j,p%out%sumsq_fg_depar+offset) = p%sumsq_fg_depar(jspot,jlev,jvar)
    
        body(j,p%out%an_depar+offset) = p%an_depar(jspot,jlev,jvar)
        body(j,p%out%sumsq_an_depar+offset) = p%sumsq_an_depar(jspot,jlev,jvar)
    
        body(j,p%out%fg_error+offset) = p%fg_error(jspot,jlev,jvar)
        body(j,p%out%obs_error+offset) = p%obs_error(jspot,jlev,jvar)
      enddo
    enddo

    write(0,*)'%% (@body) nrows, j=',nrows,j

    rc = ODB_put(hout, tablename, body, nrows, poolno=jp) ! Append
    deallocate(body)
  endif

  rc = ODB_swapout(hout, tablename, save=.TRUE., poolno=jp)

  !== Add new entries to @HDR, if necessary

  tablename = '@hdr'
  rc = ODB_getsize(hout, tablename, nrows_tmp, ncols, poolno=jp)

  write(0,*)'%% nrows_tmp, ncols, nrows, nrows/nplev=',nrows_tmp, ncols, nrows, nrows/nplev

  nrows = nrows/nplev

  if (nrows > 0) then
    nra = nrows + mod(nrows+1,2)
    allocate(hdr(nra, 0:ncols))
  
    j = 0
    do jspot=1,nspots
      if (.not.new_spot(jspot)) cycle
      j = j + 1
      hdr(j,p%out%boxid) = jspot
      hdr(j,p%out%lat) = p%lat(jspot)
      hdr(j,p%out%lon) = p%lon(jspot)
      hdr(j,p%out%off2body) = (j - 1) * nplev + nrows_body
      hdr(j,p%out%len2body) = nplev
      hdr(j,p%out%modoro) = p%modoro(jspot) ! The best average obtained so far
    enddo

    write(0,*)'%% (@hdr) nrows, j=',nrows,j

    rc = ODB_put(hout, tablename, hdr, nrows, poolno=jp) ! Append
    deallocate(hdr)
  endif

  rc = ODB_getsize(hout, tablename, nrows, ncols, poolno=jp)
  nrows_hdr = nrows ! Remember this for @DESC offset

  write(0,*)'%% nrows_hdr=',nrows_hdr

  rc = ODB_swapout(hout, tablename, save=.TRUE., poolno=jp)

  !== Finally : update @DESC

  viewname = p%chviewout(1)
  write(0,*)'%%Executing view="'//trim(viewname)//'" ...'
  rc = ODB_select(hout, viewname, nrows, ncols, nra=nra, poolno=jp)

  allocate(desc(nra,0:ncols))
  rc = ODB_get(hout, viewname, desc, nrows, poolno=jp)

  desc(1,p%out%len2hdr) = nrows_hdr
  desc(1,p%out%press_chan_min) = p%press_chan_min(jvar)
  desc(1,p%out%press_chan_max) = p%press_chan_max(jvar)
  if (p%is_satellite) then
    desc(1,p%out%channel_mask) = p%press_chan_mask(jvar)
    desc(1,p%out%pressure_mask) = 0
    desc(1,p%out%ozone_pressure_mask) = 0
  else
    if (p%label == 'SBUV') then
      desc(1,p%out%channel_mask) = 0
      desc(1,p%out%pressure_mask) = 0
      desc(1,p%out%ozone_pressure_mask) = p%press_chan_mask(jvar)
    else
      desc(1,p%out%channel_mask) = 0
      desc(1,p%out%pressure_mask) = p%press_chan_mask(jvar)
      desc(1,p%out%ozone_pressure_mask) = 0
    endif
  endif
  desc(1,p%out%total_min_obsvalue) = p%total_min_obsvalue(jvar)
  desc(1,p%out%total_max_obsvalue) = p%total_max_obsvalue(jvar)
  desc(1,p%out%total_numobs) = total_numobs
  desc(1,p%out%day_mask) = p%day_mask(jvar)

  rc = ODB_put(hout, viewname, desc, nrows, poolno=jp)
  deallocate(desc)

  rc = ODB_cancel(hout, viewname, poolno=jp)

  rc = ODB_swapout(hout, '*', save=.TRUE., poolno=jp)
enddo VAR_LOOP

deallocate(new_spot)

END SUBROUTINE b_update



END MODULE body_module
