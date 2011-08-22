subroutine mflux(geo,ah,bh,zprefer,allfld,readkey,nreadkey,write_gmt)

 use glkind, only: jpim,jprb
 use typez, only: geometry
 use griblist
 use mod_aux, only: rg

 IMPLICIT NONE

 TYPE(geometry), INTENT(IN   ) :: geo
 REAL(KIND=jprb),           INTENT(IN   ) :: ah(0:geo%nlev)
 REAL(KIND=jprb),           INTENT(IN   ) :: bh(0:geo%nlev)
 REAL(KIND=jprb),           INTENT(IN   ) :: zprefer
 INTEGER(KIND=jpim),        INTENT(INOUT) :: nreadkey
 TYPE(grib_api_key),  INTENT(INOUT) :: readkey(nreadkey)
 REAL(KIND=jprb),           INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)
 LOGICAL,        INTENT(IN   ) :: write_gmt

! -----
! parameters
! -----

integer(kind=jpim), parameter :: nulgmt = 11  ! GMT file

!integer(kind=jpim) ::  lnblnk

! -----
! local variables
! -----

integer(kind=jpim) :: jlev, jrof
integer(kind=jpim) :: nx, nx1, nx2, nz, nz1, nz2
integer(kind=jpim) :: ndgl, ndlon, nflevg, nmsmax, nsmax, nsefre,nulout

real(kind=jprb) :: edely, ely
real(kind=jprb) :: zcodil, zclopo, zslapo, zslopo
real(kind=jprb) :: vah(0:geo%nlev)
real(kind=jprb) :: vbh(0:geo%nlev)

character(len =  2) :: cxunit='', czunit=''
character(len = 20) :: csuff ='.gmt'
character(len = 80) :: cfile_fa, cfile_nam, cpref = 'data_'
character(len = 80) :: cfmt1 = 'f5.1', cfmt2e, cfmt2f, cfmtx, cfmtz

logical :: lnhdyn, lzoom
logical :: lerfa, limst, lnomf, llg

TYPE(grib_api_key) :: key

! -----
! local arrays
! -----

integer(kind=jpim) :: ifax(20)

real(kind=jprb) :: vc    (  geo%nlev)
real(kind=jprb) :: vdelb (  geo%nlev)

! arrays for spectral computations
real(kind=8), allocatable :: trigs (:)
real(kind=8), allocatable :: zspec (:)
real(kind=8), allocatable :: zspecm(:)

! 1D gridpoint fields
real(kind=8), allocatable :: zorog (:)
real(kind=8), allocatable :: zorogm(:)
real(kind=jprb), allocatable :: zpim_s(:)
real(kind=jprb), allocatable :: zx    (:)

! 2D gridpoint fields
real(kind=jprb), allocatable :: zdelp  (:, :)
real(kind=jprb), allocatable :: zrdelp (:, :)
real(kind=jprb), allocatable :: zlnpr  (:, :)
real(kind=jprb), allocatable :: zalph  (:, :)
real(kind=jprb), allocatable :: zrtgr  (:, :)
real(kind=jprb), allocatable :: zrpref (:, :)
real(kind=jprb), allocatable :: zrpp   (:, :)
real(kind=jprb), allocatable :: zcp    (:, :)
real(kind=jprb), allocatable :: zr     (:, :)
real(kind=jprb), allocatable :: zkap   (:, :)
real(kind=jprb), allocatable :: zrt    (:, :)
real(kind=jprb), allocatable :: ztheta (:, :)
real(kind=jprb), allocatable :: zvvel  (:, :)
real(kind=jprb), allocatable :: zphi_h (:, :)
real(kind=jprb), allocatable :: zphil_h(:, :)
real(kind=jprb), allocatable :: zphim_h(:, :)
real(kind=jprb), allocatable :: zphi_f (:, :)
real(kind=jprb), allocatable :: zpi_h  (:, :)
real(kind=jprb), allocatable :: zpi_f  (:, :)
real(kind=jprb), allocatable :: zp     (:, :)
real(kind=jprb), allocatable :: zq     (:, :)
real(kind=jprb), allocatable :: zqi    (:, :)
real(kind=jprb), allocatable :: zql    (:, :)
real(kind=jprb), allocatable :: zqr    (:, :)
real(kind=jprb), allocatable :: zqs    (:, :)
real(kind=jprb), allocatable :: zqg    (:, :)
real(kind=jprb), allocatable :: zt     (:, :)
real(kind=jprb), allocatable :: zu     (:, :)
real(kind=jprb), allocatable :: zv     (:, :)
real(kind=jprb), allocatable :: zvm    (:, :)
real(kind=jprb), allocatable :: zpd    (:, :)
real(kind=jprb), allocatable :: zvd    (:, :)
real(kind=jprb), allocatable :: zvd_hy (:, :)
real(kind=jprb), allocatable :: zw     (:, :)
real(kind=jprb), allocatable :: zw_hy  (:, :)
real(kind=jprb), allocatable :: zz_h   (:, :)
real(kind=jprb), allocatable :: zz_f   (:, :)

! Copy from geo

  ndgl    = geo%nlat 
  nflevg  = geo%nlev 
! domain size and increment [m]
  ely     = geo%dlat * geo%nlat
  edely   = geo%dlat
  nsmax   = geo%truncy

  nx1 = 1
  nx2 = ndgl
  nz1 = 1
  nz2 = nflevg
  
  nulout = 20


! size of zoomed area
nx = nx2 - nx1 + 1
nz = nz2 - nz1 + 1

! -----
! set up geometry
! -----

! vertical parameters
vah(0:nflevg) = ah(0:nflevg)       !*zprefer
vbh(0:nflevg) = bh(0:nflevg)

do jlev = 1, nflevg
  vc   (jlev) = vah(jlev) * vbh(jlev - 1) - vah(jlev - 1)*vbh(jlev)
  vdelb(jlev) = vbh(jlev) - vbh(jlev - 1)
enddo

! -----
! set up for spectral computations
! -----

! dimension for spectral arrays
nsefre = 4*(nsmax + 1)

! allocate auxiliary arrays
allocate(trigs (ndgl))
allocate(zspec (nsefre))
allocate(zspecm(nsefre))

! compute factors of ndgl and trigonometric functions for FFT
call set99(trigs, ifax, ndgl)

! -----
! determine lnhdyn
! -----

key%shortname=212
key%level=001
key%levtype='hybrid'

CALL soft_check_key(key,readkey,nreadkey)

lnhdyn = ( key%pos /= -1 )

! -----
! set up necessary module variables
! -----

call setup_aux(nulout, ndgl, nflevg, nsefre, nsmax,  &
  &  ely, edely, lnhdyn)

! -----
! allocate gridpoint fields
! -----

allocate(zorog (ndgl))
allocate(zorogm(ndgl))
allocate(zpim_s(ndgl))
allocate(zx    (ndgl))

allocate(zphi_f (ndgl,   nflevg))
allocate(zphi_h (ndgl, 0:nflevg))
allocate(zphil_h(ndgl, 0:nflevg))
allocate(zphim_h(ndgl, 0:nflevg))
allocate(zpi_f  (ndgl,   nflevg))
allocate(zpi_h  (ndgl, 0:nflevg))
allocate(zp     (ndgl,   nflevg))
allocate(zq     (ndgl,   nflevg))
allocate(zt     (ndgl,   nflevg))
allocate(zu     (ndgl,   nflevg))
allocate(zv     (ndgl,   nflevg))
allocate(zvm    (ndgl,   nflevg))
allocate(zz_f   (ndgl,   nflevg))
allocate(zz_h   (ndgl, 0:nflevg))

if ( lnhdyn ) then
  allocate(zpd(ndgl, nflevg))
  allocate(zvd(ndgl, nflevg))
endif

! -----
! Copy values from allfld
! -----

!
! Surface geopotential
!

key%shortname = 006 
key%level = 000 
key%levtype = 'surface' 

CALL soft_check_key(key,readkey,nreadkey)
zphi_h(:,nflevg) = allfld(1,:,key%pos)

!
! Surface pressure
!

key%shortname = 001 
key%level = 000 
key%levtype = 'surface' 

CALL soft_check_key(key,readkey,nreadkey)
zpi_h(:,nflevg) = allfld(1,:,key%pos)

! compute derivative of surface pressure pi_S
call real2spec(trigs, ifax, zpi_h(:, nflevg), zspec)
call specder(zspec, zspecm)
call spec2real(trigs, ifax, zspecm, zpim_s)

zorog(:) = zphi_h(:, nflevg)/rg

! compute derivative of orography
call real2spec(trigs, ifax, zorog, zspec)
call specder(zspec, zspecm)
call spec2real(trigs, ifax, zspecm, zorogm)

! loop through vertical levels
key%levtype = 'hybrid'
do jlev = 1, nflevg
 
  key%level = jlev

  ! specific humidity
  key%shortname = 051
  CALL soft_check_key(key,readkey,nreadkey)
  zq(:,jlev) = allfld(1,:,key%pos)
  

  ! temperature
  key%shortname = 011
  CALL soft_check_key(key,readkey,nreadkey)
  zt(:,jlev) = allfld(1,:,key%pos)

  ! u wind
  key%shortname = 0'u'
  CALL soft_check_key(key,readkey,nreadkey)
  zu(:,jlev) = allfld(1,:,key%pos)

  ! v wind
  key%shortname = 0'v'
  CALL soft_check_key(key,readkey,nreadkey)
  zv(:,jlev) = allfld(1,:,key%pos)
  call real2spec(trigs, ifax, zv(:,jlev), zspec)

  ! compute horizontal divergence
  call specder(zspec, zspecm)
  call spec2real(trigs, ifax, zspecm, zvm(:, jlev))

  ! NH fields
  if ( lnhdyn ) then

    ! non-hydrostatic pressure departure p - pi
     key%shortname = 212
     CALL soft_check_key(key,readkey,nreadkey)
     zpd(:,jlev) = allfld(1,:,key%pos)

    ! unscaled vertical divergence -g.dw
     key%shortname = 213
     CALL soft_check_key(key,readkey,nreadkey)
     zvd(:,jlev) = allfld(1,:,key%pos)

  endif

enddo


! -----
! diagnose additional fields
! -----

! allocate auxiliary 2D arrays
allocate(zdelp (ndgl,   nflevg))
allocate(zrdelp(ndgl,   nflevg))
allocate(zlnpr (ndgl,   nflevg))
allocate(zalph (ndgl,   nflevg))
allocate(zrtgr (ndgl,   nflevg))
allocate(zrpref(ndgl,   nflevg))
allocate(zrpp  (ndgl,   nflevg))
allocate(zqi   (ndgl,   nflevg))
allocate(zql   (ndgl,   nflevg))
allocate(zqr   (ndgl,   nflevg))
allocate(zqs   (ndgl,   nflevg))
allocate(zqg   (ndgl,   nflevg))
allocate(zcp   (ndgl,   nflevg))
allocate(zr    (ndgl,   nflevg))
allocate(zkap  (ndgl,   nflevg))
allocate(zrt   (ndgl,   nflevg))
allocate(ztheta(ndgl,   nflevg))
allocate(zvvel (ndgl,   nflevg))
allocate(zvd_hy(ndgl,   nflevg))
allocate(zw_hy (ndgl, 0:nflevg))

if ( lnhdyn ) then
  allocate(zw(ndgl, 0:nflevg))
endif

! half level pressure pi
call gppreh(ndgl, 1, ndgl, nflevg, vah, vbh, zpi_h)

! auxiliary arrays
call gpxyb(ndgl, 1, ndgl, nflevg, vdelb, vc, zpi_h, zdelp, zrdelp,  &
  &  zlnpr, zalph, zrtgr, zrpref, zrpp)

! full level pressure pi
call gppref(ndgl, 1, ndgl, nflevg, vah, vbh, zalph, zpi_h, zpi_f)

! true pressure p
if ( lnhdyn ) then
  zp(:, :) = zpd(:, :) + zpi_f(:, :)
else
  zp(:, :) = zpi_f(:, :)
endif

! R and cp
zqi(:, :) = 0.0_jprb
zql(:, :) = 0.0_jprb
zqr(:, :) = 0.0_jprb
zqs(:, :) = 0.0_jprb
zqg(:, :) = 0.0_jprb
call gprcp(ndgl, 1, ndgl, nflevg, zq, zqi, zql, zqr, zqs, zqg,  &
  &  zcp, zr, zkap)

! RT
zrt(:, :) = zr(:, :)*zt(:, :)

! potential temperature
call gptet(ndgl, 1, ndgl, nflevg, zp, zt, zkap, ztheta)

if ( lnhdyn ) then

  ! reduced NH pressure departure (p - pi)/pi
  zpd(:, :) = zpd(:, :)/zpi_f(:, :)

  ! reduced gas constant R*pi/p
  zr(:, :) = zr(:, :)*zpi_f(: ,:)/zp(:, :)

endif

! geopotential (half and full level)
call gpgeo(ndgl, 1, ndgl, nflevg, zphi_h, zphi_f, zt, zr, zlnpr, zalph)

! -----

! hydrostatic true vertical divergence

! grad(phi) on half levels
zphil_h(:, :) = 0.0_jprb
do jlev = 0, nflevg
  call real2spec(trigs, ifax, zphi_h(:, jlev), zspec)
  call specder(zspec, zspecm)
  call spec2real(trigs, ifax, zspecm, zphim_h(:, jlev))
enddo

! omega/pi (array zvvel)
call vvel(vbh, vdelb, zpim_s, zv, zvm,  &
  &  zdelp, zrdelp, zlnpr, zalph, zrtgr, zrpref, zvvel)

! vertical divergence
call gpverdia(ndgl, 1, ndgl, zu, zv, zvm, zvvel, zphil_h, zphim_h,  &
  &  zlnpr, zalph, zrt, zkap, zvd_hy)

! -----

! hydrostatic vertical velocity at surface (surface horizontal wind 
! assumed the same as on lowest full level)
zw_hy(:, nflevg) = zv(:, nflevg)*zorogm(:)

! hydrostatic vertical velocity
do jlev = nflevg, 1, -1
  zw_hy(:, jlev - 1) = zw_hy(:, jlev) +  &
    &  zvd_hy(:, jlev)*(zphi_h(:, jlev - 1) - zphi_h(:, jlev))/rg
enddo

if ( lnhdyn ) then

  ! non-hydrostatic vertical velocity
  zw(:, nflevg) = zw_hy(:, nflevg)
  do jlev = nflevg, 1, -1
    zw(:, jlev - 1) = zw(:, jlev) + zvd(:, jlev)/rg
  enddo

  ! true vertical divergence
  do jlev = 1, nflevg
    zvd(:, jlev) = zvd(:, jlev)/(zphi_h(:, jlev - 1) - zphi_h(:, jlev))
  enddo

endif

! -----
key%levtype='hybrid'
do jlev=1,nflevg
   key%level=jlev

   key%shortname=212
   CALL soft_check_key(key,readkey,nreadkey)
   allfld(1,:,key%pos) = zpd(:,jlev)

   key%shortname=213
   CALL soft_check_key(key,readkey,nreadkey)
   allfld(1,:,key%pos) = zvd(:,jlev)

   key%shortname=040
   CALL soft_check_key(key,readkey,nreadkey)
   allfld(1,:,key%pos) = zw(:,jlev)

enddo


IF ( write_gmt ) THEN

! x-coordinate
if ( cxunit == '' ) then

  do jrof = 1, ndgl
    zx(jrof) = jrof
  enddo

elseif ( cxunit == 'm' ) then

  do jrof = 1, ndgl
    zx(jrof) = (jrof - 1)*edely
  enddo

elseif ( cxunit == 'km' ) then

  do jrof = 1, ndgl
    zx(jrof) = (jrof - 1)*edely/1000._jprb
  enddo

endif

! -----
czunit = 'm'

! z-coordinate
if ( czunit == '' ) then

  do jrof = 1, ndgl
    zz_h(jrof, 0) = 0._jprb
    do jlev = 1, nflevg
      zz_h(jrof, jlev) = real(jlev)
      zz_f(jrof, jlev) = real(jlev)
    enddo
  enddo

elseif ( czunit == 'm' ) then

  zz_h = zphi_h/rg
  zz_f = zphi_f/rg

elseif ( czunit == 'km' ) then

  zz_h = zphi_h/(1000._jprb*rg)
  zz_f = zphi_f/(1000._jprb*rg)

endif

! -----
! write results into ascii files
! -----
! create format strings
  cfmtx = 'f5.1'
  cfmtz = 'en13.3e2'


write(cfmt2e, '(5a)') '(', cfmtx(1:len_trim(cfmtx)), ', 1x,  &
  &  ', cfmtz(1:len_trim(cfmtz)), ', 1x, es12.5)'
write(cfmt2f, '(5a)') '(', cfmtx(1:len_trim(cfmtx)), ', 1x,  &
  &  ', cfmtz(1:len_trim(cfmtz)), ', 1x, f12.4)'


! 1D fields

! surface pressure pi_S
call write_1d(nulgmt, cpref, 'pi_S', csuff, cfmt1,  &
  &  zpi_h(nx1:nx2, nflevg), zx(nx1:nx2), nx)

! orography
call write_1d(nulgmt, cpref, 'orog', csuff, cfmt1,  &
  &  zorog(nx1:nx2), zx(nx1:nx2), nx)

! derivative of orography
call write_1d(nulgmt, cpref, 'orogm', csuff, cfmt1,  &
  &  zorogm(nx1:nx2), zx(nx1:nx2), nx)

! 2D fields

! true pressure p
call write_2d(nulgmt, cpref, 'p', csuff, cfmt2f,  &
  &  zp(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! specific humidity
call write_2d(nulgmt, cpref, 'q', csuff, cfmt2e,  &
  &  zq(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! temperature
call write_2d(nulgmt, cpref, 'T', csuff, cfmt2f,  &
  &  zt(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! potential temperature
call write_2d(nulgmt, cpref, 'theta', csuff, cfmt2f,  &
  &  ztheta(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! u wind
call write_2d(nulgmt, cpref, 'u', csuff, cfmt2f,  &
  &  zu(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! v wind
call write_2d(nulgmt, cpref, 'v', csuff, cfmt2f,  &
  &  zv(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! hydrostatic true vertical divergence dw/dz
call write_2d(nulgmt, cpref, 'vd_HY', csuff, cfmt2e,  &
  &  zvd_hy(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
  &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

! hydrostatic vertical velocity w
call write_2d(nulgmt, cpref, 'w_HY', csuff, cfmt2e,  &
  &  zw_hy(nx1:nx2, nz1 - 1:nz2), zx(nx1:nx2),  &
  &  zz_h (nx1:nx2, nz1 - 1:nz2), nx, nz + 1)

if ( czunit == '' ) then

  ! altitude of full levels
  call write_2d(nulgmt, cpref, 'z_f', csuff, cfmt2f,  &
    &  zphi_f(nx1:nx2, nz1:nz2)/rg, zx(nx1:nx2),  &
    &  zz_f  (nx1:nx2, nz1:nz2), nx, nz)

  ! altitude of half levels
  call write_2d(nulgmt, cpref, 'z_h', csuff, cfmt2f,  &
    &  zphi_h(nx1:nx2, nz1 - 1:nz2)/rg, zx(nx1:nx2),  &
    &  zz_h  (nx1:nx2, nz1 - 1:nz2), nx, nz + 1)

endif

if ( lnhdyn ) then

  ! non-hydrostatic pressure departure (p - pi)/pi
  call write_2d(nulgmt, cpref, 'pd', csuff, cfmt2e,  &
    &  zpd(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
    &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

  ! non-hydrostatic true vertical divergence dw/dz
  call write_2d(nulgmt, cpref, 'vd_NH', csuff, cfmt2e,  &
    &  zvd(nx1:nx2, nz1:nz2), zx(nx1:nx2),  &
    &  zz_f(nx1:nx2, nz1:nz2), nx, nz)

  ! non-hydrostatic vertical velocity w
  call write_2d(nulgmt, cpref, 'w_NH', csuff, cfmt2e,  &
    &  zw  (nx1:nx2, nz1 - 1:nz2), zx(nx1:nx2),  &
    &  zz_h(nx1:nx2, nz1 - 1:nz2), nx, nz + 1)

endif

ENDIF

! -----
! deallocate auxiliary arrays
! -----

deallocate(trigs, zspec, zspecm)
deallocate(zpim_s)
deallocate(zdelp, zrdelp, zlnpr, zalph, zrtgr, zrpref, zrpp, zvvel)
deallocate(zqi, zql, zqr, zqs, zqg)
deallocate(zcp, zr, zkap, zphil_h, zphim_h, zrt, zvm)

! -----

! -----
! deallocate gridpoint fields
! -----

deallocate(zorog, zorogm, zx)
deallocate(zphi_f, zphi_h, zpi_f, zpi_h)
deallocate(zp, zq, zt, zu, zv, zvd_hy, zw_hy, ztheta)
deallocate(zz_f, zz_h)

if ( lnhdyn ) then
  deallocate(zpd, zvd, zw)
endif

! -----

! successful end
return

end subroutine mflux

