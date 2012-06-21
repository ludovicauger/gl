PROGRAM gensatim

!
! This program
!   - reads model data
!   - reads a geostationary satellite GRIB image
!   - simulates the FIR (first infrared band) and WV (water vapour band) images with RTTOV
!   - saves the computation in GRIB
!
! The product comes with no guaranty for zenith angles > 60 deg :
!     - The training dataset of RTTOV does not include those angles
!     - The error of the cloud overlap scheme anyway increases with angle
!
! Initial version : 	
!		F. Chevallier	October 2002
!
! Modifications   :
!

USE PARKIND1  ,ONLY : JPIT     ,JPIM     ,JPRB     ,JPRM

USE MOD_CPARAM , ONLY : &
  ! imported parameters:
  jpnsat ,&     ! total max sats to be used
  jplev  ,&     ! no. of pressure levels
  jpnav  ,&     ! no. of profile variables
  jpnsav ,&     ! no. of surface air variables
  jpnssv ,&     ! no. of skin variables
  jpncv  ,&     ! no. of cloud variables
  jppf   ,&     ! max no. profiles
  jpch   ,&     ! max. no. of tovs channels
  jpchpf        ! max no. of profs * chans used

IMPLICIT NONE

!
! Parameters
!

!INTEGER_M, PARAMETER    :: nbits_sto = 16          !no. of bits per output data value (< 32)
!INTEGER_M, PARAMETER    :: nbits_sto = 8           !no. of bits per output data value (< 32)
 INTEGER(KIND=JPIM), PARAMETER    :: nbits_sto = 10          !no. of bits per output data value (< 32)
!
INTEGER(KIND=JPIM), PARAMETER    :: nchan = 2               !no. of channels to be processed
INTEGER(KIND=JPIM), PARAMETER    :: nsatident = 15
REAL(KIND=JPRB), PARAMETER       :: default = 145._JPRB   !default value for Tbs
INTEGER(KIND=JPIM), PARAMETER    :: iwmoident(nsatident) = &
    (/ 50, 51, 52, 53, 54, 150, 151, 152, 250, 251, 252, 253, 254, 255, 256 /)  !WMO ID
INTEGER(KIND=JPIM), PARAMETER    :: iplatdent(nsatident) = &
    (/  3,  3,  3,  3,  3,   5,   5,   5,   4,   4,   4,   4,   4,   4,   4/)   !RTTOV platform ID
INTEGER(KIND=JPIM), PARAMETER    :: isatident(nsatident) = &
    (/  3,  4,  5,  6,  7,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12 /)  !RTTOV satellite ID
INTEGER(KIND=JPIM), PARAMETER    :: instrdent(nsatident) = &
    (/ 20, 20, 20, 20, 20,  24,  24,  24,  23,  23,  23,  23,  23,  23,  23 /)  !RTTOV instrument ID
INTEGER(KIND=JPIM), PARAMETER    :: ichanwv  (nsatident) = &
    (/  1,  1,  1,  1,  1,   3,   3,   3,   2,   2,   2,   2,   2,   2,   2 /)  !RTTOV index for WV channel
INTEGER(KIND=JPIM), PARAMETER    :: ichanfir (nsatident) = &
    (/  2,  2,  2,  2,  2,   2,   2,   2,   4,   4,   4,   4,   4,   4,   4 /)  !RTTOV index for FIR channel
INTEGER(KIND=JPIM), PARAMETER    :: inumchan (nsatident) = &
    (/  2,  2,  2,  2,  2,   3,   3,   3,   4,   4,   4,   4,   4,   4,   4 /)  !Number of RTTOV channels
!
REAL(KIND=JPRB), PARAMETER       :: maxangl = 65._JPRB    ! maximum zenith angle to be processed by RTTOVCLD
REAL(KIND=JPRB), PARAMETER       :: prd  = 6378.170_JPRB  ! earth equatorial radius (km)
REAL(KIND=JPRB), PARAMETER       :: thepwp2 = 0.1715_JPRB !from IFS tiles

!
! Local variables
!

! Variables for GRIB
INTEGER(KIND=JPIM) :: isec0(2),isec1(512),isec2(1024),isec3(2),isec4(512)
INTEGER(KIND=JPIM) :: ibytes(512)
INTEGER(KIND=JPIM) :: isec1_m(512), isec2_m(1024), isec1_o(512)
INTEGER(KIND=JPIM) :: jpack_im, jpack_mo
INTEGER(KIND=JPIM) :: kleng, jelmt, klenp, kbyt
INTEGER(KIND=JPIM) :: lenout, kword, ierr
INTEGER(KIND=JPIM) :: iret, lenght1, lenght2
INTEGER(KIND=JPIM) :: nfrequencies,nchannels,nbtout
REAL(KIND=JPRM)    :: zsec2(512),zsec3(2)
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:) :: inbuff
REAL(KIND=JPRM),    ALLOCATABLE, DIMENSION(:) :: ztmp
EXTERNAL  :: E_DEF_X
INTEGER(KIND=JPIM) :: E_DEF_X

! Variables for image
INTEGER(KIND=JPIM) :: status, satproj2geo
REAL(KIND=JPRB)    :: zlon, zlat
REAL(KIND=JPRB)    :: satlon, satlat, satalt
REAL(KIND=JPRM), ALLOCATABLE, DIMENSION(:,:)          :: ztbsim
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:)         :: itbsim
INTEGER(KIND=JPIT), ALLOCATABLE, DIMENSION(:)         :: itbobs
CHARACTER(len=1)  :: cc

! Model variables
INTEGER(KIND=JPIM)                                 :: nvar      !Number of model variables
INTEGER(KIND=JPIM)                                 :: klevm     !no. of model levels
REAL(KIND=JPRM), ALLOCATABLE, DIMENSION(:,:)       :: zmod      !model values
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:)      :: index, index2
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)         :: zt, zq, zo3, zclfr, zlwc, ziwc
REAL(KIND=JPRB), DIMENSION(jplev)                  :: ztint, zqint, zo3int
REAL(KIND=JPRB)                                    :: z2d, z2t, zpsurf, zskt, z10u, z10v, zswvl1, zlsm
REAL(KIND=JPRB)                                    :: zws, zea, zlnsp, z2q
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)         :: aam, bbm
REAL(KIND=JPRB)                                    :: vaprs, t

!RTTOV variables
REAL(KIND=JPRB), ALLOCATABLE     :: zangl(:),zangs(:),zangsa(:),zanga(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zgrody(:,:)
REAL(KIND=JPRB), ALLOCATABLE     :: zav(:,:,:),zsav(:,:),zssv(:,:),zemis(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zrad(:),zradcld(:), ztb(:), ztbcld(:)
REAL(KIND=JPRB), ALLOCATABLE     :: ztau(:,:),ztausfc(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zcvm(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE     :: zap(:,:), zaph(:,:)
REAL(KIND=JPRB), ALLOCATABLE     :: zradov(:,:), zcldemis(:,:)
REAL(KIND=JPRB), ALLOCATABLE     :: zait(:,:), zais(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE,  DIMENSION(:) :: iprof
INTEGER(KIND=JPIM), DIMENSION(jpch,jpnsat) :: ivch
INTEGER(KIND=JPIM), ALLOCATABLE  :: kprof(:), kchan(:), ksurf(:), ifail(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE  :: knch(:)
REAL(KIND=JPRB), DIMENSION(jplev)     :: ztmin, ztmax, zqmin, zqmax, zozmin, zozmax
REAL(KIND=JPRB), DIMENSION(jplev)     :: zxpres
INTEGER(KIND=JPIM) :: ksat
INTEGER(KIND=JPIM) :: klenpf, knpf, knchpf
INTEGER(KIND=JPIM) :: kiu1, kpchus, kpnav, kpnsav, kpnssv, kpncv
INTEGER(KIND=JPIM) :: kppf, kpnsat, kplev, kpch
INTEGER(KIND=JPIM), DIMENSION(nchan)                          :: lchan

INTEGER(KIND=JPIM)                                            :: nrttovid
INTEGER(KIND=JPIM), DIMENSION(1)                              :: satcoef
INTEGER(KIND=JPIM), DIMENSION(1)                              :: platform
INTEGER(KIND=JPIM), DIMENSION(1)                              :: satellite
INTEGER(KIND=JPIM), DIMENSION(1)                              :: instrument
INTEGER(KIND=JPIM), DIMENSION(1)                              :: numchans

!Other
INTEGER(KIND=JPIM) :: iatm, i, j, iwmo
INTEGER(KIND=JPIM) :: ichan, irec, nrec, icol, ili, ncol, nli
INTEGER(KIND=JPIM) :: ilon, ilat, istart, istop, istep
INTEGER(KIND=JPIM) :: ifile, ivar, igl
INTEGER(KIND=JPIM) :: inproc,imyproc
REAL(KIND=JPRB)    :: zloni, zlati, zlato

LOGICAL :: firstcall

! --- FORMULA FUNCTION FOR VAPOR PRESSURE [hPa] AT GIVEN T [K]
vaprs(t) = 6.1121 * EXP((17.502*t-4780.8463)/(t-32.19))

!
! Get number of model levels
!

READ(*,*) klevm
nvar = 8+6*klevm   

!
! Allocate corresponding arrays
!

ALLOCATE(aam(klevm+1))
ALLOCATE(bbm(klevm+1))
ALLOCATE(zt(klevm))
ALLOCATE(zq(klevm))
ALLOCATE(zo3(klevm))
ALLOCATE(zclfr(klevm))
ALLOCATE(zlwc(klevm))
ALLOCATE(ziwc(klevm))

!
! Read model data
!

CALL pbopen (ifile, 'gribfld',  'r',ierr)
IF (ierr /= 0) STOP 'PBOPEN FAILED model fields'

!find out array size
CALL pbsize(ifile, ierr)
IF (ierr < 0) STOP 'PBSIZE FAILED model fields'

jpack_mo = ierr
ALLOCATE(zmod(jpack_mo,nvar))
ALLOCATE(ztmp(jpack_mo))
ALLOCATE(inbuff(jpack_mo))
ALLOCATE(index(jpack_mo))

klenp = jpack_mo
kleng = jpack_mo * jpim

DO ivar = 1, nvar
  CALL pbgrib (ifile,inbuff,kleng,lenout,ierr)
  IF (ierr /= 0 ) STOP 'PBGRIB FAILED model fields'
  ierr = 1
  CALL gribex (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,ztmp, &
     klenp,inbuff,kleng,kword,'D',ierr)
  IF (ierr > 0.) THEN
    write(*,*) " INPUT FILE IERR= ", ierr
    STOP 'DECODE model fields'
  ENDIF
  SELECT CASE ( isec1(6) )
    CASE( 130 )
      i = 0*klevm + isec1(8)
    CASE( 133 )
      i = 1*klevm + isec1(8)
    CASE( 203 )
      i = 2*klevm + isec1(8)
    CASE( 248 )
      i = 3*klevm + isec1(8)
    CASE( 246 )
      i = 4*klevm + isec1(8)
    CASE( 247 )
      i = 5*klevm + isec1(8)
    CASE( 152 )
      i = 6*klevm + 1
    CASE( 172 )
      i = 6*klevm + 2
    CASE( 235 )
      i = 6*klevm + 3
    CASE( 165 )
      i = 6*klevm + 4
    CASE( 166 )
      i = 6*klevm + 5
    CASE( 167 )
      i = 6*klevm + 6
    CASE( 168 )
      i = 6*klevm + 7
    CASE( 039 )
      i = 6*klevm + 8
    CASE DEFAULT
      STOP 'ERROR IN INPUT MODEL GRIB FILE'
  END SELECT
  zmod(:,i) = ztmp(:)
  !get eta coefficients + save sections 1 and 2
  IF (ivar == 1) THEN
    aam(1:klevm+1) = zsec2(11:10+klevm+1)
    bbm(1:klevm+1) = zsec2(10+klevm+2:10+2*klevm+2)
    isec1_m(:) = isec1(:)
    isec2_m(:) = isec2(:)
  ENDIF
ENDDO

DEALLOCATE(inbuff)
CALL pbclose(ifile,ierr)

!
! Read GRIB image
!

CALL pbopen (ifile, 'gribimg',  'r',ierr)
IF (ierr /= 0) STOP 'PBOPEN FAILED for initial image'

!find out array size
CALL pbsize(ifile, ierr)
IF (ierr < 0) STOP 'PBSIZE FAILED for initial image'

jpack_im = ierr
ALLOCATE(itbobs(jpack_im))
ALLOCATE(itbsim(jpack_im))
ALLOCATE(inbuff(jpack_im))

klenp = jpack_im
kleng = jpack_im * jpit

ierr = 1
CALL pbgrib (ifile,inbuff,kleng,lenout,ierr)
IF (ierr /= 0 ) STOP 'PBGRIB FAILED for initial image'

ierr = 1
!Decode sections 0, 1, 2 and the integer part of section 4 only
CALL gribex (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,itbobs, &
     klenp,inbuff,kleng,kword,'J',ierr)
!
IF (ierr > 0.) THEN
  write(*,*) " INPUT FILE IERR= ", ierr
  STOP 'DECODE initial image'
ENDIF

isec1_o(:) = isec1(:)

CALL pbclose(ifile,ierr)
DEALLOCATE(itbobs)
DEALLOCATE(inbuff)

satlon = isec2(5) * 1.e-3_JPRB
satlat = isec2(4) * 1.e-3_JPRB
satalt = isec2(14) * 1.e-6_JPRB * prd - prd

IF (isec1(7) == 52) THEN
  isec2(7) = isec2(7) * 0.5_JPRB
  isec2(8) = isec2(8) * 0.5_JPRB
  isec2(9)  = isec2(9) * 0.5_JPRB
  isec2(10) = isec2(10) * 0.5_JPRB
  WRITE(*,*) 'Force isec2 for Meteosat-5'
ENDIF

!
! Initialisations and allocations for RTTVI/RTTOV
!

iwmo = isec1(7)
iloop : DO i = 1, nsatident
  IF ( iwmo == iwmoident(i) ) THEN
    nrttovid = 1
    satcoef(1) = 1
    platform(1) = iplatdent(i)
    satellite(1) = isatident(i)
    instrument(1) = instrdent(i)
    numchans(1) = inumchan(i)
    lchan(1) = ichanfir(i)
    lchan(2) = ichanwv(i)
    WRITE(*,*) iwmo,platform(1),satellite(1),instrument(1),nchan
    EXIT iloop
  ELSE IF (i == nsatident) THEN
    WRITE(*,*) 'WMO SATELLITE ID : ',iwmo
    STOP 'GRIB WMO SATELLITE ID NOT FOUND'
  ENDIF
ENDDO iloop

!knpf = jppf
knpf = 1
knchpf = knpf * nchan
klenpf = jplev
kpnav = jpnav
kpnsav = jpnsav
kpnssv = jpnssv
kpncv = jpncv
kiu1 = 0

ALLOCATE(ksurf(knpf))
ALLOCATE(knch(knpf))
ALLOCATE(iprof(knpf))
ALLOCATE(kprof(knchpf))
ALLOCATE(kchan(knchpf))
ALLOCATE(ifail(knpf,jpnsat))
ALLOCATE(zemis(knchpf))
ALLOCATE(zav(jplev,jpnav,knpf))
ALLOCATE(zsav(jpnsav,knpf))
ALLOCATE(zssv(jpnssv,knpf))
ALLOCATE(ztau(knchpf,jplev))
ALLOCATE(ztausfc(knchpf))
ALLOCATE(ztb(knchpf))
ALLOCATE(ztbcld(knchpf))
ALLOCATE(zrad(knchpf))
ALLOCATE(zradcld(knchpf))
ALLOCATE(zgrody(6,knpf))
ALLOCATE(zangl(knpf))
ALLOCATE(zanga(knpf))
ALLOCATE(zangs(knpf))
ALLOCATE(zangsa(knpf))
ALLOCATE(zcvm(knpf,klevm,4))
ALLOCATE(zap(knpf,klevm))
ALLOCATE(zaph(knpf,klevm+1))
ALLOCATE(zradov(knchpf,2*klevm+2))
ALLOCATE(zcldemis(knchpf,klevm))
ALLOCATE(zait(knchpf,klevm+1))
ALLOCATE(zais(knchpf,klevm+1))

zangs(:) = 0.0_JPRB
zangsa(:) = 0.0_JPRB
zanga(:) = 0.0_JPRB
zgrody(:,:) = 0.0_JPRB

knch(:) = nchan
ivch(1,1) = lchan(1)
ivch(2,1) = lchan(2)

!
! Get RTTOV Coeffs
!
inproc=1
imyproc=1
CALL rttvi(                                             &
  inproc,imyproc,                                       &
  ierr, kppf, kpnsat, kplev, kpch, kpchus,              &
  kpnav, kpnsav, kpnssv, kpncv,                         &
  nrttovid,satcoef,platform,satellite,instrument,numchans, &
  zxpres, ztmin, ztmax, zqmin, zqmax, zozmin, zozmax,   &
  ivch, kiu1)

IF (ierr /= 0 ) THEN
  write (*,*) 'RTTVI : ierr =',ierr
  STOP
ENDIF

!Pa -> hPa
 zxpres(:) = zxpres(:) * 0.01_JPRB

!
! Loop over all profiles
!

nli  = isec2(2)
ncol = isec2(3)
nrec = nli * ncol
igl = isec2_m(3)
zlato = float(isec2_m(4))*0.001_JPRB
zlati = -2._JPRB*zlato/float(igl-1)
ALLOCATE(ztbsim(jpack_im,nchan))
ztbsim(:,:) = default
index(:) = 0
ALLOCATE(index2(nrec))
index2(:) = 0
iprof(:) = 0
iatm = 0
istart = 1
istop  = nrec
istep = 1
firstcall = .TRUE.
irec_loop : DO irec = istart, istop, istep
  ili  = (irec-1) / nli + 1
  icol = irec - nli * (ili - 1)
  status = satproj2geo(isec2,icol,ili,zlon,zlat)
  IF (status == 0) THEN

!Find the corresponding model grid point
    IF (zlon < 0.) zlon = 360._JPRB+zlon
    ilat = nint((zlat - zlato)/zlati+1)
    ilat = min(max(1,ilat),igl)
    ilon = isec2_m(22+ilat)
    zloni = 360._JPRB/float(ilon)
    ilon = nint(zlon/zloni+1)
    ilon = min(ilon,isec2_m(22+ilat))
    jelmt = 0
    IF (ilat > 1) THEN
      DO j = 1, ilat-1
        jelmt = jelmt + isec2_m(22+j)
      ENDDO
    ENDIF
    jelmt = jelmt + ilon

!
! Check if profile has been already used
!
     IF (index(jelmt) > 0) THEN
       index2(irec) =  index( jelmt )
       CYCLE irec_loop
     ELSE
       index2(irec) =  irec
       index(jelmt) =  irec
     ENDIF

!
! Fill in model arrays
!
    zt(:)    = zmod(jelmt,1:klevm)
    zq(:)    = zmod(jelmt,klevm+1:2*klevm)
    zo3(:)   = zmod(jelmt,2*klevm+1:3*klevm)
    zclfr(:) = zmod(jelmt,3*klevm+1:4*klevm)
    zlwc(:)  = zmod(jelmt,4*klevm+1:5*klevm)
    ziwc(:)  = zmod(jelmt,5*klevm+1:6*klevm)
    zlnsp    = zmod(jelmt,6*klevm + 1)
    zlsm     = zmod(jelmt,6*klevm + 2)
    zskt     = zmod(jelmt,6*klevm + 3)
    z10u     = zmod(jelmt,6*klevm + 4)
    z10v     = zmod(jelmt,6*klevm + 5)
    z2t      = zmod(jelmt,6*klevm + 6)
    z2d      = zmod(jelmt,6*klevm + 7)
    zswvl1   = zmod(jelmt,6*klevm + 8)

! ln(Ps) -> Ps (hPa) 
    zpsurf   = EXP ( zlnsp ) * 0.01_JPRB

! td (K) -> q  (kg/kg)
    zea      = vaprs(z2d)
    z2q      = .622_JPRB * zea / zpsurf

! Profile index for RTTOV run
    iatm = iatm + 1
    iprof(iatm) =  irec

! get vertical pressures(Pa)
    zaph(iatm,1:klevm+1)=aam(1:klevm+1)+bbm(1:klevm+1)*zpsurf*100._JPRB
    zap(iatm,1:klevm)=0.5*(zaph(iatm,1:klevm)+zaph(iatm,2:klevm+1))

! convert to hPa
    zaph(iatm,1:klevm+1)=zaph(iatm,1:klevm+1) * 0.01_JPRB
    zap(iatm,1:klevm)=zap(iatm,1:klevm) * 0.01_JPRB

!
! Interpolate to RTTOV levels
!
    CALL intex(klevm,klenpf,zap(iatm,:),zxpres,zt,ztint)
    CALL intex(klevm,klenpf,zap(iatm,:),zxpres,zq,zqint)
    CALL intex(klevm,klenpf,zap(iatm,:),zxpres,zo3,zo3int)

! Fill in RTTOV input arrays
    zav(1:klenpf,1,iatm) = ztint(1:klenpf)
    zav(1:klenpf,2,iatm) = MAX( zqint(1:klenpf), 1.e-10_JPRB )
    zav(1:klenpf,3,iatm) = MAX( zo3int(1:klenpf), 1.e-10_JPRB )
    zav(1:klenpf,4,iatm) = 0.0_JPRB

    zsav(1,iatm) = z2t
    zsav(2,iatm) = MAX( z2q, 1.e-10_JPRB )
    zsav(3,iatm) = zpsurf
    zsav(4,iatm) = z10u
    zsav(5,iatm) = z10v

    zssv(1,iatm) = zskt
    zssv(2,iatm) = 3.0_JPRB
    zssv(3,iatm) = 5.0_JPRB
    zssv(4,iatm) = 15.0_JPRB
    zssv(5,iatm) = 0.1_JPRB
    zssv(6,iatm) = 0.3_JPRB

    zcvm(iatm,:,1) = zt(:)
    zcvm(iatm,:,2) = zclfr(:)
    zcvm(iatm,:,3) = zlwc(:)
    zcvm(iatm,:,4) = ziwc(:)

    ksurf(iatm) = 1 + NINT( zlsm )

    DO i = 1, nchan
      kchan(nchan*(iatm-1)+i) = i
      kprof(nchan*(iatm-1)+i) = iatm
    ENDDO

!Set up IR surface emissivity
    zws = zswvl1 / thepwp2 ! < 1 => desert
    IF (zlsm < 0.5_JPRB) THEN
      zemis(nchan*(iatm-1)+1:nchan*iatm) = 0.0_JPRB      ! sea
    ELSEIF ( zws > 1.0_JPRB) THEN
      zemis(nchan*(iatm-1)+1:nchan*iatm) = 0.99_JPRB   ! moist land
    ELSE
      zemis(nchan*(iatm-1)+1:nchan*iatm) = 0.93_JPRB   ! dry land
    ENDIF

!Get zenith angle
    CALL geosangl (zlat, zlon, satlon, satlat, satalt, zangl(iatm))
    ! RTTOV is not supposed to work for large zenith angles
    zangl(iatm) = MIN ( maxangl, zangl(iatm) )
!
    IF (iatm == jppf .OR. iatm == knpf .OR. irec == istop) THEN
! NB: RTTOVCLD processes jppf profiles
!     eventhough less profiles may be needed (at the end of the loop only)
      ksat = 1

      CALL RTTOV_PARM(knpf,nchan,ksat,nfrequencies,nchannels,nbtout)

      CALL rttovcld                                                 &
        (knch,knpf, klenpf,  klevm,  zxpres, zangl,                 &
         zangs, ksurf, ksat, knchpf, kchan, kprof,                  &
         zav, zsav, zssv, zcvm, zap, zaph,                          &
         zemis, ifail, zrad, ztb, zradcld, ztbcld, ztau, ztausfc,   &
         zradov, zcldemis, zait, zais,nfrequencies,nchannels,nbtout)
      DO i = 1, iatm
        ztbsim( iprof(i) , 1:nchan) = ztbcld(nchan*(i-1)+1:nchan*i)
      ENDDO
!     print*,ztbcld(1)
      iatm = 0
      iprof(:) = 0
!     IF (firstcall) STOP
      firstcall = .FALSE.
    ENDIF
  ELSE
    index2(irec) =  irec
  ENDIF
ENDDO irec_loop

!
! Process possibly-unprocessed last items
!

IF (iatm /= 0) THEN
  CALL RTTOV_PARM(knpf,nchan,ksat,nfrequencies,nchannels,nbtout)

  CALL rttovcld                                                     &
        (knch,knpf, klenpf,  klevm,  zxpres, zangl,                 &
         zangs, ksurf, ksat, knchpf, kchan, kprof,                  &
         zav, zsav, zssv, zcvm, zap, zaph,                          &
         zemis, ifail, zrad, ztb, zradcld, ztbcld, ztau, ztausfc,   &
         zradov, zcldemis, zait, zais,nfrequencies,nchannels,nbtout)
  DO i = 1, iatm
    ztbsim( iprof(i) , 1:nchan) = ztbcld(nchan*(i-1)+1:nchan*i)
  ENDDO
  iatm = 0
  iprof(:) = 0
ENDIF

!
! case of profiles used more than once
!
jelmt = 0
DO i = 1, nrec
  IF (index2(i) /= i .AND. index2(i) > 0) ztbsim( i , 1:nchan) = ztbsim( index2(i), 1:nchan)
ENDDO

!
! Save simulated images
!

! Section 0 - Indicator Section

!length of grib message (octets)
isec0(1) = 0

! Section 1 - Product Definition Section

!initialise with image header
isec1(:) = isec1_o(:)

!replace part of section 1 with model info
isec1(10:43) = isec1_m(10:43)

!the product is an image
isec1(6) = 127

!the product uses multiple (two) GRIB definitions
isec1(37) = 190
isec1(44) = 2

!the product is an analysis/forecast image
IF ((isec1_m(39) >= 2 .AND. isec1_m(39) <= 6) .OR. isec1_m(39) == 60) THEN
  isec1(39) = 41
ELSE
  isec1(39) = 42
ENDIF

!First local definition: satellite image data 
! 
! NB: That bit of code would mess up defintion 2 if the first definition lenght in bytes
!     does not exactly correspond to a number of integers
!     This is fortunately the case for the satellite image definition: 12 bytes = 3 4-byte integers
!     (wait for new GRIB functions to make it more flexible)
!
isec1(45) = 3
isec1_o(43) = 2 ! pixel value is temperature
IF (nbits_sto < 16) isec1_o(43) = 1 ! pixel value is temperature - offset
iret = E_DEF_X (isec1_o(37),isec1_o(37),ibytes)           ! actually iret is 12 for that definition
isec1(46) = iret                              ! E_DEF returns no of bytes of definition
lenght1 = (iret + jpim-1)/jpim                ! count number of corresponding 4-byte integers
isec1(48+1:48+lenght1) = ibytes(1:lenght1)    ! load the octets

!Second local definition: model data 
isec1(47) = isec1_m(37)
iret = E_DEF_X (isec1_m(37),isec1_m(37),ibytes)
isec1(48) = iret                ! E_DEF returns no of bytes of definition
lenght2 = (iret + jpim-1)/jpim  ! count number of corresponding 4-byte integers
isec1(48+lenght1+1:48+lenght1+lenght2) = ibytes(1:lenght2)    ! load the octets

! Section 2 - grid description section
zsec2(:) = 0.0_JPRB

! Section 3 - bitmap section

isec3(:) = 0
zsec3(:) = 0.0_JPRB

! Section 4 - Binary Data  Section

isec4(:) = 0

!number of data
isec4(1) = nrec

!number of bits per data value
isec4(2)  = nbits_sto

!data representation (0=float, 32=integer)
IF (nbits_sto <= 8) THEN
  isec4(5) = 32
ELSE
  isec4(5) = 0
ENDIF

!
klenp = nrec 
kleng = nrec * 2     ! oversized to include headers
kword = 0
ALLOCATE(inbuff(kleng))

DO ichan = 1, nchan
  SELECT CASE (ichan)
  CASE(1)  !FIR
    isec1(8) = 0
    isec1_o(42) = 0
  CASE(2)  !WV
    isec1(8) = 20
    isec1_o(42) = 20
  END SELECT
! Re-code the first definition, now that we know the channel
  iret = E_DEF_X (isec1_o(37),isec1_o(37),ibytes)           ! actually iret is 12 for that definition
  isec1(48+1:48+lenght1) = ibytes(1:lenght1)    ! load the octets
!

  WRITE(cc,'(i1.1)') ichan
  CALL pbopen (ifile, 'gribsim'//cc,  'w',ierr)
  IF (ierr /= 0) STOP 'PBOPEN FAILED for simulated image'

  ierr = 1
  IF (nbits_sto <= 8) THEN
    itbsim(:) = ztbsim(:,ichan) - 145
    CALL gribex (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,itbsim(:), &
       klenp,inbuff,kleng,kword,'C',ierr)
  ELSE IF (nbits_sto < 16) THEN
    ztbsim(:,ichan) = ztbsim(:,ichan) - 145.
    CALL gribex (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,ztbsim(:,ichan), &
       klenp,inbuff,kleng,kword,'C',ierr)
  ELSE
    CALL gribex (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,ztbsim(:,ichan), &
       klenp,inbuff,kleng,kword,'C',ierr)
  ENDIF
  IF (ierr > 0) THEN
    write(*,*) " INPUT FILE IERR= ", ierr
    STOP 'CODE simulated image'
  ENDIF
!number of octets
  kbyt = isec0(1)
! kbyt = 12500160
  ierr = 1
  CALL pbwrite (ifile,inbuff,kbyt,ierr)
  IF (ierr < -1) STOP 'PBWRITE FAILED for simulated image'

  CALL pbclose(ifile,ierr)
  IF (ierr /= 0) STOP 'PBCLOSE FAILED for simulated image'
ENDDO

!
! Deallocate
!

DEALLOCATE(aam)
DEALLOCATE(bbm)
DEALLOCATE(zt)
DEALLOCATE(zq)
DEALLOCATE(zo3)
DEALLOCATE(zclfr)
DEALLOCATE(zlwc)
DEALLOCATE(ziwc)
DEALLOCATE(zmod)
DEALLOCATE(index)
DEALLOCATE(ksurf)
DEALLOCATE(iprof)
DEALLOCATE(kprof)
DEALLOCATE(kchan)
DEALLOCATE(ifail)
DEALLOCATE(zemis)
DEALLOCATE(zav)
DEALLOCATE(zsav)
DEALLOCATE(zssv)
DEALLOCATE(ztau)
DEALLOCATE(ztausfc)
DEALLOCATE(ztb)
DEALLOCATE(ztbcld)
DEALLOCATE(zrad)
DEALLOCATE(zradcld)
DEALLOCATE(zgrody)
DEALLOCATE(zangl)
DEALLOCATE(zanga)
DEALLOCATE(zangs)
DEALLOCATE(zangsa)
DEALLOCATE(zcvm)
DEALLOCATE(zap)
DEALLOCATE(zaph)
DEALLOCATE(zradov)
DEALLOCATE(zcldemis)
DEALLOCATE(zait)
DEALLOCATE(zais)
DEALLOCATE(index2)
DEALLOCATE(ztbsim)
DEALLOCATE(inbuff)

END PROGRAM gensatim
