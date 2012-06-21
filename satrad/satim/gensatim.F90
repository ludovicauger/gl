PROGRAM gensatim

!
! This program
!   - reads model data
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
! Altered to use namelist entry, removed dependance on existing GRIB image
! file.
!               M. Szyndel      July 2004
!
! Modifications for use with offline script
!   Added new arrays for extra gases
!               P. Lopez        4 December 2006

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

USE YOMHOOK , ONLY : LHOOK

IMPLICIT NONE

!
! Parameters
!

INTEGER(KIND=JPIM), PARAMETER    :: nbits_sto = 10 ! no. of bits per output
                                                   ! data value (< 32)
!
INTEGER(KIND=JPIM), PARAMETER    :: Geo_Orbit = 6610839   ! GEO orbit radius
                                                          ! *10^6 /Re
INTEGER(KIND=JPIM), PARAMETER    :: Channel_File_LUN=11
REAL(KIND=JPRB), PARAMETER       :: default = 145._JPRB   !default value for Tbs
REAL(KIND=JPRB), PARAMETER       :: maxangl = 65._JPRB    ! maximum zenith angle
                                                          ! to be processed by
                                                          ! RTTOVCLD
REAL(KIND=JPRB), PARAMETER       :: prd  = 6378.170_JPRB  ! earth equatorial
                                                          !  radius (km)
REAL(KIND=JPRB), PARAMETER       :: thepwp2 = 0.1715_JPRB !from IFS tiles

!
! Local variables
!

! Variables for GRIB
INTEGER(KIND=JPIM) :: isec0(2),isec1(512),isec2(1024),isec3(2),isec4(512)
INTEGER(KIND=JPIM) :: ibytes(512)
INTEGER(KIND=JPIM) :: isec1_m(512), isec2_m(1024), isec1_o(512)
INTEGER(KIND=JPIM) :: jpack_mo
INTEGER(KIND=JPIM) :: kleng, jelmt, klenp, kbyt
INTEGER(KIND=JPIM) :: lenout, kword, ierr
INTEGER(KIND=JPIM) :: iret, length1, length2
INTEGER(KIND=JPIM) :: nfrequencies,nchannels,nbtout
REAL(KIND=JPRM)    :: zsec2(512),zsec3(2)
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:) :: inbuff
REAL(KIND=JPRM),    ALLOCATABLE, DIMENSION(:) :: ztmp
EXTERNAL  :: E_DEF_X
INTEGER(KIND=JPIM) :: E_DEF_X

! Variables for image
INTEGER(KIND=JPIM) :: status, satproj2geo
REAL(KIND=JPRB)    :: zlon, zlat
REAL(KIND=JPRB)    :: satalt = Geo_Orbit * 1.e-6_JPRB * prd - prd
REAL(KIND=JPRM), ALLOCATABLE, DIMENSION(:,:)          :: ztbsim
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:)         :: itbsim
INTEGER(KIND=JPIT), ALLOCATABLE, DIMENSION(:)         :: itbobs
CHARACTER(len=1)  :: cc

! Model variables
INTEGER(KIND=JPIM)                                 :: nvar      !Number of model variables
INTEGER(KIND=JPIM)                                 :: NModel_Levs=60  !no. of model levels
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
REAL(KIND=JPRB), DIMENSION(jplev)     :: ztmin, ztmax, zqmin, zqmax
REAL(KIND=JPRB), DIMENSION(jplev)     :: zozmin, zozmax, zco2min,zco2max
REAL(KIND=JPRB), DIMENSION(jplev)     :: zn2omin, zn2omax, zcomin, zcomax
REAL(KIND=JPRB), DIMENSION(jplev)     :: zch4min, zch4max
REAL(KIND=JPRB), DIMENSION(jplev)     :: zxpres
INTEGER(KIND=JPIM) :: ksat
INTEGER(KIND=JPIM) :: klenpf, knpf, knchpf
INTEGER(KIND=JPIM) :: kiu1, kpchus, kpnav, kpnsav, kpnssv, kpncv
INTEGER(KIND=JPIM) :: kppf, kpnsat, kplev, kpch

INTEGER(KIND=JPIM)                                      :: nrttovid
INTEGER(KIND=JPIM), DIMENSION(1)                        :: satcoef
INTEGER(KIND=JPIM), DIMENSION(1)                        :: platform
INTEGER(KIND=JPIM), DIMENSION(1)                        :: satellite
INTEGER(KIND=JPIM), DIMENSION(1)                        :: instrument
INTEGER(KIND=JPIM), DIMENSION(1)                        :: numchans

!Other
INTEGER(KIND=JPIM) :: iatm, i, j
INTEGER(KIND=JPIM) :: ichan, irec, nrec, icol, ili, ncol, nli
INTEGER(KIND=JPIM) :: ilon, ilat, istart, istop, istep
INTEGER(KIND=JPIM) :: ifile, ivar, igl
INTEGER(KIND=JPIM) :: inproc,imyproc
INTEGER(KIND=JPIM) :: Mode = 0                 ! Image type: Full or quadrant
                                               ! 0 => full
                                               ! 1 => Upper left quadrant
                                               ! 2: UR, 3: LL, 4: LR
INTEGER(KIND=JPIM) :: SatID = 54               ! Satellite WMO ID
INTEGER(KIND=JPIM) :: InstID = 205             ! Instrument WMO ID
INTEGER(KIND=JPIM) :: XPixels = 2500           ! Image pixels in X dirn
INTEGER(KIND=JPIM) :: YPixels = 2500           ! Image pixels in Y dirn
INTEGER(KIND=JPIM) :: XEarth_Dia = 2417        ! Earth Diameter in X dirn
INTEGER(KIND=JPIM) :: YEarth_Dia = 2417        ! Earth Diameter in Y dirn
INTEGER(KIND=JPIM) :: RT_Plat_ID = 3           ! RTTOV Platform ID
INTEGER(KIND=JPIM) :: RT_Sat_ID = 7            ! RTTOV Satellite ID
INTEGER(KIND=JPIM) :: RT_Inst_ID = 20          ! RTTOV Instrument ID
INTEGER(KIND=JPIM) :: NumChan = 2              ! Total channels on instrument
INTEGER(KIND=JPIM) :: SimChan = 2              ! Total channels on instrument
INTEGER(KIND=JPIM) :: IOzone = 1               ! Ozone use flag
INTEGER(KIND=JPIM) :: ICloud = 1               ! Cloud use flag
REAL(KIND=JPRB)    :: Sat_Long = 0.0           ! SSP Longitude
REAL(KIND=JPRB)    :: Sat_Lat = 0.0            ! SSP Latitude
REAL(KIND=JPRB)    :: zloni, zlati, zlato

INTEGER(KIND=JPIM), ALLOCATABLE :: Channel_List(:) ! Cloud use flag
INTEGER(KIND=JPIM), ALLOCATABLE :: GRIB_Channel_List(:) ! Cloud use flag

LOGICAL :: LOzone = .TRUE.
LOGICAL :: LCloud = .TRUE.
CHARACTER(LEN=5) :: Image_Type='cloud'
CHARACTER(LEN=132) :: Channel_File

!-------------------------------------------------------------------------------
! Note that the namelist will default to MET-7 values if absent.

NAMELIST /Inputs/ NModel_Levs,Image_Type, SatID, InstID, Sat_Long, XPixels,  &
                  YPixels, XEarth_Dia, YEarth_Dia,IOzone,ICloud,             &
                  RT_Plat_ID,RT_Sat_ID,RT_Inst_ID,NumChan, SimChan, Mode,    &
                  Channel_File

!-------------------------------------------------------------------------------

! --- FORMULA FUNCTION FOR VAPOR PRESSURE [hPa] AT GIVEN T [K]
vaprs(t) = 6.1121 * EXP((17.502*t-4780.8463)/(t-32.19))

LHOOK=.FALSE.

!-------------------------------------------------------------------------------
! Read in Namelist
!-------------------------------------------------------------------------------

WRITE(6,*) 'Running gensatim'
READ(5,nml=Inputs)
WRITE(6,*) SimChan

ALLOCATE(Channel_List(SimChan))
ALLOCATE(GRIB_Channel_List(SimChan))

OPEN(Channel_File_LUN, FILE=TRIM(Channel_File), IOSTAT=IErr)

IF (IErr /= 0) THEN
  WRITE(0,*) 'ERROR! Problem opening Channel_File. Check input file.'
  STOP
END IF


READ(Channel_File_LUN,'(I4)') IErr
WRITE(6,*) IErr

IF (IErr /= SimChan) THEN
  WRITE(0,*) 'ERROR! Discrepency between namelist INPUTS entry SimChan and', &
       ' channel list file first line! Check Driver script satimsim and rerun! '
  STOP
END IF

DO I=1,SimChan
  WRITE(6,*) 'Reading channel ',I
  READ(Channel_File_LUN,'(2I6)') Channel_List(I),GRIB_Channel_List(I)
  WRITE(6,*) I, Channel_List(I),GRIB_Channel_List(I)
END DO

CLOSE(Channel_File_LUN)

LOzone = (IOzone == 1)
LCloud = (ICloud == 1)

!-------------------------------------------------------------------------------
! Error trapping on namelist values
!-------------------------------------------------------------------------------

IF (((Image_Type == 'Cloud') .OR.  (Image_Type == 'cloud') .OR. &
                               (Image_Type == 'CLOUD')) .AND. .NOT. LCloud) THEN
  WRITE(0,*) 'Cloud profile required for cloudy image simulation!'
  STOP
END IF

!-------------------------------------------------------------------------------
! Read in model data
!-------------------------------------------------------------------------------

nvar = 8 + 2 * NModel_Levs

IF (LCloud) nvar = nvar + 3 * NModel_Levs
IF (LOzone) nvar = nvar + NModel_Levs

!
! Allocate corresponding arrays
!

ALLOCATE(aam(NModel_Levs+1))
ALLOCATE(bbm(NModel_Levs+1))
ALLOCATE(zt(NModel_Levs))
ALLOCATE(zq(NModel_Levs))
ALLOCATE(zo3(NModel_Levs))
ALLOCATE(zclfr(NModel_Levs))
ALLOCATE(zlwc(NModel_Levs))
ALLOCATE(ziwc(NModel_Levs))

IF (.NOT. LCloud) THEN
  zclfr(:) = 0.00
  zlwc(:) = 0.00
  ziwc(:) = 0.00
END IF

IF (.NOT. LOzone) THEN
  WRITE(6,*) 'WARNING! Ozone sensitive channels will be POORLY SIMULATED due'&
 ,' to use of reference ozone profile!'
  zo3(:) = 0.0
  zo3int(1) = 0.969339E-05
  zo3int(2) = 0.100043E-04
  zo3int(3) = 0.101194E-04
  zo3int(4) = 0.101751E-04
  zo3int(5) = 0.102181E-04
  zo3int(6) = 0.102463E-04
  zo3int(7) = 0.102127E-04
  zo3int(8) = 0.102454E-04
  zo3int(9) = 0.101497E-04
  zo3int(10) = 0.935746E-05
  zo3int(11) = 0.809846E-05
  zo3int(12) = 0.672055E-05
  zo3int(13) = 0.519183E-05
  zo3int(14) = 0.372400E-05
  zo3int(15) = 0.258175E-05
  zo3int(16) = 0.172204E-05
  zo3int(17) = 0.119041E-05
  zo3int(18) = 0.845131E-06
  zo3int(19) = 0.649756E-06
  zo3int(20) = 0.526723E-06
  zo3int(21) = 0.412770E-06
  zo3int(22) = 0.303262E-06
  zo3int(23) = 0.210869E-06
  zo3int(24) = 0.156281E-06
  zo3int(25) = 0.123483E-06
  zo3int(26) = 0.107569E-06
  zo3int(27) = 0.100696E-06
  zo3int(28) = 0.959905E-07
  zo3int(29) = 0.916880E-07
  zo3int(30) = 0.891324E-07
  zo3int(31) = 0.846609E-07
  zo3int(32) = 0.811542E-07
  zo3int(33) = 0.778113E-07
  zo3int(34) = 0.757306E-07
  zo3int(35) = 0.711752E-07
  zo3int(36) = 0.663465E-07
  zo3int(37) = 0.616040E-07
  zo3int(38) = 0.567638E-07
  zo3int(39) = 0.521222E-07
  zo3int(40) = 0.479273E-07
  zo3int(41) = 0.443969E-07
  zo3int(42) = 0.419678E-07
  zo3int(43) = 0.409984E-07
  IF (jplev /= 43) THEN
    WRITE(0,*) 'ERROR! Reference ozone profile does not match rttov level count!'
    STOP
  END IF 
END IF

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

zmod(:,:) = 0.0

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
    CASE( 130 ) ! Temperature
      i = 0*NModel_Levs + isec1(8)
    CASE( 133 ) ! Specific Humidity
      i = 1*NModel_Levs + isec1(8)
    CASE( 203 ) ! Ozone
      IF (LOzone) THEN
        i = 2*NModel_Levs + isec1(8)
      ELSE
        i = 0
      END IF
    CASE( 248 ) ! Cloud Cover
      IF (LOzone .AND. LCloud) THEN
        i = 3*NModel_Levs + isec1(8)
      ELSE IF (LCloud) THEN
        i = 2*NModel_Levs + isec1(8)
      ELSE
        i = 0
      END IF
    CASE( 246 ) ! Liquid Water
      IF (LOzone .AND. LCloud) THEN
        i = 4*NModel_Levs + isec1(8)
      ELSE IF (LCloud) THEN
        i = 3*NModel_Levs + isec1(8)
      ELSE
        i = 0
      END IF
    CASE( 247 ) ! Ice Water
      IF (LOzone .AND. LCloud) THEN
        i = 5*NModel_Levs + isec1(8)
      ELSE IF (LCloud) THEN
        i = 4*NModel_Levs + isec1(8)
      ELSE
        i = 0
      END IF
    CASE( 152 )
      i = nvar - 7
    CASE( 172 )
      i = nvar - 6
    CASE( 235 )
      i = nvar - 5
    CASE( 165 )
      i = nvar - 4
    CASE( 166 )
      i = nvar - 3
    CASE( 167 )
      i = nvar - 2
    CASE( 168 )
      i = nvar - 1
    CASE( 039 )
      i = nvar
    CASE DEFAULT
      STOP 'ERROR IN INPUT MODEL GRIB FILE'
  END SELECT
  IF (i > 0) THEN
    zmod(:,i) = ztmp(:)
  END IF
  !get eta coefficients + save sections 1 and 2
  IF (ivar == 1) THEN
    aam(1:NModel_Levs+1) = zsec2(11:10+NModel_Levs+1)
    bbm(1:NModel_Levs+1) = zsec2(10+NModel_Levs+2:10+2*NModel_Levs+2)
    isec1_m(:) = isec1(:)
    isec2_m(:) = isec2(:)
  ENDIF
ENDDO

DEALLOCATE(inbuff)
CALL pbclose(ifile,ierr)

!
! Initialisations and allocations for RTTVI/RTTOV
!

! First set up output GRIB section 2 (image geometry). This is used in RTTOV.
!-------------------------------------------------------------------------------
! Section 2 - grid description section
!-------------------------------------------------------------------------------

isec2(1) = 90       ! Grid type: 90 => Space view perspective indication
isec2(2) = XPixels  ! Points along x-axis
isec2(3) = YPixels  ! Points along y-axis
isec2(4) = 0        ! Latitude of SSP (0 for GEO)
isec2(5) = NINT(Sat_Long * 1000.0) ! Longitude of SSP
isec2(7) = XEarth_Dia ! Apparent diameter of Earth in Gridlengths in x dirn
isec2(8) = YEarth_Dia ! Apparent diameter of Earth in Gridlengths in y dirn

! Full image or quadrant
SELECT CASE(Mode)
CASE(0) ! Full image
  isec2(9) = (XPixels + 1) / 2   ! X coordinate of SSP
  isec2(10) = (YPixels + 1) / 2  ! Y coordinate of SSP
CASE(1) ! Upper left quadrant
  isec2(9) =  XPixels            ! X coordinate of SSP
  isec2(10) = YPixels            ! Y coordinate of SSP
CASE(2) ! Upper right quadrant
  isec2(9) =  1                  ! X coordinate of SSP
  isec2(10) = YPixels            ! Y coordinate of SSP
CASE(3) ! Lower left quadrant
  isec2(9) =  XPixels            ! X coordinate of SSP
  isec2(10) = 1                  ! Y coordinate of SSP
CASE(4) ! Lower right quadrant
  isec2(9) =  1                  ! X coordinate of SSP
  isec2(10) = 1                  ! Y coordinate of SSP
END SELECT

isec2(11) = 0  ! Scanning mode flag (0 => scan in +i, -j dirn with pts adjacent
               ! in i dirn consecutive)
isec2(12) = 0  ! Number of levels
isec2(13) = 180000 ! Orientation of grid
isec2(14) = Geo_Orbit   ! Radius of satellite orbit in millionths of earth
                        ! radius (set to GEO altitude)
isec2(15) = 1  ! X coordinate of the origin of the sector image
isec2(16) = 1  ! Y coordinate of the origin of the sector image
isec2(17) = 0  ! 0 implies regular grid
isec2(18) = 64 ! Earth flag: 64 => oblate spheroid assumption
isec2(19) = 0  ! Component flag: 0 => u/v components are East/North components.
isec2(20) = 0  ! Reserved: Set to 0
isec2(21) = 0  ! Reserved: Set to 0
isec2(22) = 0  ! Reserved: Set to 0
isec2(23:1024) = 0 ! Unused values

! Real values are all 0 (No stretch or rotation in initial view, no levels.

zsec2(:) = 0.0_JPRB

!-------------------------------------------------------------------------------
! Set up RTTOV inputs from namelist
!-------------------------------------------------------------------------------

nrttovid = 1
satcoef(1) = 1
platform(1) = RT_Plat_ID
satellite(1) = RT_Sat_ID
instrument(1) = RT_Inst_ID
numchans(1) = NumChan

WRITE(*,*) SatID,InstID,platform(1),satellite(1),instrument(1),NumChan,Channel_List

knpf = 1
knchpf = knpf * SimChan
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
ALLOCATE(zcvm(knpf,NModel_Levs,4))
ALLOCATE(zap(knpf,NModel_Levs))
ALLOCATE(zaph(knpf,NModel_Levs+1))
ALLOCATE(zradov(knchpf,2*NModel_Levs+2))
ALLOCATE(zcldemis(knchpf,NModel_Levs))
ALLOCATE(zait(knchpf,NModel_Levs+1))
ALLOCATE(zais(knchpf,NModel_Levs+1))

zangs(:) = 0.0_JPRB
zangsa(:) = 0.0_JPRB
zanga(:) = 0.0_JPRB
zgrody(:,:) = 0.0_JPRB

knch(:) = SimChan
DO I=1,SimChan
  ivch(I,1) = Channel_List(I)
END DO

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
  zco2min, zco2max, zn2omin, zn2omax, zcomin, zcomax,   &
  zch4min, zch4max, ivch, kiu1, .false.)

IF (ierr /= 0 ) THEN
  write (*,*) 'RTTVI : ierr =',ierr
  STOP
ENDIF

!Pa -> hPa
 zxpres(:) = zxpres(:) * 0.01_JPRB

!
! Loop over all profiles
!

nli  = XPixels
ncol = YPixels
nrec = nli * ncol
igl = isec2_m(3)
zlato = float(isec2_m(4))*0.001_JPRB
zlati = -2._JPRB*zlato/float(igl-1)
ALLOCATE(ztbsim(nrec,SimChan))
ALLOCATE(itbsim(nrec))
ztbsim(:,:) = default
index(:) = 0
ALLOCATE(index2(nrec))
index2(:) = 0
iprof(:) = 0
iatm = 0
istart = 1
istop  = nrec
istep = 1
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
    zt(:)    = zmod(jelmt,1:NModel_Levs)
    zq(:)    = zmod(jelmt,NModel_Levs+1:2*NModel_Levs)
    IF (LOzone) zo3(:)   = zmod(jelmt,2*NModel_Levs+1:3*NModel_Levs)
    IF (LCloud) THEN
      IF (LOzone) THEN
        zclfr(:) = zmod(jelmt,3*NModel_Levs+1:4*NModel_Levs)
        zlwc(:)  = zmod(jelmt,4*NModel_Levs+1:5*NModel_Levs)
        ziwc(:)  = zmod(jelmt,5*NModel_Levs+1:6*NModel_Levs)
      ELSE
        zclfr(:) = zmod(jelmt,2*NModel_Levs+1:3*NModel_Levs)
        zlwc(:)  = zmod(jelmt,3*NModel_Levs+1:4*NModel_Levs)
        ziwc(:)  = zmod(jelmt,4*NModel_Levs+1:5*NModel_Levs)
      END IF
    END IF
    zlnsp    = zmod(jelmt,nvar - 7)
    zlsm     = zmod(jelmt,nvar - 6)
    zskt     = zmod(jelmt,nvar - 5)
    z10u     = zmod(jelmt,nvar - 4)
    z10v     = zmod(jelmt,nvar - 3)
    z2t      = zmod(jelmt,nvar - 2)
    z2d      = zmod(jelmt,nvar - 1)
    zswvl1   = zmod(jelmt,nvar)

! ln(Ps) -> Ps (hPa) 
    zpsurf   = EXP ( zlnsp ) * 0.01_JPRB

! td (K) -> q  (kg/kg)
    zea      = vaprs(z2d)
    z2q      = .622_JPRB * zea / zpsurf

! Profile index for RTTOV run
    iatm = iatm + 1
    iprof(iatm) =  irec

! get vertical pressures(Pa)
    zaph(iatm,1:NModel_Levs+1)=aam(1:NModel_Levs+1)+bbm(1:NModel_Levs+1)*zpsurf*100._JPRB
    zap(iatm,1:NModel_Levs)=0.5*(zaph(iatm,1:NModel_Levs)+zaph(iatm,2:NModel_Levs+1))

! convert to hPa
    zaph(iatm,1:NModel_Levs+1)=zaph(iatm,1:NModel_Levs+1) * 0.01_JPRB
    zap(iatm,1:NModel_Levs)=zap(iatm,1:NModel_Levs) * 0.01_JPRB

!
! Interpolate to RTTOV levels
!
    CALL intex(NModel_Levs,klenpf,zap(iatm,:),zxpres,zt,ztint)
    CALL intex(NModel_Levs,klenpf,zap(iatm,:),zxpres,zq,zqint)
    IF (LOzone) CALL intex(NModel_Levs,klenpf,zap(iatm,:),zxpres,zo3,zo3int)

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

    DO i = 1, SimChan
      kchan(SimChan*(iatm-1)+i) = i
      kprof(SimChan*(iatm-1)+i) = iatm
    ENDDO

!Set up IR surface emissivity
    zws = zswvl1 / thepwp2 ! < 1 => desert
    IF (zlsm < 0.5_JPRB) THEN
      zemis(SimChan*(iatm-1)+1:SimChan*iatm) = 0.0_JPRB      ! sea
    ELSEIF ( zws > 1.0_JPRB) THEN
      zemis(SimChan*(iatm-1)+1:SimChan*iatm) = 0.99_JPRB   ! moist land
    ELSE
      zemis(SimChan*(iatm-1)+1:SimChan*iatm) = 0.93_JPRB   ! dry land
    ENDIF

!Get zenith angle
    CALL geosangl (zlat, zlon, Sat_Long, Sat_Lat, satalt, zangl(iatm))
    ! RTTOV is not supposed to work for large zenith angles
    zangl(iatm) = MIN ( maxangl, zangl(iatm) )
!
    IF (iatm == jppf .OR. iatm == knpf .OR. irec == istop) THEN
! NB: RTTOVCLD processes jppf profiles
!     eventhough less profiles may be needed (at the end of the loop only)
      ksat = 1

      CALL RTTOV_PARM(knpf,SimChan,ksat,nfrequencies,nchannels,nbtout)

      CALL rttovcld                                                 &
        (knch,knpf, klenpf,  NModel_Levs,  zxpres, zangl,                 &
         zangs, ksurf, ksat, knchpf, kchan, kprof,                  &
         zav, zsav, zssv, zcvm, zap, zaph,                          &
         zemis, ifail, zrad, ztb, zradcld, ztbcld, ztau, ztausfc,   &
         zradov, zcldemis, zait, zais,nfrequencies,nchannels,nbtout)
      DO i = 1, iatm
        SELECT CASE(Image_Type)
        CASE('cloud','Cloud','CLOUD')
          ztbsim( iprof(i) , 1:SimChan) = ztbcld(SimChan*(i-1)+1:SimChan*i)
        CASE('clear','Clear','CLEAR')
          ztbsim( iprof(i) , 1:SimChan) = ztb(SimChan*(i-1)+1:SimChan*i)
        CASE DEFAULT
          WRITE(0,*) 'Error! Undefined image type!'
        END SELECT
      ENDDO
      iatm = 0
      iprof(:) = 0
    ENDIF
  ELSE
    index2(irec) =  irec
  ENDIF
ENDDO irec_loop

!
! Process possibly-unprocessed last items
!

IF (iatm /= 0) THEN
  CALL RTTOV_PARM(knpf,SimChan,ksat,nfrequencies,nchannels,nbtout)

  CALL rttovcld                                                     &
        (knch,knpf, klenpf,  NModel_Levs,  zxpres, zangl,                 &
         zangs, ksurf, ksat, knchpf, kchan, kprof,                  &
         zav, zsav, zssv, zcvm, zap, zaph,                          &
         zemis, ifail, zrad, ztb, zradcld, ztbcld, ztau, ztausfc,   &
         zradov, zcldemis, zait, zais,nfrequencies,nchannels,nbtout)
  DO i = 1, iatm
    SELECT CASE(Image_Type)
    CASE('cloud','Cloud','CLOUD')
      ztbsim( iprof(i) , 1:SimChan) = ztbcld(SimChan*(i-1)+1:SimChan*i)
    CASE('clear','Clear','CLEAR')
      ztbsim( iprof(i) , 1:SimChan) = ztb(SimChan*(i-1)+1:SimChan*i)
    CASE DEFAULT
      WRITE(0,*) 'Error! Undefined image type!'
    END SELECT
  ENDDO
  iatm = 0
  iprof(:) = 0
ENDIF

!
! case of profiles used more than once
!
jelmt = 0
DO i = 1, nrec
  IF (index2(i) /= i .AND. index2(i) > 0) ztbsim( i , 1:SimChan) = ztbsim( index2(i), 1:SimChan)
ENDDO

!-------------------------------------------------------------------------------
! Save simulated images
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 0 - Indicator Section
!-------------------------------------------------------------------------------

isec0(1) = 0 ! length of grib message (octets)
isec0(2) = 1 ! GRIB version number

!-------------------------------------------------------------------------------
! Section 1 - Product Definition Section
!-------------------------------------------------------------------------------

!initialise with image header

isec1(1) = 1   ! Version number of code table 2 (reason for choice not known!)
isec1(2) = 98  ! Centre ID (ECMWF = 98)
isec1(3) = 254 ! Generating process ID (reason for this choice not known!)
isec1(4) = 255 ! Grid definition (255 => non-catalogued grid, so see ksec2)
isec1(5) = 128 ! sec 2/3 flag: 128 implies section 2 present, section 3 omitted
isec1(6) = 127 ! Parameter indicatior (127 => image data)
isec1(7) = SatID  ! Satellite identifier
! isec1(8) = GRIB label later on by channel
isec1(9) = 0   ! Blank as isec1(7) does not imply a layer
isec1(10:23) = isec1_m(10:23) ! replace part of section 1 with model info
isec1(24) = 1  ! Local use flag; 1 implies a local def is used
isec1(25:36) = 0 ! Reserved for WMO use
isec1(37) = 192  ! Local definition flag. 190 => multiple local defs used
isec1(38) = isec1_m(38) ! Class of data
isec1(39) = 42          ! the product is an forecast image (42)
                  ! Use of 41 for analysis image dropped at Manuel's request.
isec1(40) = isec1_m(40) ! Stream ID. This sets the model stream value; not sure
                        ! why Frederic chose this rather than Satellite ID.
isec1(41) = isec1_m(41) ! OD Version/Expt ID
isec1(42) = 0    ! Zero for MARS compatibility
isec1(43) = 0    ! Zero for MARS compatibility
isec1(44) = 2    ! Number of local defs used

!First local definition: satellite image data 

isec1(45) = 9    ! Number of entries in first local definition
isec1(46) = 24   ! First local definition ID; 24 => satellite image data v2.0
isec1(47) = isec1_m(38) ! od/rd flag
isec1(48) = 40          ! image type flag. Set to 40 at Manuel's request.
isec1(49) = 1025        ! Daily archive
isec1(50) = isec1_m(41) ! Expt ID
isec1(51) = SatID       ! Satellite ID
isec1(52) = InstID      ! Instrument ID
isec1(53) = 0           ! Channel value (temporary value)
isec1(54) = 2           ! Pixel value is a temperature
IF (nbits_sto < 16) isec1(54) = 1  ! pixel value is temperature - offset

!Second local definition: model data 

isec1(55) = 7    ! Number of entries in second local definition
isec1(56) = isec1_m(37) ! Number of entries in second local definition
isec1(57) = isec1_m(38) ! OD/RD flag
isec1(58) = isec1_m(39)   ! Image type flag
isec1(59) = isec1_m(40)   ! Stream
isec1(60) = isec1_m(41)   ! Expt ID
isec1(61) = isec1_m(42)
isec1(62) = isec1_m(43)

!-------------------------------------------------------------------------------
! Section 2 initialised before RTTOV to get zenith angles
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 3 - bitmap section
!-------------------------------------------------------------------------------
! This section is not used

isec3(:) = 0
zsec3(:) = 0.0_JPRB

!-------------------------------------------------------------------------------
! Section 4 - Binary Data  Section
!-------------------------------------------------------------------------------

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

DO ichan = 1, SimChan
  isec1(8) = GRIB_Channel_List(IChan)
  isec1(53) = GRIB_Channel_List(IChan)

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
DEALLOCATE(Channel_List)
DEALLOCATE(GRIB_Channel_List)

END PROGRAM gensatim
