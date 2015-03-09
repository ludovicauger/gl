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
!               P. Lopez        Sept 2006
! Modifications: adaptation to rttov-9
!               C. Peubey       Oct 2008
! N. Bormann   Mar 2011   RTTOV-10 and T2047
! Modifications: migrate to grib_api
!   		C. Lupu & C. Codorean April 2011
! N. Bormann   Jul 2011   Fix RTTOV-10 implementation
! P. Lopez     Oct 2011   Added rain, snow and CAPE input variables.
!                         Cloud ice and snow are added together as input ice to RTTOV,
!                         while CAPE is used for cumulus vs. stratus discrimination.
! N. Bormann   20/07/2011  Update IFS/RTTOV interface 
! A. Geer      27/06/2013  Update IFS/RTTOV interface 
! C. Lupu      20/11/2014  Updates to RTTOV error checking 

USE grib_api

USE PARKIND1  ,ONLY : JPIT     ,JPIM     ,JPRB     ,JPRM

use rttov_ec_mod, only: rttov_ec_opts, ipav

USE MOD_CPARAM , ONLY : &
  ! imported parameters:
  jpnsat      ! total max sats to be used
USE YOMHOOK , ONLY : LHOOK
USE RTTOV_CONST, ONLY : ERRORSTATUS_FATAL, ERRORSTATUS_SUCCESS 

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
INTEGER(KIND=JPIM), PARAMETER    :: mjpnav = 6     ! No. of profile variables
INTEGER(KIND=JPIM), PARAMETER    :: nlev = 44  ! Number of expected RTTOV levels.
                                ! Only used if RTTOV-interpolation is switched off.
REAL(KIND=JPRB), PARAMETER       :: default = 145._JPRB   !default value for Tbs
REAL(KIND=JPRB), PARAMETER       :: maxangl = 65._JPRB    ! maximum  angle
                                                          ! to be processed by
                                                          ! RTTOVCLD
REAL(KIND=JPRB), PARAMETER       :: prd  = 6378.170_JPRB  ! earth equatorial
                                                          !  radius (km)
REAL(KIND=JPRB), PARAMETER       :: thepwp2 = 0.1715_JPRB !from IFS tiles

!
! Local variables
!

! Variables for GRIB_API
INTEGER(KIND=JPIM)                          :: ifile
INTEGER(KIND=JPIM)                          :: iret 
INTEGER(KIND=JPIM)                          :: igrib,igrib_in,igrib_out
INTEGER(KIND=JPIM)                          :: paramId 
INTEGER(KIND=JPIM)                          :: level
INTEGER(KIND=JPIM)                          :: dataDate,dataTime,stepRange

INTEGER(KIND=JPIM)                          :: numberOfValues

INTEGER(KIND=JPIM)                          :: PVPresent, nb_pv
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)  :: pv

INTEGER(KIND=JPIM)                          :: PLPresent, nb_pl
INTEGER(KIND=JPIM), dimension(:), allocatable  :: pl


INTEGER(KIND=JPIM)                          :: Ny
REAL(KIND=JPRB)                             :: latitudeOfSubSatellitePointInDegrees
REAL(KIND=JPRB)                             :: longitudeOfSubSatellitePointInDegrees
REAL(KIND=JPRB)                             :: latitudeOfFirstGridPointInDegrees
INTEGER(KIND=JPIM)                          :: marsClass,marsType,marsStream
INTEGER(KIND=JPIM)                          :: thisMarsClass,thisMarsType,thisMarsStream
CHARACTER(len=5)                            :: expver
INTEGER(KIND=JPIM)                          :: pixelValue
!INTEGER(KIND=JPIM)                          :: perturbationNumber
INTEGER(KIND=JPIM)                          :: numberOfForecastsInEnsemble

INTEGER(KIND=JPIM) 			    :: jelmt, kword
INTEGER(KIND=JPIM), DIMENSION(1)            :: ierr
REAL(KIND=JPRM),    ALLOCATABLE, DIMENSION(:) :: ztmp
EXTERNAL  			            :: E_DEF_X
INTEGER(KIND=JPIM) 			    :: E_DEF_X

! Variables for image
INTEGER(KIND=JPIM) 			    :: status, satproj2geo
REAL(KIND=JPRB)    			    :: zlon, zlat
REAL(KIND=JPRB)    			    :: satalt = Geo_Orbit * 1.e-6_JPRB * prd - prd
REAL(KIND=JPRM), ALLOCATABLE, DIMENSION(:,:)          :: ztbsim
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:)         :: itbsim
INTEGER(KIND=JPIT), ALLOCATABLE, DIMENSION(:)         :: itbobs
CHARACTER(len=1)  			    :: cc

! Model variables
INTEGER(KIND=JPIM)                                 :: nvar      !Number of model variables
INTEGER(KIND=JPIM)                                 :: NModel_Levs=137  !no. of model levels
REAL(KIND=JPRM), ALLOCATABLE, DIMENSION(:,:)       :: zmod      !model values
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:)      :: index, index2
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)         :: zt, zq, zo3, zclfr, zlwc, ziwc, zrwc, zswc
REAL(KIND=JPRB)                                    :: zzcape
REAL(KIND=JPRB)                                    :: z2d, z2t, zpsfc, zskt, z10u, z10v, zswvl1, zlsm
REAL(KIND=JPRB)                                    :: zws, zea, zlnsp, z2q
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)         :: aam, bbm
REAL(KIND=JPRB)                                    :: vaprs, t
REAL(KIND=JPRB), ALLOCATABLE , DIMENSION(:,:)      :: zap, zaph
REAL(KIND=JPRB)                                    :: pifs_top

!RTTOV variables
REAL(KIND=JPRB), ALLOCATABLE     :: zangl(:),zangs(:),zangsa(:),zanga(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zgrody(:,:), zorog(:), zzlat(:), zzlon(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zav(:,:,:),ztskin(:),zemis(:),zcape(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zt2m(:),zq2m(:),zpsurf(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zu10m(:),zv10m(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zctp(:),zcfrac(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zrad(:),zradcld(:), ztb(:), ztbcld(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zradcld_zcvm(:)  !calculated with cloud inputs from simple cloud variables
REAL(KIND=JPRB), ALLOCATABLE     :: zradcldlev(:,:)  !for cld at each level
REAL(KIND=JPRB), ALLOCATABLE     :: ztau(:,:),ztausfc(:)
REAL(KIND=JPRB), ALLOCATABLE     :: zobs(:),zvarout(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:) :: iprof
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:) :: ivch
INTEGER(KIND=JPIM), ALLOCATABLE            :: kprof(:), kchan(:), ksurf(:)
INTEGER(KIND=JPIM), ALLOCATABLE            :: knch(:)
REAL(KIND=JPRB), DIMENSION(nlev)          :: zxpres
INTEGER(KIND=JPIM) :: ksat
INTEGER(KIND=JPIM) :: knpf      ! Maximum number of profiles per RTTOV call
INTEGER(KIND=JPIM) :: knchpf    ! Maximum number of channels*profiles per RTTOV call 
INTEGER(KIND=JPIM) :: kplev
INTEGER(KIND=JPIM) :: ifail
INTEGER(KIND=JPIM) :: ntoplevels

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
INTEGER(KIND=JPIM) :: ivar, igl
INTEGER(KIND=JPIM) :: inproc,imyproc
INTEGER(KIND=JPIM), Dimension(1) :: jtoplevels
INTEGER(KIND=JPIM) :: num_fail = 0             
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
INTEGER(KIND=JPIM) :: ICloud = 1               ! Cloud use flag
REAL(KIND=JPRB)    :: Sat_Long = 0.0           ! SSP Longitude
REAL(KIND=JPRB)    :: Sat_Lat = 0.0            ! SSP Latitude
REAL(KIND=JPRB)    :: zloni, zlati, zlato, ztemp

INTEGER(KIND=JPIM), ALLOCATABLE :: Channel_List(:) ! Cloud use flag
INTEGER(KIND=JPIM), ALLOCATABLE :: GRIB_Channel_List(:) ! Cloud use flag

LOGICAL :: LInterp = .TRUE.   ! vertical interpolation in RTTOV
LOGICAL :: LRetr_emis_tskin = .FALSE.   ! vertical interpolation in RTTOV
LOGICAL, DIMENSION(4) :: LTracer        !needed for calling rttov_ec only
LOGICAL, DIMENSION(1) :: laerosol
LOGICAL, DIMENSION(1) :: lcloud 
LOGICAL :: ltelsem
CHARACTER(LEN=5) :: Image_Type='cloud'
CHARACTER(LEN=132) :: Channel_File

TYPE(RTTOV_EC_OPTS) :: EC_OPTS

#include "rttov_ec.h"
#include "rttov_ec_alloc.h"
#include "rttvi.h"

!-------------------------------------------------------------------------------
! Note that the namelist will default to MET-7 values if absent.

NAMELIST /Inputs/ NModel_Levs,Image_Type, SatID, InstID, Sat_Long, XPixels,  &
                  YPixels, XEarth_Dia, YEarth_Dia,ICloud,             &
                  RT_Plat_ID,RT_Sat_ID,RT_Inst_ID,NumChan, SimChan, Mode,    &
                  Channel_File

!-------------------------------------------------------------------------------

! --- FORMULA FUNCTION FOR VAPOR PRESSURE [hPa] AT GIVEN T [K]
vaprs(t) = 6.1121 * EXP((17.502*t-4780.8463)/(t-32.19))

!-------------------------------------------------------------------------------
! Read in Namelist
!-------------------------------------------------------------------------------

! Switch off Dr Hook for offline version
LHOOK=.FALSE.

LTracer(:)=.FALSE.

WRITE(6,*) 'Running gensatim'
READ(5,nml=Inputs)
WRITE(6,*) SimChan

ALLOCATE(Channel_List(SimChan))
ALLOCATE(GRIB_Channel_List(SimChan))

OPEN(Channel_File_LUN, FILE=TRIM(Channel_File), IOSTAT=IErr(1))


IF (IErr(1) /= 0) THEN
  WRITE(0,*) 'ERROR! Problem opening Channel_File. Check input file.'
  STOP
END IF


READ(Channel_File_LUN,'(I4)') IErr(1)
WRITE(6,*) IErr(1)

IF (IErr(1) /= SimChan) THEN
  WRITE(0,*) 'ERROR! Discrepency between namelist INPUTS entry SimChan and', &
       ' channel list file first line! Check Driver script satimsim and rerun! '
  STOP
END IF


DO I=1,SimChan
  WRITE(6,*) 'Reading channel ',I
  READ(Channel_File_LUN,*) Channel_List(I),GRIB_Channel_List(I)
  WRITE(6,*) I, Channel_List(I),GRIB_Channel_List(I)
END DO

CLOSE(Channel_File_LUN)

LCloud = (ICloud == 1)

!-------------------------------------------------------------------------------
! Error trapping on namelist values
!-------------------------------------------------------------------------------

IF (((Image_Type == 'Cloud') .OR.  (Image_Type == 'cloud') .OR. &
                               (Image_Type == 'CLOUD')) .AND. .NOT. LCloud(1)) THEN
  WRITE(0,*) 'Cloud profile required for cloudy image simulation!'
  STOP
END IF

!-------------------------------------------------------------------------------
! Read in model data
!-------------------------------------------------------------------------------

nvar = 9 + 3 * NModel_Levs

IF (LCloud(1)) nvar = nvar + 5 * NModel_Levs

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
ALLOCATE(zrwc(NModel_Levs))
ALLOCATE(zswc(NModel_Levs))

IF (.NOT. LCloud(1)) THEN
  zclfr(:) = 0.00
  zlwc(:) = 0.00
  ziwc(:) = 0.00
  zrwc(:) = 0.00
  zswc(:) = 0.00
END IF


! Read model data
CALL grib_open_file(ifile, 'gribfld','r')

! Load the messages from the file.
CALL grib_new_from_file(ifile,igrib, iret)

! Loop on all the messages in memory
ivar = 1
LOOP: DO WHILE (iret /= GRIB_END_OF_FILE)

CALL grib_get(igrib,'paramId',paramId)
CALL grib_get(igrib,'level',level) 

select CASE (paramId) 
    CASE(130) ! Temperature
      i = 0*NModel_Levs + level
    CASE( 133 ) ! Specific Humidity
      i = 1*NModel_Levs + level
    CASE( 203 ) ! Ozone
        i = 2*NModel_Levs + level
    CASE( 248 ) ! Cloud Cover
      IF (LCloud(1)) THEN
        i = 3*NModel_Levs + level
      ELSE
        i = 0
      END IF
    CASE( 246 ) ! Liquid Water
      IF (LCloud(1)) THEN
        i = 4*NModel_Levs + level
      ELSE
        i = 0
      END IF
    CASE( 247 ) ! Ice Water
      IF (LCloud(1)) THEN
        i = 5*NModel_Levs + level
      ELSE
        i = 0
      END IF
    CASE( 75 ) ! Rain
      IF (LCloud(1)) THEN
        i = 6*NModel_Levs + level
      ELSE
        i = 0
      END IF
    CASE( 76 ) ! Snow
      IF (LCloud(1)) THEN
        i = 7*NModel_Levs + level
      ELSE
        i = 0
      END IF
    CASE( 152 )
      i = nvar - 8
    CASE( 172 )
      i = nvar - 7
    CASE( 235 )
      i = nvar - 6
    CASE( 165 )
      i = nvar - 5
    CASE( 166 )
      i = nvar - 4
    CASE( 167 )
      i = nvar - 3
    CASE( 168 )
      i = nvar - 2
    CASE( 039 )
      i = nvar - 1
    CASE( 059 )
      i = nvar
     CASE DEFAULT
      STOP 'ERROR IN INPUT MODEL GRIB FILE'
END SELECT
  
IF (i > 0) THEN
CALL grib_get_size(igrib,'values',numberOfValues)
    
IF(.not.allocated(zmod)) THEN 
      ALLOCATE(zmod(numberOfValues,nvar))
      zmod(:,:) = 0.0
END IF

IF (.not.allocated(ztmp)) THEN
      ALLOCATE(ztmp(numberOfValues))
END IF

IF (.not.allocated(index)) THEN
      ALLOCATE(index(numberOfValues))
END IF

CALL grib_get(igrib,'values',ztmp)
zmod(:,i) = ztmp(:)
END IF

! get the pv coefficients and clone the first message
IF (ivar == 1) THEN
    CALL grib_get(igrib,'PVPresent',PVPresent)
    IF (PVPresent == 1) THEN
      CALL grib_get_size(igrib,'pv',nb_pv)
      allocate(pv(nb_pv))

      CALL grib_get(igrib,'pv',pv)

       aam(1:NModel_Levs+1) = pv(1:NModel_Levs+1)
       bbm(1:NModel_Levs+1) = pv(NModel_Levs+2:2*NModel_Levs+2)
                
      DEALLOCATE(pv)

      ivar = 0
    ELSE
      PRINT*, "There is no PV values in your GRIB message!"
    ENDIF

CALL grib_clone(igrib,igrib_in)
ENDIF

CALL grib_release(igrib)

CALL grib_new_from_file(ifile,igrib, iret)

end do LOOP

! start from a clean sample
CALL grib_new_from_samples(igrib_out, "GRIB1") 
!
! Initialisations and allocations for RTTVI/RTTOV
!
CALL grib_set(igrib_out,'gridType','space_view') ! Grid type: 90 => Space view perspective indication
CALL grib_set(igrib_out,'Nx',XPixels) ! Points along x-axis	
CALL grib_set(igrib_out,'Ny',YPixels) ! Points along y-axis
CALL grib_set(igrib_out,'latitudeOfSubSatellitePointInDegrees',0) ! Latitude of SSP (0 for GEO)
CALL grib_set(igrib_out,'longitudeOfSubSatellitePointInDegrees',Sat_Long) !  Longitude of SSP
CALL grib_set(igrib_out,'dx',XEarth_Dia) ! Apparent diameter of Earth in Gridlengths in x dirn
CALL grib_set(igrib_out,'dy',YEarth_Dia) ! Apparent diameter of Earth in Gridlengths in y dirn

! Full image or quadrant
SELECT CASE(Mode)
CASE(0) ! Full image
  CALL grib_set(igrib_out,'XpInGridLengths',(XPixels + 1) / 2 ) ! X coordinate of SSP
  CALL grib_set(igrib_out,'YpInGridLengths',(YPixels + 1) / 2) ! Y coordinate of SSP
CASE(1) ! Upper left quadrant
  CALL grib_set(igrib_out,'XpInGridLengths',XPixels) ! X coordinate of SSP
  CALL grib_set(igrib_out,'YpInGridLengths',YPixels) ! Y coordinate of SSP
CASE(2) ! Upper right quadrant
  CALL grib_set(igrib_out,'XpInGridLengths',1) ! X coordinate of SSP
  CALL grib_set(igrib_out,'YpInGridLengths',YPixels) ! Y coordinate of SSP
CASE(3) ! Lower left quadrant
  CALL grib_set(igrib_out,'XpInGridLengths',XPixels) ! X coordinate of SSP
  CALL grib_set(igrib_out,'YpInGridLengths',1) ! Y coordinate of SSP  
CASE(4) ! Lower right quadrant
  CALL grib_set(igrib_out,'XpInGridLengths',1) ! X coordinate of SSP
  CALL grib_set(igrib_out,'YpInGridLengths',1) ! Y coordinate of SSP  
END SELECT

CALL grib_set(igrib_out,'Xo',1) ! X coordinate of the origin of the sector image
CALL grib_set(igrib_out,'Yo',1) ! Y coordinate of the origin of the sector image

CALL grib_set(igrib_out,'NV',0) ! Number of levels
CALL grib_set(igrib_out,'orientationOfTheGridInDegrees',180) ! Orientation of grid
CALL grib_set(igrib_out,'altitudeOfTheCameraFromTheEarthSCenterMeasuredInUnitsOfTheEarth',Geo_Orbit) ! Radius of satellite orbit in millionths of earth
                        ! radius (set to GEO altitude)
! Set resolution and component flags
CALL grib_set(igrib_out,'ijDirectionIncrementGiven',0)! Direction increments not given ijDirectionIncrementGiven=0 => (resolution flag = 0)
CALL grib_set(igrib_out,'earthIsOblate',1)! Earth flag: earthIsOblate=1 => oblate spheroid assumption (resolution flag = 64) 
CALL grib_set(igrib_out,'uvRelativeToGrid',0)! Component flag: 0 => u/v components are East/North components.

!-------------------------------------------------------------------------------
! Set up RTTOV inputs from namelist
!-------------------------------------------------------------------------------

nrttovid = 1
satcoef(1) = 1
platform(1) = RT_Plat_ID
satellite(1) = RT_Sat_ID
instrument(1) = RT_Inst_ID
numchans(1) = SimChan

WRITE(*,*) SatID,InstID,platform(1),satellite(1),instrument(1),NumChan,Channel_List

knpf = 1
knchpf = knpf * SimChan

ALLOCATE(ksurf(knpf))
ALLOCATE(knch(knpf))
ALLOCATE(iprof(knpf))
ALLOCATE(ivch(SimChan,knpf))
ALLOCATE(kprof(knchpf))
ALLOCATE(kchan(knchpf))
ALLOCATE(zemis(knchpf))
ALLOCATE(zav(NModel_Levs+1,mjpnav,knpf))
ALLOCATE(zt2m(knpf))
ALLOCATE(zq2m(knpf))
ALLOCATE(zpsurf(knpf))
ALLOCATE(zu10m(knpf))
ALLOCATE(zv10m(knpf))
ALLOCATE(ztskin(knpf))
ALLOCATE(zcape(knpf))
ALLOCATE(ztau(NModel_Levs+1,knchpf))
ALLOCATE(ztausfc(knchpf))
ALLOCATE(ztb(knchpf))
ALLOCATE(ztbcld(knchpf))
ALLOCATE(zrad(knchpf))
ALLOCATE(zradcld(knchpf))
ALLOCATE(zradcld_zcvm(knchpf))
ALLOCATE(zradcldlev(NModel_Levs+1,knchpf))

ALLOCATE(zobs(knpf))
ALLOCATE(zvarout(4,knchpf))

ALLOCATE(zgrody(6,knpf))
ALLOCATE(zangl(knpf))
ALLOCATE(zanga(knpf))
ALLOCATE(zangs(knpf))
ALLOCATE(zangsa(knpf))
ALLOCATE(zorog(knpf))
ALLOCATE(zzlat(knpf))
ALLOCATE(zzlon(knpf))
ALLOCATE(zctp(knpf))
ALLOCATE(zcfrac(knpf))
ALLOCATE(zap(NModel_Levs+1,knpf))
ALLOCATE(zaph(NModel_Levs+1,knpf))

zangs(:) = 0.0_JPRB
zangsa(:) = 0.0_JPRB
zanga(:) = 0.0_JPRB
zorog(:) = 0.0_JPRB           !only needed if refraction considered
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
pifs_top = 0.5*(aam(1)+aam(2))
laerosol = .false.
ltelsem = .false.
CALL rttvi(inproc,imyproc,ierr,                         &
  nrttovid,linterp,nlev,SimChan,                        &
  satcoef,platform,satellite,instrument,numchans,       &
  ivch, pifs_top,jtoplevels,                             &
  zxpres, laerosol, lcloud, ltelsem)


IF (ierr(1) /= 0 ) THEN
  write (*,*) 'RTTVI : ierr =',ierr(1)
  STOP
ENDIF
!
! Allocate RTTOV temporary arrays
!
ksat=1
ec_opts%lcloud=Lcloud(1)
ec_opts%linterp=Linterp
ec_opts%ltracer=Ltracer
CALL rttov_ec_alloc(ifail,ksat,knchpf,knpf,NModel_Levs+1+jtoplevels(1), &
  ec_opts,                                 &
  1_jpim)

!Pa -> hPa
 zxpres(:) = zxpres(:) * 0.01_JPRB

!
! Loop over all profiles
!

nli  = XPixels
ncol = YPixels
nrec = nli * ncol

CALL grib_get(igrib_in,'Ny',Ny)

! The number of points per parallel
CALL grib_get(igrib_in,'PLPresent',PLPresent)

IF (PLPresent == 1) then
  CALL grib_get_size(igrib_in,'pl',nb_pl)
  allocate(pl(nb_pl))
END IF

CALL grib_get(igrib_in,'pl',pl)

CALL grib_get(igrib_in,'latitudeOfFirstGridPointInDegrees',latitudeOfFirstGridPointInDegrees)

igl = Ny
zlato = latitudeOfFirstGridPointInDegrees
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
  status = satproj2geo(igrib_out,icol,ili,zlon,zlat)


IF (status == 0) THEN
!Find the corresponding model grid point
    IF (zlon < 0.) zlon = 360._JPRB+zlon
    ilat = nint((zlat - zlato)/zlati+1)
    ilat = min(max(1,ilat),igl)
    ilon = pl(ilat)
    zloni = 360._JPRB/float(ilon)
    ilon = nint(zlon/zloni+1)
    ilon = min(ilon,pl(ilat))
    jelmt = 0

    IF (ilat > 1) THEN
      DO j = 1, ilat-1
        jelmt = jelmt + pl(j)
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
    zo3(:)   = zmod(jelmt,2*NModel_Levs+1:3*NModel_Levs)
    IF (LCloud(1)) THEN
        zclfr(:) = zmod(jelmt,3*NModel_Levs+1:4*NModel_Levs)
        zlwc(:)  = zmod(jelmt,4*NModel_Levs+1:5*NModel_Levs)
        ziwc(:)  = zmod(jelmt,5*NModel_Levs+1:6*NModel_Levs)
        zrwc(:)  = zmod(jelmt,6*NModel_Levs+1:7*NModel_Levs)
        zswc(:)  = zmod(jelmt,7*NModel_Levs+1:8*NModel_Levs)
    END IF
    zlnsp    = zmod(jelmt,nvar - 8)
    zlsm     = zmod(jelmt,nvar - 7)
    zskt     = zmod(jelmt,nvar - 6)
    z10u     = zmod(jelmt,nvar - 5)
    z10v     = zmod(jelmt,nvar - 4)
    z2t      = zmod(jelmt,nvar - 3)
    z2d      = zmod(jelmt,nvar - 2)
    zswvl1   = zmod(jelmt,nvar - 1)
    zzcape   = zmod(jelmt,nvar)

! ln(Ps) -> Ps (hPa) 
    zpsfc   = EXP ( zlnsp ) * 0.01_JPRB


! td (K) -> q  (kg/kg)
    zea      = vaprs(z2d)
    z2q      = .622_JPRB * zea / zpsfc

! Profile index for RTTOV run
    iatm = iatm + 1
    iprof(iatm) =  irec

! get vertical pressures(Pa)
    zaph(1:NModel_Levs+1,iatm)=aam(1:NModel_Levs+1)+bbm(1:NModel_Levs+1)*zpsfc*100._JPRB
    zap(1:NModel_Levs,iatm)=0.5*(zaph(1:NModel_Levs,iatm)+zaph(2:NModel_Levs+1,iatm))
    
! convert to hPa
    zaph(1:NModel_Levs+1,iatm)=zaph(1:NModel_Levs+1,iatm) * 0.01_JPRB
    zap(1:NModel_Levs,iatm)=zap(1:NModel_Levs,iatm) * 0.01_JPRB
    !add surface pressure
    zap(NModel_Levs+1,iatm)=zpsfc       

! Fill in RTTOV input arrays
    zav(1:NModel_Levs,1,iatm) = zt(1:NModel_Levs)
    zav(NModel_Levs+1,1,iatm) = zt(NModel_Levs)
    zav(1:NModel_Levs,2,iatm) = MAX( zq(1:NModel_Levs), 1.e-10_JPRB )
    zav(NModel_Levs+1,2,iatm) = zq(NModel_Levs)
    zav(1:NModel_Levs,3,iatm) = MAX( zo3(1:NModel_Levs), 1.e-10_JPRB )
    zav(NModel_Levs+1,3,iatm) = zo3(NModel_Levs)
    zav(1:NModel_Levs,4,iatm) = zlwc(1:NModel_Levs)
    zav(NModel_Levs+1,4,iatm) = zlwc(NModel_Levs)
! Add cloud ice and snow together.
    zav(1:NModel_Levs,5,iatm) = ziwc(1:NModel_Levs) + zswc(1:NModel_Levs)
    zav(NModel_Levs+1,5,iatm) = ziwc(NModel_Levs)   + zswc(NModel_Levs)
    zav(1:NModel_Levs,6,iatm) = zclfr(1:NModel_Levs)
    zav(NModel_Levs+1,6,iatm) = zclfr(NModel_Levs)

    zt2m(iatm) = z2t
    zq2m(iatm) = MAX( z2q, 1.e-10_JPRB )
    zpsurf(iatm) = zpsfc
    zu10m(iatm) = z10u
    zv10m(iatm) = z10v
 
    ztskin(iatm) = zskt
    zcape(iatm)  = zzcape
 

    zctp(iatm) = 500._JPRB
    zcfrac(iatm) = 0.0_JPRB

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
    zzlat(iatm) = zlat
    zzlon(iatm) = zlon
!
    IF (iatm == knpf .OR. irec == istop) THEN
! NB: RTTOVCLD processes knpf profiles
!     eventhough less profiles may be needed (at the end of the loop only)
      ksat = 1
      CALL rttov_ec                                                   &
        (ifail,ksat,knchpf,knpf,NModel_Levs+1,jtoplevels(1),mjpnav,kchan,kprof, &
         zap,zav,zt2m,zq2m,zpsurf,zu10m,zv10m,&
         zctp,zcfrac,ztskin,ksurf,zemis,&
         zangl,zanga,zangs,zangsa,        &
         zzlat,zzlon,zorog,                                    &
         ec_opts,ztb,zrad,ztbcld,zradcld,              &
         zradcld_zcvm,zradcldlev,ztau,ztausfc,LRetr_emis_tskin,       &
         zobs,zvarout,pcape=zcape)

      IF (ifail == ERRORSTATUS_FATAL) THEN
        num_fail = num_fail+1
        IF (num_fail > 100) STOP 'more than 100 fatal errors in rttov_ec CALL'  
      ENDIF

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
  CALL rttov_ec                                                   &
    (ifail,ksat,knchpf,knpf,NModel_Levs+1,jtoplevels(1),mjpnav,kchan,kprof, &
     zap,zav,zt2m,zq2m,zpsurf,zu10m,zv10m,                           &
     zctp,zcfrac,ztskin,ksurf,zemis,                                 &
     zangl,zanga,zangs,zangsa,                                       &
     zzlat,zzlon,zorog,                                              &
     ec_opts,ztb,zrad,ztbcld,zradcld,              &
     zradcld_zcvm,zradcldlev,ztau,ztausfc,LRetr_emis_tskin,       &
     zobs,zvarout,pcape=zcape)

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

! we encode this GRIB1 style, i.e. using the GRIB1 template definition

!-------------------------------------------------------------------------------
! Section 1 - Product Definition Section
!-------------------------------------------------------------------------------

CALL grib_set(igrib_out,'centre',98) ! Centre ID (ECMWF = 98)
CALL grib_set(igrib_out,'generatingProcessIdentifier',254)! Generating process ID (reason for this choice not known!)

! set parameter definition
CALL grib_set(igrib_out,'table2Version',1)! setting table version != 1 will cause metview not to display the image
CALL grib_set(igrib_out,'indicatorOfParameter',127)! Parameter indicatior (3127 => image data)

! data/time information
CALL grib_get(igrib_in,'dataDate',dataDate)
CALL grib_set(igrib_out,'dataDate',dataDate)

CALL grib_get(igrib_in,'dataTime',dataTime)
CALL grib_set(igrib_out,'dataTime',dataTime)

CALL grib_set(igrib_out,'stepType','instant')

!CALL grib_set(igrib_out,'timeRangeIndicator',1)

CALL grib_get(igrib_in,'endStep',stepRange)
CALL grib_set(igrib_out,'endStep',stepRange)

! level information
CALL grib_set(igrib_out,'indicatorOfTypeOfLevel',255) ! Satellite identifier

CALL grib_set(igrib_out,'level',1) ! label later on by channel

! Start with the multiple local definitions
CALL grib_set(igrib_out,'setLocalDefinition',1)! Local use flag; 1 implies a local def is used
CALL grib_set(igrib_out,'localDefinitionNumber',192)! Local definition flag. 190 => multiple local defs used

CALL grib_get(igrib_in,'marsClass',marsClass)
CALL grib_set(igrib_out,'thisMarsClass',marsClass)

CALL grib_set(igrib_out,'thisMarsType',42) ! the product is an simulated image (42)
                                           ! Use of 41 for analysis image dropped at Manuel's request.
CALL grib_get(igrib_in,'marsStream',marsStream)
CALL grib_set(igrib_out,'thisMarsStream',marsStream) ! Stream ID. This sets the model stream value; not sure
                                                 ! why Frederic chose this rather than Satellite ID.
CALL grib_get(igrib_in,'experimentVersionNumber',expver)

CALL grib_set(igrib_out,'thisExperimentVersionNumber',trim(expver))

CALL grib_set(igrib_out,'numberOfLocalDefinitions',2)

! Setting the first local definition
CALL grib_set(igrib_out,'subLocalDefinitionLength1',9)
CALL grib_set(igrib_out,'subLocalDefinitionNumber1',24)

CALL grib_set(igrib_out,'marsClass1',marsClass)
CALL grib_set(igrib_out,'marsType1',40)
CALL grib_set(igrib_out,'marsStream1',1025)
CALL grib_set(igrib_out,'experimentVersionNumber1',trim(expver))

! Setting the second local definition
CALL grib_set(igrib_out,'subLocalDefinitionLength2',7)
CALL grib_set(igrib_out,'subLocalDefinitionNumber2',1)

CALL grib_set(igrib_out,'marsClass2',marsClass)
CALL grib_get(igrib_in,'marsType',marsType)
CALL grib_set(igrib_out,'marsType2',marsType)
CALL grib_set(igrib_out,'marsStream2',marsStream)
CALL grib_set(igrib_out,'experimentVersionNumber2',trim(expver))

! The following which are not mars specific, but specific to each sublocal definition,
! need to be set after:

! Specific to table 24
CALL grib_set(igrib_out,'satelliteIdentifier',SatId)
CALL grib_set(igrib_out,'instrumentIdentifier',InstID)
CALL grib_set(igrib_out,'channelNumber',0)

pixelValue = 2 ! Pixel value is temperature - offset
IF (nbits_sto < 16) pixelValue = 1 ! Pixel value is temperature - offset
CALL grib_set(igrib_out,'functionCode',pixelValue) ! Pixel value is a temperature

! Specific to table 1
!CALL grib_get(igrib_in,'perturbationNumber',perturbationNumber)
!CALL grib_set(igrib_out,'perturbationNumber',perturbationNumber)

!CALL grib_get(igrib_in,'numberOfForecastsInEnsemble',numberOfForecastsInEnsemble)
!CALL grib_set(igrib_out,'numberOfForecastsInEnsemble',numberOfForecastsInEnsemble)

!-------------------------------------------------------------------------------
! Section 4 - Binary Data  Section
!-------------------------------------------------------------------------------

CALL grib_set(igrib_out,'packingType','grid_simple')

!number of bits per data value
CALL grib_set(igrib_out,'bitsPerValue',nbits_sto)

kword = 0

DO ichan = 1, SimChan
CALL grib_set(igrib_out,'level',GRIB_Channel_List(IChan)) 
CALL grib_set(igrib_out,'channelNumber',GRIB_Channel_List(IChan))

WRITE(cc,'(i1.1)') ichan

CALL grib_open_file(ifile, 'gribsim'//cc,  'w')

  IF (nbits_sto <= 8) THEN
    itbsim(:) = ztbsim(:,ichan) - 145
    CALL grib_set(igrib_out,'values',itbsim(:))
  ELSE IF (nbits_sto < 16) THEN
    ztbsim(:,ichan) = ztbsim(:,ichan) - 145.
    CALL grib_set(igrib_out,'values',ztbsim(:,ichan))
  ELSE
    CALL grib_set(igrib_out,'values',ztbsim(:,ichan))
  ENDIF

CALL grib_write(igrib_out,ifile)  

! close the file
CALL grib_close_file(ifile)

ENDDO

!
! Deallocate
!

DEALLOCATE(pl)
DEALLOCATE(aam)
DEALLOCATE(bbm)
DEALLOCATE(zt)
DEALLOCATE(zq)
DEALLOCATE(zo3)
DEALLOCATE(zclfr)
DEALLOCATE(zlwc)
DEALLOCATE(ziwc)
DEALLOCATE(zrwc)
DEALLOCATE(zswc)
DEALLOCATE(zmod)
DEALLOCATE(index)
DEALLOCATE(ksurf)
DEALLOCATE(iprof)
DEALLOCATE(ivch)
DEALLOCATE(kprof)
DEALLOCATE(kchan)
DEALLOCATE(zemis)
DEALLOCATE(zav)
DEALLOCATE(zt2m)
DEALLOCATE(zq2m)
DEALLOCATE(zpsurf)
DEALLOCATE(zu10m)
DEALLOCATE(zv10m)
DEALLOCATE(ztskin)
DEALLOCATE(zcape)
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
DEALLOCATE(zap)
DEALLOCATE(zaph)
DEALLOCATE(index2)
DEALLOCATE(ztbsim)
DEALLOCATE(Channel_List)
DEALLOCATE(GRIB_Channel_List)
DEALLOCATE(ztmp)

!
! Deallocate RTTOV temporary arrays
!
CALL rttov_ec_alloc(ifail,ksat,knchpf,knpf,NModel_Levs+1+jtoplevels(1), &
  ec_opts,                                 &
  0_jpim)


END PROGRAM gensatim
