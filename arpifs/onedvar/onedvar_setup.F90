SUBROUTINE ONEDVAR_SETUP(YDDIMV,KNPROC, KMYPROC, KERROR, KFILE_ID,&
                        & KSAT, KRTSERIES, KBUFRID, KRTID, KSENSOR,&
                        & KNRTCHANNELS, KRTCOEF_POS)
     
!**** Set up coefficients, constants, namelist for
!     1D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Read RT-coeff files
!     2. Read B correlations
!     3. Read Namelist

!     ONEDVAR_SETUP is called from RTSETUP

!     Modifications:

!     A. Geer     22-Mar-2006  Retrieve 10m wind; check Tb analysis departures
!     P. Bauer    02-Oct-2006  Extension to all sensors
!     C. O'Dell   13-Oct-2006  Clean-up of all-sensor extension
!     C. O'Dell   15-Jan-2007  Finalize changes for multiple sensors
!     A. Geer     12-Nov-2007  Relax FG departure limits; make channel dependent
!     A. Geer      7-May-2009  Hack for SSMIS mie table missing channels 21-24

!**** Modules
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
USE YOMDIMV  , ONLY : TDIMV
USE YOMLUN    , ONLY: NULOUT, NULNAM, NULERR

!* kind     
USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK,   DR_HOOK

USE YOMONEDVAR, ONLY: RLIMIT_SF, RLIMIT_ERR,&
  & RLIMIT_INC, RLIMIT_LAT_1DV, RLIMIT_SD_1DV,&
  & RAN_ERR, LERAIN_ANERR, LERAIN_LINTEST,&
  & ONEDVAR_ID, N_SATSENS, STREAM1D_NUM, STREAM1D_MODE,&
  & STREAM1D_ACTIVE, STREAM1D_PASSIVE, LERAIN_LB, LERAIN_CLEARSKY, RSIG_UV10,&
  & RLIMIT_AN_DEP, RCONVERGENCE, REPSG_MAX, LERAIN_ADJTEST
USE PARONEDVAR, ONLY: NMAX_SATSENS

IMPLICIT NONE      

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM), INTENT(IN) :: KMYPROC
INTEGER(KIND=JPIM), INTENT(IN) :: KNPROC
INTEGER(KIND=JPIM), INTENT(IN) :: KFILE_ID ! logical unit number for reading coeffs

INTEGER(KIND=JPIM), INTENT(IN) :: KSAT ! Total number of sensors in lookup table

INTEGER(KIND=JPIM), INTENT(IN), DIMENSION(KSAT) ::&
 & KRTSERIES,&! series of the satellite.  eg NOAA=1, DMSP=2, etc.
 & KBUFRID,&! IFS/ODB Platform number (e.g. F13=246, refers to specific platform)
 & KSENSOR,&! Sensor number; e.g., SSM/I=6, AMSUA=3, TMI=9, etc. ? same as RTTOV system
 & KRTID,&! Satellite platform identifier.  e.g. NOAA17=17, F15=15, etc. Used by RTTOV.
 & KNRTCHANNELS,&! Number of channels on the sensor.  e.g., SSMI=7, AMSUB=5, SSMIS=24
 & KRTCOEF_POS 

INTEGER (KIND=JPIM), INTENT (OUT) :: KERROR

! Namelist parameters not defined in yomonedvar
INTEGER (KIND=JPIM), DIMENSION (NMAX_SATSENS) :: ISAT_ID  ! BUFR id e.g., F08=241.
INTEGER (KIND=JPIM), DIMENSION (NMAX_SATSENS) :: ISENS_ID ! Sensor ID e.g., SSMI=6, AMSUA=3.
REAL (KIND=JPRB), DIMENSION (NMAX_SATSENS)    :: ZENANGLE ! Zenith angle (degrees)
INTEGER (KIND=JPIM), DIMENSION (NMAX_SATSENS) :: ISTREAM1D_ID  ! The stream to use 

INTEGER (KIND=JPIM) :: ISATSENS, JSATSENS, INSENS
LOGICAL             :: LLSENSFOUND

REAL (KIND=JPRB)    :: ZHOOK_HANDLE

#include "abor1.intfb.h"  
!#include "onedvar_get_rtcoeff.intfb.h"  
#include "onedvar_get_bgcor.intfb.h"  
#include "posnam.intfb.h"  
#include "onedvar_read_sat_bias.intfb.h"
#include "onedvar_read_sat_error.intfb.h"
#include "namonedvar.nam.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_SETUP',0,ZHOOK_HANDLE)

!* Read T, q, rh' background error correlations   
KERROR = 0
CALL ONEDVAR_GET_BGCOR(YDDIMV,KNPROC, KMYPROC, KERROR, KFILE_ID)
IF (KERROR /= 0) CALL ABOR1 ('ONEDVAR_SETUP: ONEDVAR_GET_BGCOR PROBLEM')   

!* Set default constants
RLIMIT_SF         = 0.3_JPRB
RLIMIT_AN_DEP     = 1.0_JPRB
RLIMIT_INC        = 0.2_JPRB
RLIMIT_LAT_1DV    = 0.85_JPRB
RLIMIT_SD_1DV     = 1.0E+05
RLIMIT_ERR        = 50.0_JPRB
RCONVERGENCE      = 0.01_JPRB
REPSG_MAX         = 0.1_JPRB
N_SATSENS         = 1          ! actual number of satellite sensors wanted
ISAT_ID   (:)     = 0          
ISENS_ID  (:)     = 0
ISTREAM1D_ID (:)  = 1
STREAM1D_NUM     = 1
STREAM1D_MODE (:) = 0
RCONVERGENCE      = 0.01_JPRB
REPSG_MAX         = 0.1_JPRB
RAN_ERR           = 0.3_JPRB
LERAIN_ANERR      = .TRUE.
LERAIN_LINTEST    = .TRUE.
LERAIN_ADJTEST    = .TRUE.
LERAIN_LB         = .TRUE.
RSIG_UV10         = 1.5_JPRB
ZENANGLE(:)       = 53.1_JPRB

!* Read namelist
CALL POSNAM (NULNAM,'NAMONEDVAR')
READ (NULNAM,NAMONEDVAR)
 
WRITE (NULOUT,*) ' Setup of ONEDVAR for cloudy/rainy microwave obs:            '
WRITE (NULOUT,*) ' Snow fraction limit:        ', RLIMIT_SF                     
WRITE (NULOUT,*) ' AN scaled dep. growth limit:', RLIMIT_AN_DEP                                   
WRITE (NULOUT,*) ' Rel. TCWV increment limit:  ', RLIMIT_INC                   
WRITE (NULOUT,*) ' Latitude limit:             ', RLIMIT_LAT_1DV
WRITE (NULOUT,*) ' OBS/Grid max. distance:     ', RLIMIT_SD_1DV
WRITE (NULOUT,*) ' Convergence target:         ', RCONVERGENCE 
WRITE (NULOUT,*) ' Convergence limit:          ', REPSG_MAX
WRITE (NULOUT,*) ' Maximum observation error   ', RLIMIT_ERR
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' Satellite - sensor table: these instruments are compatible with 1DVar '
WRITE (NULOUT,*) ' --------------------------------------------------------------------- '
WRITE (NULOUT,*) ' Satellite*Sensors:          ', N_SATSENS
WRITE (NULOUT,*) ' Satellite IDs:              ', ISAT_ID  (1:N_SATSENS)
WRITE (NULOUT,*) ' Sensor IDs:                 ', ISENS_ID (1:N_SATSENS)
WRITE (NULOUT,"(' Zenith Angles: ',6f8.2)") ZENANGLE(1:N_SATSENS)
WRITE (NULOUT,*) ' 1DVar stream mapping:       ', ISTREAM1D_ID  (1:N_SATSENS)
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' 1DVar stream options'
WRITE (NULOUT,*) ' ----------------------------------------------------------------- '
WRITE (NULOUT,*) ' Number of 1DVar streams :    ', STREAM1D_NUM
WRITE (NULOUT,*) ' Active (1) or passive (0) :  ', STREAM1D_MODE (1:STREAM1D_NUM)
WRITE (NULOUT,*) ' ' 
WRITE (NULOUT,*) ' TCWV AN/FG error fraction:  ', RAN_ERR  
WRITE (NULOUT,*) ' TCWV AN-error calculation:  ', LERAIN_ANERR 
WRITE (NULOUT,*) ' 1D-Var H linearity test:    ', LERAIN_LINTEST 
WRITE (NULOUT,*) ' 1D-Var H adjoint test:      ', LERAIN_ADJTEST 
WRITE (NULOUT,*) ' Load Balancing:             ', LERAIN_LB 
WRITE (NULOUT,*) ' Passive monitoring of clear sky obs: ', LERAIN_CLEARSKY 
WRITE (NULOUT,*) ' 10m wind BG err. std. dev.: ', RSIG_UV10 

!* Read RTTOV clear-sky/scattering coefficients

INSENS=0  ! holds the number of FOUND sensors

IF (N_SATSENS > NMAX_SATSENS) THEN
  CALL ABOR1 ('ONEDVAR_SETUP: Too many satellites/sesnors requested: increase nmax_satsens')
ENDIF

! cycle through sensors WANTED 
DO ISATSENS = 1, N_SATSENS   

  LLSENSFOUND = .FALSE.
  
  DO JSATSENS = 1, KSAT
  
    IF ( ISAT_ID(ISATSENS) == KBUFRID (JSATSENS) .AND.&
      & ISENS_ID(ISATSENS) == KSENSOR(JSATSENS) ) THEN
      
      LLSENSFOUND = .TRUE.
      INSENS = INSENS + 1
      ONEDVAR_ID(INSENS)%BUFR_ID   = ISAT_ID(ISATSENS)    ! Sat BUFR ID, eg F08=241
      ONEDVAR_ID(INSENS)%SATSERIES = KRTSERIES(JSATSENS) ! Sat series. eg noaa=1, dmsp=2
      ONEDVAR_ID(INSENS)%SATID     = KRTID(JSATSENS)   ! Platform num. eg noaa17=17, f15=15
      ONEDVAR_ID(INSENS)%SENSID    = KSENSOR(JSATSENS) ! Sensor num., eg ssmi=6, amsua=3
      ONEDVAR_ID(INSENS)%NCHANNELS = KNRTCHANNELS(JSATSENS) ! number of channels 
      ONEDVAR_ID(INSENS)%ZENANGLE  = ZENANGLE(ISATSENS)     ! Zenith angle (degrees)
      ONEDVAR_ID(INSENS)%STREAM1D  = ISTREAM1D_ID(ISATSENS)  ! Which 1DVar stream to use
      
      IF (KSENSOR(JSATSENS) == 17) THEN
      
        ! Fix for AMSR-E to get correct platform number.
        ONEDVAR_ID (INSENS) % SATID = 2  
        
        ! Another fix to set number of channels to 10 (was 14)
        ! Channels 11 and 12 are missing due to a bug (ask Niels Borman)
        ! and set to RMDI in the observation data.
        ! Channels 13 and 14 are ...where?
        ONEDVAR_ID (INSENS) % NCHANNELS = 10 
        
      ENDIF
     
      IF (KSENSOR(JSATSENS) == 10) THEN
      
        ! The last 4 channels on SSMIS, at 60.792GHz, are not included in 
        ! the RTTOV-9 Mie tables, so we must avoid using them.
        ONEDVAR_ID (INSENS) % NCHANNELS = 20 
        
      ENDIF

    ENDIF 
      
    IF (LLSENSFOUND) EXIT
    
  ENDDO  
      
ENDDO    
N_SATSENS = INSENS ! set this to the number of FOUND sensors

IF (N_SATSENS == 0) THEN 
  WRITE(NULERR, *) 'No 1Dvar Satellites Found!'
  IF (LHOOK) CALL DR_HOOK ('ONEDVAR_SETUP',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! read in biases for all found sensors
DO ISATSENS=1,N_SATSENS
  CALL ONEDVAR_READ_SAT_BIAS(ONEDVAR_ID(ISATSENS), 10)    
ENDDO

! read in errors for all found sensors 
DO ISATSENS=1,N_SATSENS
  CALL ONEDVAR_READ_SAT_ERROR(ONEDVAR_ID(ISATSENS), KFILE_ID)
ENDDO
 
KERROR = 0
CALL ONEDVAR_GET_RTCOEFF (KNPROC, KMYPROC, KERROR, KFILE_ID,&
  & N_SATSENS, ONEDVAR_ID(1:N_SATSENS)%SATSERIES,&
  & ONEDVAR_ID(1:N_SATSENS)%SATID, ONEDVAR_ID(1:N_SATSENS)%SENSID )
IF (KERROR  /= 0) CALL ABOR1 ('ONEDVAR_SETUP: ONEDVAR_GET_RTCOEFF PROBLEM')

! Check the 1D-Var streams are correctly set up
IF (STREAM1D_NUM > NMAX_SATSENS) THEN
  CALL ABOR1 ('ONEDVAR_SETUP: Too many 1DVar streams requested')
ENDIF

IF ( ANY( ISTREAM1D_ID(1:N_SATSENS) > STREAM1D_NUM ) .OR.&
  & ANY( ISTREAM1D_ID(1:N_SATSENS) < 1 ) ) THEN
  CALL ABOR1 ('ONEDVAR_SETUP: Incorrect specification of 1D-Var streams in namelist')
ENDIF

IF ( ANY( STREAM1D_MODE(1:STREAM1D_NUM) > STREAM1D_ACTIVE ) .OR.&
  &  ANY( STREAM1D_MODE(1:STREAM1D_NUM) < STREAM1D_PASSIVE) ) THEN
  CALL ABOR1 ('ONEDVAR_SETUP: Incorrect specification of 1D-Var stream modes')
ENDIF

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_SETUP
