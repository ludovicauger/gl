SUBROUTINE MWAVE_SETUP (KNPROC, KMYPROC, KERROR, KFILE_ID, KSATGRP_DIM, KNRTCHANNELS)

!**** Set up coefficients, constants, namelist for
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Read RT-coeff files
!     2. Read Namelist

!     MWAVE_SETUP is called from RTSETUP

!     Modifications:

!     A. Geer       14-Apr-2008   Extension to mulitple sensors
!     A. Geer       23-Sep-2008   Deal with variable zenith angles; ajoint calc cutoffs
!     A. Geer        7-May-2009   Hack for SSMIS mie table missing channels 21-24
!     A. Geer       10-Jun-2009   Discover indices of channels at 19 and 37 GHz.
!     AJG / WB      10-Nov-2009   Discover channel wavenumber   
!     F. Karbou     16-Dec-2009   add ldmwave_land for land surface emissivity estimation.
!     A. Geer       21-Sep-2010   All-sky AMSU-A
!     A. Geer       13-Dec-2012   Remove snow scaling; add possibility of ICA in trajectories
!     F. Baordo     01-Feb-2013   SSMIS F17 obs over land introduced
!     A. Geer       04-Oct-2013   MHS; obs over sea-ice
!     A. Geer       10-Feb-2014   Optional M. Kazumori azimuth scheme
!     C. Lupu       19-Nov-2014   Updates to sensors and platform lists from rttov_consts
!     N. Bormann    03-Jun-2014   ATMS all-sky
!     H. Lawrence   20-Jun-2014   Add MWHS2 (allsky)
!     A. Geer       06-Oct-2014   Land/sea-ice for all SSMIS (activate F18)
!     A. Geer       16-Dec-2014   More generic treatment of cloud-proxy computation
!     A. Geer       26-Oct-2015   Add SAPHIR
!     P. Weston     07-Sep-2016   Allow use of AMSU-A over land

!**** Modules
USE YOMLUN,   ONLY: NULOUT, NULNAM

!* kind     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK,  ONLY: LHOOK, DR_HOOK

USE YOMMWAVE, ONLY: RLIMIT_SD, RLIMIT_LAT, LDMWAVE_TEST, &
  & N_SATSENS, MWAVE_ID, RLIMIT_OBS_ERR, &
  & RSPLIT_OBS_ERR, LDMWAVE_LAND, NICA_NUMBER, EMIS_FROM_RETRIEVAL_AND_ATLAS, &
  & IDEMIS_ASSIGN, RLIMIT_SI, LUSE_TAU_SCREENING, LDMWAVE_SEAICE, LDREVISED_AZIMUTH, &
  & CPROX_TYPE_P37, CPROX_TYPE_LWP, CPROX_TYPE_SI 
USE PARMWAVE, ONLY: NMAX_CHAN
USE YOMSATS,  ONLY: SATGRP_TABLE
USE RTTOV_CONST,  ONLY: INST_ID_AMSRE, &
  & INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS, INST_ID_ATMS, &
  & INST_ID_SSMIS, INST_ID_MWHS2, INST_ID_SAPHIR, PLATFORM_ID_EOS
USE YOMCOCTP, ONLY: NSSMI

IMPLICIT NONE      

INTEGER (KIND=JPIM), INTENT ( IN) :: KMYPROC
INTEGER (KIND=JPIM), INTENT ( IN) :: KNPROC
INTEGER (KIND=JPIM), INTENT ( IN) :: KFILE_ID
INTEGER (KIND=JPIM), INTENT ( IN) :: KSATGRP_DIM
INTEGER (KIND=JPIM), INTENT ( IN) :: KNRTCHANNELS(KSATGRP_DIM)
INTEGER (KIND=JPIM), INTENT (OUT) :: KERROR

REAL (KIND=JPRB), ALLOCATABLE :: ZSATS_CH_CWN(:,:)
REAL (KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER (KIND=JPIM) :: ISAT, IND_SAT(KSATGRP_DIM), ISURFACE_SCREENING

#include "abor1.intfb.h"  
#include "posnam.intfb.h"  
#include "mwave_get_rtcoeff.intfb.h"
#include "mwave_read_sat_error.intfb.h"
#include "nammwave.nam.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_SETUP',0,ZHOOK_HANDLE)

!* Set default constants
RLIMIT_SD        = 10000.0_JPRB
RLIMIT_LAT       = 0.866_JPRB

RLIMIT_OBS_ERR   = 80.0_JPRB

RSPLIT_OBS_ERR   = 1.0_JPRB

NICA_NUMBER      = 1

LDMWAVE_TEST     = .FALSE.
LDMWAVE_LAND     = .FALSE.
LDMWAVE_SEAICE   = .FALSE.
LDREVISED_AZIMUTH = .FALSE.
IDEMIS_ASSIGN    = EMIS_FROM_RETRIEVAL_AND_ATLAS
RLIMIT_SI        = 20.0_JPRB
LUSE_TAU_SCREENING = .FALSE.

!* Read Namelist
CALL POSNAM (NULNAM,'NAMMWAVE')
READ (NULNAM,NAMMWAVE)
 
WRITE (NULOUT,*) ' Namelist entries'
WRITE (NULOUT,*) ' Gridpoint-Obs. max. dist.:    ', RLIMIT_SD                   
WRITE (NULOUT,*) ' SIN(Latitude) limit:          ', RLIMIT_LAT                     
WRITE (NULOUT,*) ' Obs error computation limit:  ', RLIMIT_OBS_ERR     
WRITE (NULOUT,*) ' Error fraction given to obs:  ', RSPLIT_OBS_ERR                           
WRITE (NULOUT,*) ' Number of columns in ICA (traj only): ', NICA_NUMBER                                                   
WRITE (NULOUT,*) ' Linearity/adjoint test:       ', LDMWAVE_TEST
WRITE (NULOUT,*) ' Assimilation over land surface', LDMWAVE_LAND
WRITE (NULOUT,*) ' Assimilation over sea-ice     ', LDMWAVE_SEAICE
WRITE (NULOUT,*) ' Emissivity over land assignment type (0=Ret 1=Atlas 2=Ret&Atlas else=Const): ', IDEMIS_ASSIGN
WRITE (NULOUT,*) ' Scattering index limit over land (screen out obs if greater than): ', RLIMIT_SI
ISURFACE_SCREENING = 0
IF (LUSE_TAU_SCREENING) THEN
  ISURFACE_SCREENING = 1
ENDIF
WRITE (NULOUT,*) ' Surface screening over land (0=orography 1=tau): ', ISURFACE_SCREENING
WRITE (NULOUT,*) ' M. Kazumori revised ocean emis vs. azimuth', LDREVISED_AZIMUTH
 
!* Look for satellites requiring all-sky radiance processing
N_SATSENS=0
DO ISAT=1,KSATGRP_DIM
  IF( SATGRP_TABLE(ISAT)%CODETYPE == NSSMI .AND. &
    & SATGRP_TABLE(ISAT)%RTSERIES /= -9) THEN
    N_SATSENS          = N_SATSENS + 1
    IND_SAT(N_SATSENS) = ISAT
  ENDIF
ENDDO

IF ( N_SATSENS == 0 ) THEN
  !* No data for all-sky processing
  IF (LHOOK) CALL DR_HOOK ('MWAVE_SETUP',1,ZHOOK_HANDLE)
  RETURN
ENDIF

ALLOCATE( MWAVE_ID(N_SATSENS) )

DO ISAT=1,N_SATSENS

  ! Save satellite info in our own private table 
  MWAVE_ID(ISAT) % SATGRP    = IND_SAT(ISAT)                            ! Index in satgrp table
  MWAVE_ID(ISAT) % BUFR_ID   = SATGRP_TABLE( IND_SAT(ISAT) ) % BUFRID   ! Sat BUFR ID, eg F08=241
  MWAVE_ID(ISAT) % SATSERIES = SATGRP_TABLE( IND_SAT(ISAT) ) % RTSERIES ! Sat series. eg noaa=1, dmsp=2
  MWAVE_ID(ISAT) % SATID     = SATGRP_TABLE( IND_SAT(ISAT) ) % RTID     ! Platform num. eg noaa17=17, f15=15
  MWAVE_ID(ISAT) % SENSID    = SATGRP_TABLE( IND_SAT(ISAT) ) % SENSOR   ! Sensor num., eg ssmi=6, amsua=3
  MWAVE_ID(ISAT) % NCHANNELS = KNRTCHANNELS( IND_SAT(ISAT) )            ! number of channels 
  MWAVE_ID(ISAT) % OBS_OVER_LAND  = .FALSE.                             ! obs over land available for a sensor
  MWAVE_ID(ISAT) % OBS_OVER_SEAICE= .FALSE.                             ! obs over sea-ice available for a sensor
   
  IF (MWAVE_ID(ISAT) % SENSID == INST_ID_AMSRE) THEN

    ! A fix to set number of channels to 12 (was 14)
    ! Channels 11 and 12 are missing due to a bug (ask Niels Borman)
    ! and set to RMDI in the observation data.
    ! Channels 13 and 14 are ...where?
    MWAVE_ID (ISAT) % NCHANNELS = 12 

  ENDIF

  IF (MWAVE_ID(ISAT) % SATSERIES == PLATFORM_ID_EOS) THEN
  
    ! Fix for EOS-AQUA (AMSU-A and AMSR-E) to get correct platform number.
    MWAVE_ID (ISAT) % SATID = 2  
  
  ENDIF

  IF( ANY( MWAVE_ID(ISAT) % SENSID == &
   & (/INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_ATMS, INST_ID_MHS, INST_ID_MWHS2, INST_ID_SAPHIR/))) THEN

    ! With variable zenith angles and strong sensitivity to temperature
    ! interpolation, sounders must be treated in observation space
    ! (i.e. one R/T sim per observation)
    MWAVE_ID (ISAT) % LGRIDPOINT = .FALSE. 

    IF ( MWAVE_ID(ISAT) % SENSID == INST_ID_AMSUA ) THEN
      MWAVE_ID (ISAT) % CPROX_TYPE_OCEAN = CPROX_TYPE_LWP
      MWAVE_ID (ISAT) % CPROX_TYPE_LAND  = CPROX_TYPE_SI
    ELSE
      MWAVE_ID (ISAT) % CPROX_TYPE_OCEAN = CPROX_TYPE_SI
      MWAVE_ID (ISAT) % CPROX_TYPE_LAND  = CPROX_TYPE_SI
    ENDIF

  ELSE

    ! Conical sounders have constant zenith angles and can be
    ! treated in grid-point space (i.e. one R/T sim per grid point, 
    ! which is much faster in the lower resolution minimisations)
    MWAVE_ID (ISAT) % LGRIDPOINT = .TRUE.  

    ! All imagers (so far) have v/h 37 GHz channels for identifying cloud over ocean
    MWAVE_ID (ISAT) % CPROX_TYPE_OCEAN = CPROX_TYPE_P37
    MWAVE_ID (ISAT) % CPROX_TYPE_LAND  = CPROX_TYPE_SI

  ENDIF

  ! Allow observations over land and sea-ice
  IF( ANY( MWAVE_ID(ISAT) % SENSID == &
   & (/INST_ID_SSMIS, INST_ID_MHS, INST_ID_MWHS2, INST_ID_ATMS, INST_ID_AMSUA, INST_ID_SAPHIR/))) THEN
    IF ( LDMWAVE_LAND )   MWAVE_ID(ISAT) % OBS_OVER_LAND   = .TRUE.  
    IF ( LDMWAVE_SEAICE ) MWAVE_ID(ISAT) % OBS_OVER_SEAICE = .TRUE.  
  ENDIF

  ! Get observation errors from a data file
  CALL MWAVE_READ_SAT_ERROR( MWAVE_ID(ISAT), KFILE_ID)

ENDDO    

!* Read RTTOV clear-sky/scattering coefficients and get indices
!* of some useful channels. 
KERROR = 0
ALLOCATE(ZSATS_CH_CWN(N_SATSENS,NMAX_CHAN))

CALL MWAVE_GET_RTCOEFF (KNPROC, KMYPROC, KERROR, KFILE_ID, &
  & N_SATSENS, NMAX_CHAN, MWAVE_ID(:) % SATSERIES, MWAVE_ID(:) % SATID, MWAVE_ID(:) % SENSID, &
  & MWAVE_ID(:) % I19V, MWAVE_ID(:) % I19H, MWAVE_ID(:) % I22V, MWAVE_ID(:) % I37V, MWAVE_ID(:) % I37H, &
  & MWAVE_ID(:) % I50V, MWAVE_ID(:) % I50H, MWAVE_ID(:) % I91V, MWAVE_ID(:) % I91H, MWAVE_ID(:) % I150H, &
  & ZSATS_CH_CWN)

! "37v" channel ID will also be used (in an approximate sense) to refer to the 30 GHz channel 2 on AMSU-A
DO ISAT=1,N_SATSENS
  IF (MWAVE_ID(ISAT) % SENSID == INST_ID_AMSUA) THEN
    MWAVE_ID(ISAT) % I22V = 1
    MWAVE_ID(ISAT) % I37V = 2
    MWAVE_ID(ISAT) % I91V = 15
    MWAVE_ID(ISAT) % I91H = -1
  ENDIF
ENDDO

! Channel numbers for 183 GHz channels, where it's not easy to determine the +/- frequency from the rtcoef files.
DO ISAT=1,N_SATSENS

  MWAVE_ID(ISAT) % I183PM11   = -1
  MWAVE_ID(ISAT) % I183PM7    = -1  
  MWAVE_ID(ISAT) % I183PM4_5  = -1
  MWAVE_ID(ISAT) % I183PM3    = -1
  MWAVE_ID(ISAT) % I183PM1_8  = -1 
  MWAVE_ID(ISAT) % I183PM1    = -1 
  MWAVE_ID(ISAT) % I183PM0_2  = -1

  IF (MWAVE_ID(ISAT) % SENSID == INST_ID_SSMIS) THEN

    MWAVE_ID(ISAT) % I183PM7  = 9  
    MWAVE_ID(ISAT) % I183PM3  = 10
    MWAVE_ID(ISAT) % I183PM1  = 11 

  ELSEIF (MWAVE_ID(ISAT) % SENSID == INST_ID_MHS) THEN

    MWAVE_ID(ISAT) % I183PM7  = 5 
    MWAVE_ID(ISAT) % I183PM3  = 4
    MWAVE_ID(ISAT) % I183PM1  = 3 

  ELSEIF (MWAVE_ID(ISAT) % SENSID == INST_ID_ATMS) THEN

    MWAVE_ID(ISAT) % I183PM7   = 18
    MWAVE_ID(ISAT) % I183PM4_5 = 19
    MWAVE_ID(ISAT) % I183PM3   = 20
    MWAVE_ID(ISAT) % I183PM1_8 = 21
    MWAVE_ID(ISAT) % I183PM1   = 22

  ELSEIF (MWAVE_ID(ISAT) % SENSID == INST_ID_MWHS2) THEN

    MWAVE_ID(ISAT) % I183PM7    = 15
    MWAVE_ID(ISAT) % I183PM4_5  = 14
    MWAVE_ID(ISAT) % I183PM3    = 13
    MWAVE_ID(ISAT) % I183PM1_8  = 12 
    MWAVE_ID(ISAT) % I183PM1    = 11 

  ELSEIF (MWAVE_ID(ISAT) % SENSID == INST_ID_SAPHIR) THEN

    MWAVE_ID(ISAT) % I183PM11   = 6
    MWAVE_ID(ISAT) % I183PM7    = 5
    MWAVE_ID(ISAT) % I183PM4_5  = 4
    MWAVE_ID(ISAT) % I183PM3    = 3 
    MWAVE_ID(ISAT) % I183PM1    = 2 
    MWAVE_ID(ISAT) % I183PM0_2  = 1

  ENDIF

ENDDO
  
IF (KERROR  /= 0) CALL ABOR1 ('MWAVE_SETUP: MWAVE_GET_RTCOEFF PROBLEM')
WRITE (NULOUT,*) 'MWAVE_SETUP: DONE MWAVE_GET_RTCOEFF'

! now copy 2d array of channel cwns into mwave_id structure.
DO ISAT=1,N_SATSENS 
  MWAVE_ID(ISAT) % RCWN (:) = ZSATS_CH_CWN (ISAT,:)
ENDDO

DEALLOCATE(ZSATS_CH_CWN)

IF (LHOOK) CALL DR_HOOK ('MWAVE_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_SETUP
