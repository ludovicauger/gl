SUBROUTINE MWAVE_READ_SAT_ERROR(YD_MWAVEID, KFILE_ID)

! This IFS subroutine will read in the observation errors 
! for the all-sky assimilation of mwave imagers, for a 
! specific sensor.

! Original Code: 13/10/2006  Chris O'Dell

! Modifications:

! 24-Aug-2007   Alan Geer   Read a channel/sat dependent departure threshold
! 15-Apr-2008   Alan Geer   Modified to use in the 4D-Var code 
! 23-Sep-2008   Alan Geer   Read channel for adjoint sensitivity test
! 10-Jun-2009   Alan Geer   Read parameters for FG error estimation for BGQC
! 22-sep-2010   Alan Geer   Generic "cloud proxy" variable; channel type indicator
! 01-dec-2014   John Hague  Only ask zero reads mwave data
! 27-Nov_2015   Alan Geer   Flexible "alpha" variable in error model
! 13-Jan-2015   Alan Geer   "Clear-sky in all-sky" option

!**** Modules
USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK,   DR_HOOK
USE YOMMWAVE  , ONLY: MWAVE_IDS, RSPLIT_OBS_ERR
USE YOMLUN    , ONLY: NULERR

USE YOMMP0  , ONLY : MYPROC
USE MPL_BROADCAST_MOD, ONLY : MPL_BROADCAST

IMPLICIT NONE

! In/Out Variables
TYPE (MWAVE_IDS), INTENT(INOUT)           :: YD_MWAVEID ! struct containing sat id's for a single sensor
INTEGER(KIND=JPIM), OPTIONAL, INTENT (IN) :: KFILE_ID   ! file logical unit number

! local variables
CHARACTER (LEN=256):: CLERRNAME  ! file name 
INTEGER(KIND=JPIM) :: IOERR, IFILEID, ICHANNEL_NUMBER, INSTRUMENT(3), ICHAN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "mwave_get_filename.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_READ_SAT_ERROR',0,ZHOOK_HANDLE)

IFILEID = 10
IF (PRESENT(KFILE_ID)) IFILEID = KFILE_ID

!* Construct file name.
INSTRUMENT(1) = YD_MWAVEID % SATSERIES
INSTRUMENT(2) = YD_MWAVEID % SATID 
INSTRUMENT(3) = YD_MWAVEID % SENSID
CALL MWAVE_GET_FILENAME( IOERR, INSTRUMENT, CLERRNAME )
IF ( IOERR /= 0 ) THEN
  WRITE (NULERR,*) ' Error in constructing Satellite Error File Name!'
  CALL ABOR1 ('MWAVE_READ_SAT_ERROR: Error making filename')
  IF (LHOOK) CALL DR_HOOK('MWAVE_READ_SAT_ERROR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!* Open file
IF(MYPROC.EQ.1) THEN
  IOERR = 0
  ! if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR:open',0,zhook_handle.open)
  OPEN (IFILEID, FILE = TRIM(CLERRNAME), STATUS = 'old', IOSTAT = IOERR)
  ! if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR:open',1,zhook_handle.open)
  IF (IOERR /= 0) THEN
    WRITE (NULERR,*) ' No observation error file ' // TRIM(CLERRNAME) // ' found!'
    CALL ABOR1 ('MWAVE_READ_SAT_ERROR: mwave observation error file missing')
    IF (LHOOK) CALL DR_HOOK ('MWAVE_READ_SAT_ERROR',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
ENDIF

! Initialise (where it may not be available in file)
YD_MWAVEID % ALPHA_SEA (:)  = RSPLIT_OBS_ERR
YD_MWAVEID % ALPHA_LAND (:) = RSPLIT_OBS_ERR

IF(MYPROC.EQ.1) THEN
  READ (IFILEID,*) ! read header line
  READ (IFILEID,*) ! read header line
  DO ICHAN = 1, YD_MWAVEID % NCHANNELS
    READ (IFILEID,*) ICHANNEL_NUMBER, &
        & YD_MWAVEID % RTOT_ERR_CLR (ICHAN), &
        & YD_MWAVEID % RTOT_ERR_CLD (ICHAN), &
        & YD_MWAVEID % RTOT_ERR_SI_CLR (ICHAN), &   
        & YD_MWAVEID % RTOT_ERR_SI_CLD (ICHAN), &   
        & YD_MWAVEID % RFG_ERR_CLR (ICHAN),  &   ! FG error used in BGQC
        & yd_mwaveid % rcprox_clr (ichan),   &   ! FG error used in BGQC
        & yd_mwaveid % rcprox_cld (ichan),   &   ! FG error used in BGQC
        & yd_mwaveid % si_clr (ichan),       &   
        & yd_mwaveid % si_cld (ichan),       &   
        & yd_mwaveid % alpha_sea (ichan),    &
        & yd_mwaveid % alpha_land (ichan),   &
        & yd_mwaveid % beta_sea (ichan),     &
        & yd_mwaveid % beta_land (ichan),    &
        & yd_mwaveid % lclear (ichan),       &
        & yd_mwaveid % chantype   (ichan)
  ENDDO
  READ (IFILEID,*) ! read comment line
  READ (IFILEID,*) YD_MWAVEID%GENERIC_CPROX_CLR_SEA, YD_MWAVEID%GENERIC_CPROX_CLR_LAND
ENDIF
CALL MPL_BROADCAST(ICHANNEL_NUMBER,KTAG=1,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RTOT_ERR_CLR   (1:YD_MWAVEID%NCHANNELS),KTAG=3,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RTOT_ERR_CLD   (1:YD_MWAVEID%NCHANNELS),KTAG=4,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RTOT_ERR_SI_CLR(1:YD_MWAVEID%NCHANNELS),KTAG=5,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RTOT_ERR_SI_CLD(1:YD_MWAVEID%NCHANNELS),KTAG=6,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RFG_ERR_CLR    (1:YD_MWAVEID%NCHANNELS),KTAG=7,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RCPROX_CLR     (1:YD_MWAVEID%NCHANNELS),KTAG=8,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%RCPROX_CLD     (1:YD_MWAVEID%NCHANNELS),KTAG=9,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%SI_CLR         (1:YD_MWAVEID%NCHANNELS),KTAG=10,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%SI_CLD         (1:YD_MWAVEID%NCHANNELS),KTAG=11,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%ALPHA_SEA      (1:YD_MWAVEID%NCHANNELS),KTAG=12,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%ALPHA_LAND     (1:YD_MWAVEID%NCHANNELS),KTAG=13,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%BETA_SEA       (1:YD_MWAVEID%NCHANNELS),KTAG=14,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%BETA_LAND      (1:YD_MWAVEID%NCHANNELS),KTAG=15,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%LCLEAR         (1:YD_MWAVEID%NCHANNELS),KTAG=16,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%CHANTYPE       (1:YD_MWAVEID%NCHANNELS),KTAG=17,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%GENERIC_CPROX_CLR_SEA,  KTAG=18,CDSTRING='mwave_read_sat_error')
CALL MPL_BROADCAST(YD_MWAVEID%GENERIC_CPROX_CLR_LAND, KTAG=19,CDSTRING='mwave_read_sat_error')

! To allow a simple test for the clear population for diagnostic purposes, using the least 
! stringent "clear sky" population across all channels, in an ideal world with well-adjusted
! error models:
!YD_MWAVEID%GENERIC_CPROX_CLR_SEA  = MAXVAL(YD_MWAVEID%RCPROX_CLR(1:YD_MWAVEID%NCHANNELS))
!YD_MWAVEID%GENERIC_CPROX_CLR_LAND = MAXVAL(YD_MWAVEID%SI_CLR    (1:YD_MWAVEID%NCHANNELS))

IF(MYPROC.EQ.1) CLOSE (IFILEID)

IF (LHOOK) CALL DR_HOOK ('MWAVE_READ_SAT_ERROR',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_READ_SAT_ERROR
