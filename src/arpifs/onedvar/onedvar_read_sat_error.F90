SUBROUTINE ONEDVAR_READ_SAT_ERROR(YD_ONEID, KFILE_ID)

! This IFS subroutine will read in the observation errors 
!  for the 1dvar for a specific sensor.

! ONEDVAR_READ_SAT_BIAS is called by ONEDVAR_SETUP

! Original Code: 13/10/2006  Chris O'Dell

! Modifications:

! 24-Aug-2007   Alan Geer   Read a channel/sat dependent departure threshold

!**** Modules
USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK,   DR_HOOK
USE YOMONEDVAR, ONLY: ONEDVAR_IDS
USE YOMLUN    , ONLY: NULERR

IMPLICIT NONE

! In/Out Variables
TYPE (ONEDVAR_IDS), INTENT(INOUT)  :: YD_ONEID  ! struct containing sat id's for a single sensor
INTEGER(KIND=JPIM), OPTIONAL, INTENT (IN) :: KFILE_ID      ! file logical unit number

! local variables
CHARACTER (LEN=256):: CLERRNAME  ! file name for the bias file
INTEGER(KIND=JPIM) :: IOERR, IFILEID, ICHANNEL_NUMBER, INSTRUMENT(3), ICHAN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! #include "onedvar_get_file_name.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_READ_SAT_ERROR',0,ZHOOK_HANDLE)

! 1. Construct file name based on id information. Use RTTOV method as a template.
! 2. Open file for reading.  Error if doesn't open correctly.
! 3. Read biases & place in yd_oneid struct.
! 4. Close file.

IFILEID = 10
IF (PRESENT(KFILE_ID)) IFILEID = KFILE_ID

!* Construct file name.
INSTRUMENT(1) = YD_ONEID % SATSERIES
INSTRUMENT(2) = YD_ONEID % SATID 
INSTRUMENT(3) = YD_ONEID % SENSID
CALL ONEDVAR_GET_FILE_NAME( IOERR, INSTRUMENT, CLERRNAME, .FALSE. )
IF ( IOERR /= 0 ) THEN
  WRITE (NULERR,*) ' Error in constructing Satellite Error File Name!'
  IF (LHOOK) CALL DR_HOOK('ONEDVAR_READ_SAT_ERROR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!* Open file
IOERR = 0
OPEN (IFILEID, FILE = TRIM(CLERRNAME), STATUS = 'old', IOSTAT = IOERR)
IF (IOERR /= 0) THEN
  WRITE (NULERR,*) ' No SSM/I error file ' // TRIM(CLERRNAME) // ' found!'
  IF (LHOOK) CALL DR_HOOK ('ONEDVAR_READ_SAT_ERROR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!* Read error and FG deparutre thresholds
READ (IFILEID,*) ! read header line
DO ICHAN = 1, YD_ONEID % NCHANNELS
  READ (IFILEID,*) ICHANNEL_NUMBER, YD_ONEID % ROBS_ERR(ICHAN), &
     &     YD_ONEID % RLIMIT_DEP(ICHAN)
ENDDO
CLOSE (IFILEID)

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_READ_SAT_ERROR',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_READ_SAT_ERROR
