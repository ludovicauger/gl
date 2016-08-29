SUBROUTINE ONEDVAR_READ_SAT_BIAS( YDONE_ID, &  ! inout
                                & kfile_id )  ! in


! This IFS subroutine will read in the biases for the 1dvar for a specific sensor.

! ONEDVAR_READ_SAT_BIAS is called by ONEDVAR_SETUP

! Original Code: 13/10/2006  Chris O'Dell

! Modifications:


!**** Modules
USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK, DR_HOOK
USE YOMLUN    , ONLY: NULERR
USE YOMONEDVAR, ONLY: ONEDVAR_IDS
USE PARONEDVAR, ONLY: NPRED_BIAS

IMPLICIT NONE

! In/Out Variables
TYPE(ONEDVAR_IDS), INTENT(INOUT)  :: YDONE_ID  ! struct containing sat id's for a single sensor
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: KFILE_ID  ! file logical unit number

! local variables
CHARACTER (LEN=256):: CLBIASNAME  ! file name for the bias file
INTEGER(KIND=JPIM) :: IOERR, IFILEID, INSTRUMENT(3), ICHAN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!#include "onedvar_get_file_name.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_READ_SAT_BIAS',0,ZHOOK_HANDLE)

! 1. Construct file name based on id information. Use RTTOV method as a template.
! 2. Open file for reading.  Error if doesn't open correctly.
! 3. Read biases & place in ydone_id struct.
! 4. Close file.

IFILEID = 10
IF (PRESENT(KFILE_ID)) IFILEID = KFILE_ID

!* Construct bias file name.
INSTRUMENT(1) = YDONE_ID % SATSERIES
INSTRUMENT(2) = YDONE_ID % SATID 
INSTRUMENT(3) = YDONE_ID % SENSID
CALL ONEDVAR_GET_FILE_NAME( IOERR, INSTRUMENT, CLBIASNAME, .TRUE. )
IF ( IOERR /= 0 ) THEN
  WRITE (NULERR,*) ' Error in constructing Satellite Bias File Name!'
  IF (LHOOK) CALL DR_HOOK('ONEDVAR_READ_SAT_BIAS',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!* Open bias file
IOERR = 0
OPEN (IFILEID, FILE = TRIM(CLBIASNAME), STATUS = 'old', IOSTAT = IOERR)
IF (IOERR /= 0) THEN
  WRITE (NULERR,*) ' No SSM/I bias correction file ' // TRIM(CLBIASNAME) // ' found!'
  IF (LHOOK) CALL DR_HOOK ('ONEDVAR_READ_SAT_BIAS',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!* Read bias correction coefficients 
READ (IFILEID,*) ! read header line
DO ICHAN = 1, YDONE_ID % NCHANNELS
  READ (IFILEID,*) YDONE_ID % ROBS_BIAS(ICHAN, 0:NPRED_BIAS)
ENDDO
CLOSE (IFILEID)

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_READ_SAT_BIAS',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_READ_SAT_BIAS
