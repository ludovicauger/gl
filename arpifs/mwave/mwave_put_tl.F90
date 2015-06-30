SUBROUTINE MWAVE_PUT_TL(KLEN, YD_MWAVE_RAD)

!*****MWAVE_PUT_TL* - 4D-VAR RAIN ASSIMILATION 

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     PUT BRIGHTNESS TEMPERATURE_TL FROM GRID-POINT SPACE TO ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * MWAVE_PUT_TL()*  (FROM GP_MODEL_TL)

!        Explicit arguments :
!        --------------------

!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     23 April 2008   A. Geer   Extension to multiple sensors
!     01 Oct   2008   A. Geer   Initialise some more variables here
!     10 Jun   2009   A. Geer   Allow passive monitoring; per-channel errors
!     21 Sep   2010   A. Geer   All-sky AMSU-A
!     11-Jan-2012   Alan Geer   All-sky operator now works from HOP not CALLPAR

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : NR1EVENT
USE YOMMWAVE , ONLY : N_SATSENS, MWAVE_ID, MWAVE_OK, &
                    & MWAVE_REJECTOBS,MWAVE_RAD_TYPE
USE VARNO_MODULE, ONLY : VARNO
USE PARMWAVE , ONLY : NMAX_CHAN

IMPLICIT NONE

TYPE(MWAVE_RAD_TYPE), INTENT(INOUT) :: YD_MWAVE_RAD (:)
INTEGER(KIND=JPIM), INTENT(IN) :: KLEN

INTEGER(KIND=JPIM) :: JOBS
INTEGER(KIND=JPIM) :: IVNM, ICHAN, JBODY, IBODY, ICH
INTEGER(KIND=JPIM) :: ICMBDY
INTEGER(KIND=JPIM) :: ISAT
LOGICAL :: LLMWAVE_OK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_PUT_TL',0,ZHOOK_HANDLE)

IF ( N_SATSENS == 0 ) THEN
  IF (LHOOK) CALL DR_HOOK('MWAVE_PUT_TL',1,ZHOOK_HANDLE)
  RETURN
ENDIF

DO JOBS = 1,KLEN

  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Certain error conditions will reject whole observation
  LLMWAVE_OK=.TRUE.
  DO ICH=1,MWAVE_ID (ISAT) % NCHANNELS
    IF( MWAVE_REJECTOBS(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)) ) THEN

      LLMWAVE_OK=.FALSE.
      ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
      ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT%QC_FAILED)
      EXIT
    ENDIF 
  ENDDO

  ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  DO JBODY=1,ICMBDY
    IBODY = MLNKH2B(JOBS)+(JBODY-1)
    ICHAN = ROBODY(IBODY,MDBPPP)
    IVNM  = ROBODY(IBODY,MDBVNM)

    ! Make sure we only look at radiance body entries
    IF ( IVNM /= VARNO%RAWBT ) CYCLE

      DO ICH=1,NMAX_CHAN
        IF(ICHAN == ICH)THEN

          ! Status flag
          SATBODY(IBODY,MDB_DATUM_TBFLAG) = YD_MWAVE_RAD (JOBS) % SCREEN (ICH)

          IF ( MWAVE_OK(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)) ) THEN
            SATBODY (IBODY,MDB_TBVALUETL) = YD_MWAVE_RAD (JOBS) % TL (ICH)              
          ENDIF

          IF (.NOT. LLMWAVE_OK .OR. (.NOT. MWAVE_OK(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)))) THEN 
            ! Reject body entry
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
          ENDIF

          EXIT
        ENDIF
      ENDDO
  ENDDO
ENDDO
  
IF (LHOOK) CALL DR_HOOK('MWAVE_PUT_TL',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MWAVE_PUT_TL
