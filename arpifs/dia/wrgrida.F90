SUBROUTINE WRGRIDA(KNUMER)

!     Purpose.
!     --------
!        Write out the model surface fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRGRIDA(KNUMER)

!        Explicit arguments : KNUMER : logical unit number of the file
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original 18-Mar-2010 (From WRMLPPA)
!            14-Jan-2011 Use WRGRIDA_MOD (P.Marguinaud)
!     -------------------------------------------------------------------------

USE PARKIND1   ,ONLY : JPIM     ,JPRB
USE YOMHOOK    ,ONLY : LHOOK,   DR_HOOK

USE WRGRIDA_MOD, ONLY : WRGRIDA_COUNT, WRGRIDA_SELECT
USE YOMGEM     , ONLY : NGPTOT

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KNUMER

!     ------------------------------------------------------------------

REAL (KIND=JPRB),    ALLOCATABLE :: ZREAL (:,:)
CHARACTER (LEN=8),   ALLOCATABLE :: CLPREF (:)
CHARACTER (LEN=16),  ALLOCATABLE :: CLSUFF (:)
INTEGER (KIND=JPIM), ALLOCATABLE :: ILEV (:)
INTEGER (KIND=JPIM) :: IFNUM, IFCUR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "wrgp2fa.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGRIDA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IFNUM = 0
CALL WRGRIDA_COUNT (IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (ZREAL (NGPTOT, IFNUM), CLPREF (IFNUM), &
          & CLSUFF (IFNUM), ILEV (IFNUM))

  IFCUR = 0
  CALL WRGRIDA_SELECT (ZREAL, CLPREF, CLSUFF, ILEV, IFCUR)

  CALL WRGP2FA (ZREAL, CLPREF, ILEV, CLSUFF, IFNUM, KNUMER)

  DEALLOCATE (ZREAL, CLPREF, CLSUFF, ILEV)

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGRIDA',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE WRGRIDA


