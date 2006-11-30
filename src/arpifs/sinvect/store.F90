SUBROUTINE STORE (KN,KFLAG,KREC,PFIELD)

!***  *STORE* - store/retrieve state vector for Lanczos routines

!**   Purpose.
!     --------

!**   Interface.
!     *CALL* *STORE(..)*

!        Explicit arguments :
!        --------------------
!        KN     : length of state vector
!        KFLAG  : mode flag
!               : KFLAG=1 - store Q
!               : KFLAG=2 - retrieve Q
!               : KFLAG=3 - store P
!               : KFLAG=4 - retrieve P
!        KREC   : record number                                  
!        PFIELD : state vector

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See Lanczos code

!     Externals.
!     ----------
!      MIO routines

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Roberto Buizza  and Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-08-24
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMLCZ   , ONLY : RLANBUF  ,NITERL

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KREC 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFIELD(KN) 
INTEGER(KIND=JPIM) :: JPMAXLL

PARAMETER (JPMAXLL=2)
INTEGER(KIND=JPIM) ::   IREC, J

LOGICAL :: LLSTORE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"


!     --------------------------------------------------

!*    1.  PREPARE IO BUFFERS.
!     -----------------------

IF (LHOOK) CALL DR_HOOK('STORE',0,ZHOOK_HANDLE)
IF(KFLAG <= 2) THEN
  IREC=JPMAXLL+KREC
ELSE
  IF(KREC > JPMAXLL) THEN
    WRITE(NULOUT,*) 'STORE: KREC > JPMAXLL',KREC,JPMAXLL
    CALL ABOR1 ('STORE: KREC > JPMAXLL')
  ENDIF
  IREC=KREC
ENDIF
IF(IREC > NITERL+2) THEN
  WRITE(NULOUT,*) 'STORE: IREC > NITERL+2 ',IREC,NITERL+2
  CALL ABOR1('STORE: IREC > NITERL+2')
ENDIF

!     --------------------------------------------------

!*    2.  ACTUAL STORE/RESTORE OF THE PAIR OF VECTORS.
!     ------------------------------------------------

LLSTORE=KFLAG == 1.OR.KFLAG == 3
IF (LLSTORE) THEN
  DO J=1,KN
    RLANBUF(J,IREC)=PFIELD(J)
  ENDDO
ELSE
  DO J=1,KN
    PFIELD(J)=RLANBUF(J,IREC)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STORE',1,ZHOOK_HANDLE)
END SUBROUTINE STORE
