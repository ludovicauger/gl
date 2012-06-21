!OCL  NOPREEX
SUBROUTINE SURCOF(KNMAX,PBASCO,PBASSI)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMCST   , ONLY : RPI
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL   ,NDGENL
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NBDYSZ
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF


#ifdef DOC
!**** *SURCOF - Computation of a basis of sinus-cosinus for independant
!               Fourier transforms.

!     Purpose.
!     --------

!     Computation of a basis of sinus-cosinus for independant
!     Fourier transforms.

!**   Interface.
!     ----------
!        *CALL* *SURCOF(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KNMAX     - truncation.

!        OUTPUT:
!          PBASCO    - basis of cosinus.
!          PBASSI    - basis of sinus.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP), after some SUGEM2 code. 

!     Modifications.
!     --------------
!        Original : FEB 1999
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KNMAX
REAL_B,INTENT(OUT)   :: PBASCO(KNMAX,NBDYSZ)
REAL_B,INTENT(OUT)   :: PBASSI(KNMAX,NBDYSZ)

! * LOCAL INTEGER:
INTEGER_M :: IGLG
INTEGER_M :: IROF
INTEGER_M :: JGL
INTEGER_M :: JLON
INTEGER_M :: JM

! * LOCAL REAL:
REAL_B :: ZDPISNL
REAL_B :: ZINCR
REAL_B :: ZLAM
REAL_B :: ZLAMFM

! ------------------------------------------------------------------

!*  1. COMPUTATION.
!   ---------------

DO JM=1,KNMAX
  DO JGL=NDGSAL,NDGENL
    IGLG=MYLATS(JGL)
    IF ((IGLG <= 0).OR.(IGLG >= NDGLG+1)) THEN
      ZINCR=RPI
    ELSE
      ZINCR=0._JPRB
    ENDIF
    ZDPISNL= _TWO_*RPI/REAL(NLOENG(IGLG),JPRB)
    IF( LMESSP )THEN
      IROF=NSTAGP(JGL)-1
    ELSE
      IROF=NSTAGP(JGL)
    ENDIF
    DO JLON = NSTA(NPTRFLOFF+JGL,MYSETB), &
     NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
      IROF=IROF+1
      ZLAM=ZINCR+ZDPISNL*REAL(JLON-1,JPRB)
      ZLAMFM=ZLAM*REAL(JM,JPRB)
      PBASCO(JM,IROF)=COS(ZLAMFM)
      PBASSI(JM,IROF)=SIN(ZLAMFM)
    ENDDO
  ENDDO
ENDDO

! ------------------------------------------------------------------

!*   2.    EXTRA-LONGITUDES EXTENSIONS.
!          ----------------------------

IF (.NOT.LMESSP) THEN
  DO JGL=NDGSAG,NDGENG
    IROF=NSTAGP(JGL)
    DO JM=1,KNMAX
      PBASCO(JM,0            +IROF)=PBASCO(JM,NLOENG(JGL)+IROF)
      PBASCO(JM,NLOENG(JGL)+1+IROF)=PBASCO(JM,1          +IROF)
      PBASCO(JM,NLOENG(JGL)+2+IROF)=PBASCO(JM,2          +IROF)
      PBASSI(JM,0            +IROF)=PBASSI(JM,NLOENG(JGL)+IROF)
      PBASSI(JM,NLOENG(JGL)+1+IROF)=PBASSI(JM,1          +IROF)
      PBASSI(JM,NLOENG(JGL)+2+IROF)=PBASSI(JM,2          +IROF)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SURCOF
