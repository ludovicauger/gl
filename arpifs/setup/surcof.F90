!OCL  NOPREEX
SUBROUTINE SURCOF(KNMAX,PBASCO,PBASSI)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMCST   , ONLY : RPI
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL   ,NDGENl  ,NDLSM
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT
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
!        Modified by G> Radnoti 99/11/07  ALADIN geometry
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KNMAX
REAL_B,INTENT(OUT)   :: PBASCO(KNMAX,NGPTOT)
REAL_B,INTENT(OUT)   :: PBASSI(KNMAX,NGPTOT)

! * LOCAL INTEGER:
INTEGER_M :: IGLG
INTEGER_M :: IROF
INTEGER_M :: JGL
INTEGER_M :: JLON
INTEGER_M :: JM
INTEGER_M :: ISTLAT
INTEGER_M :: IENDLAT
INTEGER_M :: ISTLON
INTEGER_M :: IENDLON

! * LOCAL REAL:
REAL_B :: ZDPISNL
REAL_B :: ZINCR
REAL_B :: ZLAM
REAL_B :: ZLAMFM

! ------------------------------------------------------------------

!*  1.    COMPUTATION.
!         ------------

IF (LELAM) THEN
  DO JM=1,KNMAX
    ISTLAT=1
    IENDLAT=NDGENL

    IROF=1
    DO JGL =ISTLAT,IENDLAT
      IGLG=MYLATS(JGL)
      ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
      IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
      IF ((IGLG <= 0).OR.(IGLG >= NDGLG+1)) THEN
        ZINCR=RPI
      ELSE
        ZINCR=0._JPRB
      ENDIF
      ZDPISNL=_TWO_*RPI/REAL(NLOENG(IGLG),JPRB)
      DO JLON=ISTLON,IENDLON
        ZLAM=ZINCR+ZDPISNL*REAL(JLON-1,JPRB)
        ZLAMFM=ZLAM*REAL(JM,JPRB)
        PBASCO(JM,IROF)=COS(ZLAMFM)
        PBASSI(JM,IROF)=SIN(ZLAMFM)      
        IROF=IROF+1
      ENDDO
    ENDDO
  ENDDO
ELSE
  DO JM=1,KNMAX
    DO JGL=NDGSAL,NDGENL
      IGLG=MYLATS(JGL)
      IF ((IGLG <= 0).OR.(IGLG >= NDGLG+1)) THEN
        ZINCR=RPI
      ELSE
        ZINCR=_ZERO_
      ENDIF
      ZDPISNL= _TWO_*RPI/REAL(NLOENG(IGLG),JPRB)
      IROF=NSTAGP(JGL)-1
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
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SURCOF
