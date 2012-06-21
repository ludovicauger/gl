SUBROUTINE GPMKTEND(KST,KEND,PTSPHY &
 &,PUT1,PVT1 ,PTT1 &
 &,PGFLT1 &
 &,PUT9,PVT9 ,PTT9 &
 &,PGFL &
 &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

#ifdef DOC
!**** *GPMKTEND - Convert t+dt values to tendencies 

!     Purpose. Convert t+dt values to tendencies before calling
!     -------- ECMWF physics

!**   Interface.
!     ----------
!        *CALL* *GPMKTEND(...)*

!        Explicit arguments : see CPGLAG, all names the same
!        -------------------- except for DOCTOR norm modifications

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 95-03-02 (From CPGLAG)
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 98-01-09 by E. Holm : Introduced spectral ozone
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KST
INTEGER_M,INTENT(IN) :: KEND
REAL_B,INTENT(IN)    :: PTSPHY
REAL_B,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL_B,INTENT(IN)    :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL:
INTEGER_M :: JLEV, JROF, JGFL
REAL_B :: ZTS_R

!     ------------------------------------------------------------------

IF(CDLOCK /= 'GPMKTEND') CALL ABOR1('GPMKTEND WRONG NUMBER OF ARGUMENTS')

ZTS_R=_ONE_/PTSPHY
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PUT1(JROF,JLEV)=(PUT1(JROF,JLEV)-PUT9(JROF,JLEV))*ZTS_R
    PVT1(JROF,JLEV)=(PVT1(JROF,JLEV)-PVT9(JROF,JLEV))*ZTS_R
    PTT1(JROF,JLEV)=(PTT1(JROF,JLEV)-PTT9(JROF,JLEV))*ZTS_R
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LT1) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=(PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-&
         &PGFL(JROF,JLEV,YGFLC(JGFL)%MP9))*ZTS_R
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPMKTEND
