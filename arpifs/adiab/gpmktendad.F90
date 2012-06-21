SUBROUTINE GPMKTENDAD(KST,KEND,PTSPHY &
 &,PUT1,PVT1 ,PTT1 &
 &,PGFLT1 &
 &,PUT9,PVT9 ,PTT9 &
 &,PGFL &
 &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

#ifdef DOC
!**** *GPMKTENDAD - Convert t+dt values to tendencies - adjoint

!     Purpose. Convert t+dt values to tendencies before calling
!     -------- ECMWF physics

!**   Interface.
!     ----------
!        *CALL* *GPMKTENDAD(...)*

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
!        J.F. Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!      Original : 96-01-08 (From GPMKTEND)
!      Modified 98-01-09 by E. Holm : Introduced ozone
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
REAL_B,INTENT(INOUT) :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)

! * INPUT-TEST:
CHARACTER*10,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL:
INTEGER_M :: JLEV, JROF, JGFL
REAL_B :: ZTS_R

!     ------------------------------------------------------------------

IF(CDLOCK /= 'GPMKTENDAD') CALL ABOR1('GPMKTENDAD: WRONG NUMBER OF ARGUMENTS')

ZTS_R=_ONE_/PTSPHY
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PUT9(JROF,JLEV)=PUT9(JROF,JLEV)-PUT1(JROF,JLEV)*ZTS_R
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)*ZTS_R
    PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-PVT1(JROF,JLEV)*ZTS_R
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)*ZTS_R
    PTT9(JROF,JLEV)=PTT9(JROF,JLEV)-PTT1(JROF,JLEV)*ZTS_R
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)*ZTS_R
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LT1) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PGFL(JROF,JLEV,YGFLC(JGFL)%MP9)=PGFL(JROF,JLEV,YGFLC(JGFL)%MP9)-&
         & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)*ZTS_R
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)*ZTS_R
      ENDDO
    ENDDO
  ENDIF
ENDDO
        
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPMKTENDAD
