SUBROUTINE GPMKTEND(KST,KEND,PTSPHY,&
 & PUT1,PVT1 ,PTT1,&
 & PGFLT1,&
 & PUT9,PVT9 ,PTT9,&
 & PGFL,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad and D. Salmond (Feb 2006): adapt to LPC_FULL.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IYGFLC_MP9(YGFL%NUMFLDS)
INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL
REAL(KIND=JPRB) :: ZTS_R
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "define_pointers_mp9.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPMKTEND',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(CDLOCK /= 'GPMKTEND') CALL ABOR1('GPMKTEND WRONG NUMBER OF ARGUMENTS')

CALL DEFINE_POINTERS_MP9(KYGFLC_MP9=IYGFLC_MP9)

ZTS_R=1.0_JPRB/PTSPHY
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
         & PGFL(JROF,JLEV,IYGFLC_MP9(JGFL)))*ZTS_R  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPMKTEND',1,ZHOOK_HANDLE)
END SUBROUTINE GPMKTEND
