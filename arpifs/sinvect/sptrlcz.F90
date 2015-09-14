SUBROUTINE SPTRLCZ(YDGEOMETRY,YD_PVIN,KWTRMIN,KWTRMAX)

!     Purpose.
!     --------
!       Truncate a spectral state vector.
!       SPTRLCZ replaces SPTRLCZTL and SPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original : 02-08-02
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Leutbecher  12-May-2004 bugfix
!        M.Fisher 15-Feb-2013 CVA_DATA
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMLAP   , ONLY : YRLAP
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, DEALLOCATE_SPEC, ALLOCATE_SPEC
USE CONTROL_VECTORS

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
TYPE(CONTROL_VECTOR),INTENT(INOUT)  :: YD_PVIN
INTEGER(KIND=JPIM),INTENT(IN)       :: KWTRMIN 
INTEGER(KIND=JPIM),INTENT(IN)       :: KWTRMAX 

!     ------------------------------------------------------------------

TYPE(SPECTRAL_FIELD) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: JF, JM, IM, JS0, JS1, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPTRLCZ',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & MYMS=>YRLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPSURF=>YDMP%NPSURF, NPTRLL=>YDMP%NPTRLL, &
 & NPTRMS=>YDMP%NPTRMS, NUMLL=>YDMP%NUMLL)
!     ------------------------------------------------------------------

CALL ALLOCATE_SPEC(YL_ZSPEC,NFLEVL,NFLEVG,NUMP,MYMS,YD_PVIN%NSMAX,YD_PVIN%NMSMAX, &
 & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,YD_PVIN%NS3D,YD_PVIN%NS2D,CVA_DATA%NGRBVAR)

! This limitation could be removed to allow for model error SVs
! or combined SVs. YT.
IF (.NOT.YD_PVIN%LINITCV) CALL ABOR1('SPTRLCZ: No initial condition')

YL_ZSPEC=YD_PVIN%INITCV%DATA(:)


DO JF=1,YL_ZSPEC%NS3D
  DO JM=1,YL_ZSPEC%NUMP
    IM=MYMS(JM)
    DO JN=IM,YL_ZSPEC%NSMAX
      IF (JN<KWTRMIN .OR. JN>KWTRMAX) THEN
        JS0=YL_ZSPEC%NASM0(IM) + 2*(JN-IM)
        JS1=JS0+MIN(1,IM)
        YL_ZSPEC%SP3D(:,JS0:JS1,JF) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDDO

DO JF=1,YL_ZSPEC%NS2D
  DO JM=1,YL_ZSPEC%NUMP
    IM=MYMS(JM)
    DO JN=IM,YL_ZSPEC%NSMAX
      IF (JN<KWTRMIN .OR. JN>KWTRMAX) THEN
        JS0=YL_ZSPEC%NASM0(IM) + 2*(JN-IM)
        JS1=JS0+MIN(1,IM)
        YL_ZSPEC%SP2D(JS0:JS1,JF)= 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDDO

YD_PVIN%INITCV%DATA(:)=YL_ZSPEC

CALL DEALLOCATE_SPEC(YL_ZSPEC)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPTRLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE SPTRLCZ
