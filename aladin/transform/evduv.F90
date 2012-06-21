SUBROUTINE EVDUV (KM,KFLEV,PVORDIV,KVOR,KDIV,KDIMVORDIV,PUV,KU,KV,KDIMUV,PMEANU,PMEANV)

!**** *EVDUV* - VOR & DIV to U & V

!     Purpose.
!     --------
!       U and V computation in spectral space from VOR AND DIV,
!       the y-derivatives of VOR (in U) and DIV (in V) and the
!       mean U and V (PMEANU and PMEANV)

!**   Interface.
!     ----------
!        *CALL* *EVDUV(KM,KFLEV,PVOR,PDIV,PU,PV,PMEANU,PMEANV)

!        Explicit arguments :  KM   : zonal wavenumber
!        ------------------    KFLEV : number of levels
!                              PVOR  : spectral vorticity
!                              PDIV  : spectral divergence
!                              PU    : spectral u-wind
!                              PV    : spectral v-wind
!                              PMEANU: mean U
!                              PMEANV: mean V
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!     Author.
!     -------
!        ALADIN/MICECO
!     Modifications.
!     --------------
!        Original : 92-03
!        Modified : 95-07-25 A. Horanyi, for trajectory handling
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 98-03-31 R. El Khatib Mean wind as argument of subroutine
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMGEO   , ONLY : EXWN
USE YEMLAP   , ONLY : NCPL2M   ,RLEPINM  ,NPME


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KM, KFLEV, KVOR, KDIV, KDIMVORDIV, KU, KV, KDIMUV
REAL_B, INTENT(IN)  :: PVORDIV(KDIMVORDIV,NDGLSUR)
REAL_B, INTENT(IN)  :: PMEANU(KFLEV), PMEANV(KFLEV)
REAL_B, INTENT(INOUT) :: PUV(KDIMUV,NDGLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JF, JGL, JI, JL, JLEV, JR

!     LOCAL REAL SCALARS
REAL_B :: ZJM



!*    1. COMPUTATION OF U AND V (except the mean)
!        ----------------------------------------

CALL ESPNSDE(KM,KFLEV,PVORDIV,KVOR,KDIMVORDIV,PUV,KU,KDIMUV)
CALL ESPNSDE(KM,KFLEV,PVORDIV,KDIV,KDIMVORDIV,PUV,KV,KDIMUV)

ZJM=REAL(KM,JPRB)*EXWN
DO JF=1,KFLEV
  JR = 2*(JF-1)+1
  JI = JR+1
  DO JGL=1,NCPL2M(KM)
    IN=(JGL-1)/2
    PUV (KU-1+JR,JGL) = RLEPINM(NPME(KM)+IN)*(-ZJM*PVORDIV(KDIV-1+JI,JGL)-PUV(KU-1+JR,JGL))
    PUV (KU-1+JI,JGL) = RLEPINM(NPME(KM)+IN)*( ZJM*PVORDIV(KDIV-1+JR,JGL)-PUV(KU-1+JI,JGL))
    PUV (KV-1+JR,JGL) = RLEPINM(NPME(KM)+IN)*(-ZJM*PVORDIV(KVOR-1+JI,JGL)+PUV(KV-1+JR,JGL))
    PUV (KV-1+JI,JGL) = RLEPINM(NPME(KM)+IN)*( ZJM*PVORDIV(KVOR-1+JR,JGL)+PUV(KV-1+JI,JGL))
  ENDDO
ENDDO


!*    2. RECOVERY OF THE MEAN U AND V
!        -----------------------------

IF (KM == 0) THEN
  DO JLEV = 1, KFLEV
    JL=2*(JLEV-1)+1
    PUV(KU-1+JL,1) = PMEANU(JLEV)
    PUV(KV-1+JL,1) = PMEANV(JLEV)
  ENDDO
ENDIF

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE EVDUV
