SUBROUTINE EVDUVAD (KM,KFLEV,PVORDIV,KVOR,KDIV,KDIMVORDIV,PUV,KU,KV,KDIMUV,PMEANU,PMEANV)

!**** *EVDUVAD* - VOR & DIV to U & V - adjoint

!     Purpose.
!     --------
!       U and V computation in spectral space from VOR AND DIV,
!       the y-derivatives of VOR (in U) and DIV (in V) and the
!       mean U and V (PMEANU and PMEANV) - adjoint

!**   Interface.
!     ----------
!        *CALL* *EVDUVAD(KM,KFLEV,PVOR,PDIV,PU,PV,PMEANU,PMEANV)

!        Explicit arguments :  KM   : zonal wavenumber
!        ------------------    KFLEV : number of levels
!                              PVOR  : spectral vorticity
!                              PDIV  : spectral divergence
!                              PU    : spectral u-wind
!                              PV    : spectral v-wind
!                              PMEANU: mean U
!                              PMEANV: mean V

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 95-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EVDUV)
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 98-03-31 R. El Khatib Mean wind as argument of subroutine
!        Modified : 99-04-22 C. Fischer Declare km kflev as intent(in)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMGEO   , ONLY : EXWN
USE YEMLAP   , ONLY : NCPL2M   ,RLEPINM  ,NPME


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KDIMUV,KDIMVORDIV,KU,KV,KVOR,KDIV,KM, KFLEV
REAL_B, INTENT(INOUT) :: PVORDIV(KDIMVORDIV,NDGLSUR)
REAL_B, INTENT(OUT)  :: PMEANU(KFLEV), PMEANV(KFLEV)
REAL_B, INTENT(INOUT) :: PUV(KDIMUV,NDGLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JF, JGL, JI, JL, JLEV, JR

!     LOCAL REAL SCALARS
REAL_B :: ZJM



!*    1. RECOVERY OF THE MEAN U AND V
!        -----------------------------

IF (KM == 0) THEN
  DO JLEV = 1, KFLEV
    JL=2*(JLEV-1)+1
    PMEANU(JLEV) =  PUV(KU-1+JL,1)
    PMEANV(JLEV) =  PUV(KV-1+JL,1)
  ENDDO
ENDIF

!*    2. COMPUTATION OF U AND V (except the mean)
!        ----------------------------------------

ZJM=REAL(KM,JPRB)*EXWN
DO JF=1,KFLEV
  JR = 2*(JF-1)+1
  JI = JR+1
  DO JGL=1,NCPL2M(KM)

    IN=(JGL-1)/2

    PVORDIV(KDIV-1+JI,JGL)=PVORDIV(KDIV-1+JI,JGL)-ZJM*RLEPINM(NPME(KM)+IN)*PUV(KU-1+JR,JGL)
    PVORDIV(KDIV-1+JR,JGL)=PVORDIV(KDIV-1+JR,JGL)+ZJM*RLEPINM(NPME(KM)+IN)*PUV(KU-1+JI,JGL)

    PUV (KU-1+JR,JGL)=-RLEPINM(NPME(KM)+IN)*PUV (KU-1+JR,JGL)
    PUV (KU-1+JI,JGL)=-RLEPINM(NPME(KM)+IN)*PUV (KU-1+JI,JGL)

    PVORDIV(KVOR-1+JI,JGL)=PVORDIV(KVOR-1+JI,JGL)-ZJM*RLEPINM(NPME(KM)+IN)*PUV(KV-1+JR,JGL)
    PVORDIV(KVOR-1+JR,JGL)=PVORDIV(KVOR-1+JR,JGL)+ZJM*RLEPINM(NPME(KM)+IN)*PUV(KV-1+JI,JGL)

    PUV (KV-1+JR,JGL)= RLEPINM(NPME(KM)+IN)*PUV (KV-1+JR,JGL)
    PUV (KV-1+JI,JGL)= RLEPINM(NPME(KM)+IN)*PUV (KV-1+JI,JGL)

  ENDDO
ENDDO

CALL ESPNSDAD(KM,KFLEV,PVORDIV,KVOR,KDIMVORDIV,PUV,KU,KDIMUV)
CALL ESPNSDAD(KM,KFLEV,PVORDIV,KDIV,KDIMVORDIV,PUV,KV,KDIMUV)

RETURN
END SUBROUTINE EVDUVAD
