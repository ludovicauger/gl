SUBROUTINE EVDUVAD (KM,KFLEV,PVOR,PDIV,PU,PV,PMEANU,PMEANV)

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


INTEGER_M, INTENT(IN) :: KM, KFLEV
REAL_B, INTENT(INOUT) :: PVOR(NDGLSUR,2*KFLEV),PDIV(NDGLSUR,2*KFLEV)
REAL_B, INTENT(OUT)  :: PMEANU(KFLEV), PMEANV(KFLEV)
REAL_B, INTENT(INOUT) :: PU(NDGLSUR,2*KFLEV),PV(NDGLSUR,2*KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JF, JGL, JI, JL, JLEV, JR

!     LOCAL REAL SCALARS
REAL_B :: ZJM



!*    1. RECOVERY OF THE MEAN U AND V
!        -----------------------------

IF (KM == 0) THEN
  DO JLEV = 1, KFLEV
    JL=2*(JLEV-1)+1
    PMEANU(JLEV) =  PU(1,JL)
    PMEANV(JLEV) =  PV(1,JL)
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

    PDIV(JGL,JI)=PDIV(JGL,JI)-ZJM*RLEPINM(NPME(KM)+IN)*PU(JGL,JR)
    PDIV(JGL,JR)=PDIV(JGL,JR)+ZJM*RLEPINM(NPME(KM)+IN)*PU(JGL,JI)

    PU (JGL,JR)=-RLEPINM(NPME(KM)+IN)*PU(JGL,JR)
    PU (JGL,JI)=-RLEPINM(NPME(KM)+IN)*PU(JGL,JI)

    PVOR(JGL,JI)=PVOR(JGL,JI)-ZJM*RLEPINM(NPME(KM)+IN)*PV(JGL,JR)
    PVOR(JGL,JR)=PVOR(JGL,JR)+ZJM*RLEPINM(NPME(KM)+IN)*PV(JGL,JI)

    PV (JGL,JR)= RLEPINM(NPME(KM)+IN)*PV(JGL,JR)
    PV (JGL,JI)= RLEPINM(NPME(KM)+IN)*PV(JGL,JI)

  ENDDO
ENDDO

CALL ESPNSDAD(KM,KFLEV,PVOR,PU)
CALL ESPNSDAD(KM,KFLEV,PDIV,PV)

RETURN
END SUBROUTINE EVDUVAD
