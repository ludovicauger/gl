SUBROUTINE EUVVDAD(KTAG,KM,KMLOC,KFLEV,PU,PV,PVOR,PDIV,PUB,PVB,LDB)

!**** *EUVVDAD* - VOR and DIV computation in spectral space from
!                U AND V. The computation is done in two steps :
!                y-derivatives and x-derivatives
!                (and saving the mean of u and v components) - adjoint
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVVDAD(KTAG,KM,KMLOC,KFLEV,PU,PV,PVOR,PDIV,PUB,PVB)

!        Explicit arguments :  KTAG  : Tag for distribution of mean wind
!        -------------------   KM    : Global meridional wavenumber
!                              KMLOC : Local wavenumber treated
!                              KFLEV : number of levels
!                              PU    : U COMPONENT (OUTPUT)
!                              PV    : V COMPONENT (OUTPUT)
!                              PVOR  : VORTICITY   (INPUT)
!                              PDIV  : DIVERGENCE  (INPUT)
!                              PUB   : Mean wind - U component
!                              PVB   : Mean wind - V component
!                              LDB   : .TRUE. to compute and distribute mean wind

!     Method.
!     -------

!     Externals.
!     ----------
!                MPE_SEND, MPE_RECV - Message passing communications
!                ABOR1


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EUVVD)
!     R. El Khatib : 98-04-01 mean wind as argument of subroutine
!     C. Fischer  : 99-04-22 Update for kmloc, ktag to prepare M.P.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG
USE YEMDIM   , ONLY : NDGLSUR
USE YEMGEO   , ONLY : EXWN     ,EYWN
USE YEMLAP   , ONLY : NCPL2M


IMPLICIT NONE


LOGICAL, INTENT(IN) :: LDB
INTEGER_M, INTENT(IN) :: KTAG, KM, KMLOC, KFLEV
REAL_B, INTENT(IN)  :: PVOR(NDGLSUR,2*KFLEV), PDIV(NDGLSUR,2*KFLEV)
REAL_B, INTENT(IN)  :: PUB(KFLEV), PVB(KFLEV)
REAL_B, INTENT(INOUT) :: PU (NDGLSUR,2*KFLEV), PV (NDGLSUR,2*KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJI, IJR, IN, IR, JF, JGL, JL

!     LOCAL REAL SCALARS
REAL_B :: ZIM, ZIN



!*    3. Save mean value of u and v into spa1
!        ------------------------------------
!        Only the PE which carries m=0 copies the mean wind

IF (LDB) THEN

  IF (KM == 0) THEN
    DO JL=1,KFLEV
      IR=2*JL-1
      PU(1,IR) =  PUB(JL)
      PV(1,IR) =  PVB(JL)
    ENDDO
  ENDIF

ENDIF


!*    2. Compute vorticity and divergence
!        --------------------------------

DO JGL=1,NCPL2M(KM),2
  IN=(JGL-1)/2
  ZIN=REAL(IN,JPRB)*EYWN
  DO JF=1,2*KFLEV
    PU(JGL  ,JF)   = PU(JGL  ,JF) - ZIN*PVOR(JGL+1,JF)
    PU(JGL+1,JF)   = PU(JGL+1,JF) + ZIN*PVOR(JGL  ,JF)
    PV(JGL  ,JF)   = PV(JGL  ,JF) + ZIN*PDIV(JGL+1,JF)
    PV(JGL+1,JF)   = PV(JGL+1,JF) - ZIN*PDIV(JGL  ,JF)
  ENDDO
ENDDO

!     1. Compute du/dx and dv/dx
!        -----------------------

ZIM=REAL(KM,JPRB)*EXWN
DO JF=1,KFLEV
  IJR=2*(JF-1)+1
  IJI=IJR+1
  DO JL=1,NDGLG
    PU(JL,IJI)= PU(JL,IJI)-ZIM*PDIV(JL,IJR)
    PU(JL,IJR)= PU(JL,IJR)+ZIM*PDIV(JL,IJI)
    PV(JL,IJI)= PV(JL,IJI)-ZIM*PVOR(JL,IJR)
    PV(JL,IJR)= PV(JL,IJR)+ZIM*PVOR(JL,IJI)
  ENDDO
ENDDO

RETURN
END SUBROUTINE EUVVDAD
