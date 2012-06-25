SUBROUTINE EGANISO(KPDG,P1,P2,P3,PGAMA,PTHETA)

!     PURPOSE
!     -------

!     This routine calculates the anisotropy coefficient and direction of the
!     principal axis of topography in final grid square,which are used in
!     parametrisation of the gravity wave drag.

!**   INTERFACE

!     CALL EGANISO(KPDG,P1,P2,P3,PGAMA,PTHETA)

!         KPDG-Number of points of final grid
!         P1,P2,P3-Input field with the components of topographic gradient
!                 correlation tensor
!         PGAMA-Output field-the anisotropy coefficient of orography in final
!               grid square(square value)
!         PTHETA-Output field-angle from x-axis to the principal axis of oro-
!                graphy in final grid square(radians)

!     METHOD
!     ------

!     Using the total topographic gradient correlation tensor(its eigen
!     values and eigen vectors )  the anisotropy coefficient and the direction
!     of principal axis of topography are calculated .
!     When the tensor is isotropic, the anisotropy is 1 and the direction is 0.

!     EXTERNAL
!     --------

!     NONE

!     AUTHORS
!     -------

!     E. Cordoneanu and M. Deque 92-02-15

!     MODIFICATION
!     ------------
!     E. Cordo 92-04-01:the final grid is ALADIN's grid
!     Modified 95-06-04  F90-LD
!     E. Cordo 96-12-10: concerning ZSECUR in PTHETA and sign of P3
!                        (GTOPT suplies -P3 in case of Aladin)
!     D. Giard 00-09-15: message passing
!     M. Szczech 01-03-14: Phasing ->AL15 (no more lmessp)
!    R. El Khatib : 01-12-06 Cleaning sm variables
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RPI
USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGLG
USE YOMGEM   , ONLY : NTSTAGP
USE YOMGC    , ONLY : GNORDL   ,GNORDM

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPDG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P1(KPDG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P2(KPDG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P3(KPDG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGAMA(KPDG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTHETA(KPDG) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADL(NDGLG)

INTEGER(KIND=JPIM) :: IADR, IPT, J, JI, JJ

REAL(KIND=JPRB) :: Z, ZGAMA, ZP3, ZPHI, ZSECUR, ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EGANISO',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1

ZSECUR=1.E-15_JPRB

DO J=1,KPDG
  P3(J)=-P3(J)
  Z=P1(J)-P2(J)
  ZZ=SQRT(Z**2+4*P3(J)**2)
  IF (P3(J) == 0.0_JPRB) THEN
    IF (Z >= 0.0_JPRB) THEN
      PTHETA(J)=0.0_JPRB
    ELSE
      PTHETA(J)=RPI*0.5_JPRB
    ENDIF
  ELSE
    ZP3=SIGN(1.0_JPRB,P3(J))*MAX(ZSECUR,ABS(P3(J)))
    PTHETA(J)=ATAN((-Z+ZZ)/ZP3*0.5_JPRB)
  ENDIF

  ZGAMA=P1(J)+P2(J)+ZZ
  IF (ZGAMA == 0.0_JPRB) THEN
    PGAMA(J)=1.0_JPRB
  ELSE
    PGAMA(J)=MIN(1.0_JPRB,MAX(0.0_JPRB,(P1(J)+P2(J)-ZZ)/MAX(ZSECUR,ZGAMA)))
  ENDIF
ENDDO

!   * Orientation with respect to the model grid

IPT=0
DO JJ=NDGUNG,NDGUXG
  DO JI=NDLUNG,NDLUXG
    IPT=IPT+1
    IADR=JI+IADL(JJ)
    IF (GNORDM(IADR) == 0.0_JPRB) THEN
      ZPHI=RPI*0.5_JPRB
    ELSE
      ZPHI=-ATAN(GNORDL(IADR)/GNORDM(IADR))
    ENDIF
    PTHETA(IPT)=PTHETA(IPT)+ZPHI
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EGANISO',1,ZHOOK_HANDLE)
END SUBROUTINE EGANISO
