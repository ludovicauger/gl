SUBROUTINE LAIDSPQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV, &
 & KFLDN,KFLDX,&
 & PDLAT,PDLO,KL0,&
 & PXSL,PXF)

#ifdef DOC
!**** *LAIDSPQM  -  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations
!                 using 4-points splines preserving
!                 quasi-monotonicity.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points QM interpolations.


!**   Interface.
!     ----------
!        *CALL* *LAIDSPQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                        ,KFLDN,KFLDX
!                        ,PDLO,KL0
!                        ,PXSL,PXF)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          PDLAT   - latitudinal distance
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXSL    - semi-lagrangian variable.

!        OUTPUT:
!          PXF     - interpolated variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINB.

!     Reference.
!     ----------
!        NUMERICAL RECIPES IN FORTRAN77: THE ART OF SCIENTIFIC COMPUTATION 
!        (c) Cambridge University Press
!        http://www.nr.com

!     Author.
!     -------
!        F. Vana, after the subroutines LAIDDI and LAIDSP
!        CHMI/ONPP *LACE*

!     Modifications.
!     --------------
!        Original : APRIL 2004
!        Modification : 
!        2005-02-15: F. Vana - phasing to CY29t2

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV)

!     ------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: Z11, Z12, Z21, Z22, &
 & ZDLAT, ZDLO, ZDLO1, ZDLO2, ZDLO3, ZVALLO, &
 & ZVALLO1, ZVALLO2, ZVALLO3, &
 & ZMAXX1, ZMAXX2, ZMAXY, ZMINX1, ZMINX2, ZMINY, &
 & ZYY1, ZYY2, ZA, ZB, ZC, ZD, &
 & Y0, Y1, Y2, Y3, ZCD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     LOCAL REAL FUNCTIONS
REAL(KIND=JPRB) :: YY1
REAL(KIND=JPRB) :: YY2
REAL(KIND=JPRB) :: FCD

!     ------------------------------------------------------------------

!     FUNCTIONS:
YY1(Y0,Y1,Y2,Y3)=2._JPRB/5._JPRB * &
 & ( 4._JPRB*Y0 - 9._JPRB*Y1 + 6._JPRB*Y2 - 1._JPRB*Y3)
YY2(Y0,Y1,Y2,Y3)=2._JPRB/5._JPRB * &
 & (-1._JPRB*Y0 + 6._JPRB*Y1 - 9._JPRB*Y2 + 4._JPRB*Y3)
FCD(ZCD)=ZCD*(ZCD*ZCD - 1._JPRB)/6._JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDSPQM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF

    ZDLAT =PDLAT(JROF,JLEV)

    ZDLO  =PDLO(JROF,JLEV,0)
    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)
    ZDLO3 =PDLO(JROF,JLEV,3)

    Z11=PXSL(KL0(JROF,JLEV,1)+1)
    Z21=PXSL(KL0(JROF,JLEV,1)+2)
    Z12=PXSL(KL0(JROF,JLEV,2)+1)
    Z22=PXSL(KL0(JROF,JLEV,2)+2)

!      interpolation.

    ZVALLO =PXSL(KL0(JROF,JLEV,0)+1) + ZDLO *&
     & ( PXSL(KL0(JROF,JLEV,0)+2)-PXSL(KL0(JROF,JLEV,0)+1) )

    ZYY1=YY1(PXSL(KL0(JROF,JLEV,1)  ),Z11,Z21, &
     &       PXSL(KL0(JROF,JLEV,1)+3))
    ZYY2=YY2(PXSL(KL0(JROF,JLEV,1)  ),Z11,Z21, &
     &       PXSL(KL0(JROF,JLEV,1)+3))
    ZB=ZDLO1
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZVALLO1= ZA*Z11 + ZB*Z21 + ZC*ZYY1 + ZD*ZYY2
    ZMAXX1=MAX(Z11,Z21)
    ZMINX1=MIN(Z11,Z21)
    ZVALLO1=MAX(ZMINX1,MIN(ZMAXX1,ZVALLO1))

    ZYY1=YY1(PXSL(KL0(JROF,JLEV,2)  ),Z12,Z22, &
     &       PXSL(KL0(JROF,JLEV,2)+3))
    ZYY2=YY2(PXSL(KL0(JROF,JLEV,2)  ),Z12,Z22, &
     &       PXSL(KL0(JROF,JLEV,2)+3))
    ZB=ZDLO2
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZVALLO2= ZA*Z12 + ZB*Z22 + ZC*ZYY1 + ZD*ZYY2
    ZMAXX2=MAX(Z12,Z22)
    ZMINX2=MIN(Z12,Z22)
    ZVALLO2=MAX(ZMINX2,MIN(ZMAXX2,ZVALLO2))

    ZVALLO3=PXSL(KL0(JROF,JLEV,3)+1) + ZDLO3*&
     &( PXSL(KL0(JROF,JLEV,3)+2)-PXSL(KL0(JROF,JLEV,3)+1) )

    ZYY1=YY1(ZVALLO ,ZVALLO1,ZVALLO2,ZVALLO3)
    ZYY2=YY2(ZVALLO ,ZVALLO1,ZVALLO2,ZVALLO3)
    ZB=ZDLAT
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    PXF(JROF,JLEV)=ZA*ZVALLO1+ZB*ZVALLO2+ZC*ZYY1+ZD*ZYY2
    ZMAXY=MAX(ZVALLO1,ZVALLO2)
    ZMINY=MIN(ZVALLO1,ZVALLO2)
    PXF(JROF,JLEV)=MAX(ZMINY,MIN(ZMAXY,PXF(JROF,JLEV)))

  ENDDO

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAIDSPQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDSPQM
