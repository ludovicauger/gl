SUBROUTINE LAITSPQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PDLO,KL0,PDVER,PVINTDS,&
 & PXSL,PXF)

#ifdef DOC
!**** *LAITSPQMH  - semi-LAgrangian scheme:
!                   TRI-dimensional 32 points interpolations
!                   by natural 4 points cubic splines preserving
!                   quasi-monotonicity.

!     Purpose.
!     --------
!       Performs tri-dimensional 32 points QM interpolations.


!**   Interface.
!     ----------
!        *CALL* *LAITSPQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PDLAT,PDLO,KL0,PDVER,PVINTDS
!                      ,PXSL,PXF)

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
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights for linear vertical interpolation
!          PVINTDS - distances for vertical interpolation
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
!        Called by LARCIN.

!     Reference.
!     ----------
!        NUMERICAL RECIPES IN FORTRAN77: THE ART OF SCIENTIFIC COMPUTATION 
!        (c) Cambridge University Press
!        http://www.nr.com

!     Author.
!     -------
!        F. VANA , after the subroutines LAITSP and LAITQM
!        CHMI/ONPP  *LACE*. 

!     Modifications.
!     --------------
!        Original : APRIL 2004
!        F. Vana  16-Nov-2004  phasing to CY29T1
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPIA
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTDS(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 

!     ------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIA) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3,&
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2
INTEGER(KIND=JPIM) :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) ::  ZDLAT, ZDLO, ZDLO1,&
 & ZDLO2, ZDLO3, ZDVER, ZF111, ZF112, ZF121, &
 & ZF122, ZF211, ZF212, ZF221, ZF222, ZII, ZIILO1, &
 & ZIILO2, ZIS, ZISLO, ZISLO1, ZISLO2, ZISLO3, &
 & ZSI, ZSILO, ZSILO1, ZSILO2, ZSILO3, ZSS, &
 & ZSSLO1, ZSSLO2, ZMAXZ,  ZMINZ, &
 & ZMAXX1, ZMAXX2, ZMAXX3, ZMAXX4, ZMAXY1, ZMAXY2, &
 & ZMINX1, ZMINX2, ZMINX3, ZMINX4, ZMINY1, ZMINY2, &
 & Y0, Y1, Y2, Y3, ZCD, ZA, ZB, ZC, ZD, ZYY1, ZYY2, &
 & ZA1, ZA2, ZB1, ZB2, ZC1, ZC2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     LOCAL REAL FUNCTIONS
REAL(KIND=JPRB) :: YY1
REAL(KIND=JPRB) :: YY2
REAL(KIND=JPRB) :: FCD


!     FUNCTIONS:
YY1(Y0,Y1,Y2,Y3)=2._JPRB/5._JPRB * &
 & ( 4._JPRB*Y0 - 9._JPRB*Y1 + 6._JPRB*Y2 - 1._JPRB*Y3)
YY2(Y0,Y1,Y2,Y3)=2._JPRB/5._JPRB * &
 & (-1._JPRB*Y0 + 6._JPRB*Y1 - 9._JPRB*Y2 + 4._JPRB*Y3)
FCD(ZCD)=ZCD*(ZCD*ZCD - 1._JPRB)/6._JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITSPQM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IV0L1=1
IV0L2=2
IV1L0=  KPROMA
IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV1L3=3+KPROMA
IV2L0=IV1L0+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA
IV2L3=IV1L3+KPROMA
IV3L1=IV2L1+KPROMA
IV3L2=IV2L2+KPROMA

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZDVER =PDVER(JROF,JLEV)

    ZDLAT =PDLAT(JROF,JLEV)

    ZDLO  =PDLO(JROF,JLEV,0)
    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)
    ZDLO3 =PDLO(JROF,JLEV,3)

    ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
    ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
    ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
    ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
    ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
    ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)
    ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
    ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)

!     32 points interpolation.

    ZSSLO1=PXSL(KL0(JROF,JLEV,1)+IV0L1) + ZDLO1*&
     &( PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1) )
    ZSSLO2=PXSL(KL0(JROF,JLEV,2)+IV0L1) + ZDLO2*&
     &( PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1) )


    ZSILO =PXSL(KL0(JROF,JLEV,0)+IV1L1) + ZDLO *&
     &( PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1) )

    ZYY1=YY1(PXSL(KL0(JROF,JLEV,1)+IV1L0),ZF111,ZF211, &
     &       PXSL(KL0(JROF,JLEV,1)+IV1L3))
    ZYY2=YY2(PXSL(KL0(JROF,JLEV,1)+IV1L0),ZF111,ZF211, &
     &       PXSL(KL0(JROF,JLEV,1)+IV1L3))
    ZB=ZDLO1
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZSILO1=ZA*ZF111 + ZB*ZF211 + ZC*ZYY1 + ZD*ZYY2
    ZMAXX1=MAX(ZF111,ZF211)
    ZMINX1=MIN(ZF111,ZF211)
    ZSILO1=MAX(ZMINX1,MIN(ZMAXX1,ZSILO1))

    ZYY1=YY1(PXSL(KL0(JROF,JLEV,2)+IV1L0),ZF121,ZF221, &
     &       PXSL(KL0(JROF,JLEV,2)+IV1L3))
    ZYY2=YY2(PXSL(KL0(JROF,JLEV,2)+IV1L0),ZF121,ZF221, &
     &       PXSL(KL0(JROF,JLEV,2)+IV1L3))
    ZB=ZDLO2
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZSILO2=ZA*ZF121 + ZB*ZF221 + ZC*ZYY1 + ZD*ZYY2
    ZMAXX2=MAX(ZF121,ZF221)
    ZMINX2=MIN(ZF121,ZF221)
    ZSILO2=MAX(ZMINX2,MIN(ZMAXX2,ZSILO2))

    ZSILO3=PXSL(KL0(JROF,JLEV,3)+IV1L1) + ZDLO3*&
     &( PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1) )


    ZISLO =PXSL(KL0(JROF,JLEV,0)+IV2L1) + ZDLO *&
     &( PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1) )

    ZYY1=YY1(PXSL(KL0(JROF,JLEV,1)+IV2L0),ZF112,ZF212, &
     &       PXSL(KL0(JROF,JLEV,1)+IV2L3))
    ZYY2=YY2(PXSL(KL0(JROF,JLEV,1)+IV2L0),ZF112,ZF212, &
     &       PXSL(KL0(JROF,JLEV,1)+IV2L3))
    ZB=ZDLO1
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZISLO1=ZA*ZF112 + ZB*ZF212 + ZC*ZYY1 + ZD*ZYY2
    ZMAXX3=MAX(ZF112,ZF212)
    ZMINX3=MIN(ZF112,ZF212)
    ZISLO1=MAX(ZMINX3,MIN(ZMAXX3,ZISLO1))

    ZYY1=YY1(PXSL(KL0(JROF,JLEV,2)+IV2L0),ZF122,ZF222, &
     &       PXSL(KL0(JROF,JLEV,2)+IV2L3))
    ZYY2=YY2(PXSL(KL0(JROF,JLEV,2)+IV2L0),ZF122,ZF222, &
     &       PXSL(KL0(JROF,JLEV,2)+IV2L3))
    ZB=ZDLO2
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZISLO2=ZA*ZF122 + ZB*ZF222 + ZC*ZYY1 + ZD*ZYY2
    ZMAXX4=MAX(ZF122,ZF222)
    ZMINX4=MIN(ZF122,ZF222)
    ZISLO2=MAX(ZMINX4,MIN(ZMAXX4,ZISLO2))

    ZISLO3=PXSL(KL0(JROF,JLEV,3)+IV2L1) + ZDLO3*&
     &( PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1) )


    ZIILO1=PXSL(KL0(JROF,JLEV,1)+IV3L1) + ZDLO1*&
     &( PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1) )
    ZIILO2=PXSL(KL0(JROF,JLEV,2)+IV3L1) + ZDLO2*&
     &( PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1) )



    ZSS   = ZSSLO1 + ZDLAT * (ZSSLO2-ZSSLO1)

    ZYY1=YY1(ZSILO,ZSILO1,ZSILO2,ZSILO3)
    ZYY2=YY2(ZSILO,ZSILO1,ZSILO2,ZSILO3)
    ZB=ZDLAT
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZSI   = ZA*ZSILO1 + ZB*ZSILO2 + ZC*ZYY1 + ZD*ZYY2
    ZMAXY1=MAX(ZSILO1,ZSILO2)
    ZMINY1=MIN(ZSILO1,ZSILO2)
    ZSI=MAX(ZMINY1,MIN(ZMAXY1,ZSI))

    ZYY1=YY1(ZISLO,ZISLO1,ZISLO2,ZISLO3)
    ZYY2=YY2(ZISLO,ZISLO1,ZISLO2,ZISLO3)
    ZB=ZDLAT
    ZA=1.0_JPRB-ZB
    ZC=FCD(ZA)
    ZD=FCD(ZB)
    ZIS   = ZA*ZISLO1 + ZB*ZISLO2 + ZC*ZYY1 + ZD*ZYY2
    ZMAXY2=MAX(ZISLO1,ZISLO2)
    ZMINY2=MIN(ZISLO1,ZISLO2)
    ZIS=MAX(ZMINY2,MIN(ZMAXY2,ZIS))

    ZII   = ZIILO1 + ZDLAT * (ZIILO2-ZIILO1)

    IF (PVINTDS(JROF,JLEV,4) == 0.0_JPRB) THEN

      PXF(JROF,JLEV)=      ZSS &
       &     +(ZSI-ZSS)*PVINTDS(JROF,JLEV,2) &
       &     +(ZIS-ZSS)*PVINTDS(JROF,JLEV,3) &
       &     +(ZII-ZSS)*PVINTDS(JROF,JLEV,4)

    ELSE
     
      ZA1=(PVINTDS(JROF,JLEV,3)+PVINTDS(JROF,JLEV,2))/3._JPRB
      ZA2= PVINTDS(JROF,JLEV,3)                      /6._JPRB
      ZB1= PVINTDS(JROF,JLEV,3)                      /6._JPRB
      ZB2=(PVINTDS(JROF,JLEV,3)+PVINTDS(JROF,JLEV,4))/3._JPRB
      ZC1=(ZIS-ZSI)/PVINTDS(JROF,JLEV,3) - &
       & (ZSI-ZSS)/PVINTDS(JROF,JLEV,2)
      ZC2=(ZII-ZIS)/PVINTDS(JROF,JLEV,4) - &
       & (ZIS-ZSI)/PVINTDS(JROF,JLEV,3)

      ZYY1=(ZC1*ZB2-ZC2*ZB1)/(ZA1*ZB2-ZA2*ZB1)
      ZYY2=(ZC1*ZA2-ZC2*ZA1)/(ZB1*ZA2-ZB2*ZA1)
      ZB=ZDVER
      ZA=1.0_JPRB-ZB
      ZC=FCD(ZA) * &
       &  PVINTDS(JROF,JLEV,3)*PVINTDS(JROF,JLEV,3)
      ZD=FCD(ZB) * &
       &  PVINTDS(JROF,JLEV,3)*PVINTDS(JROF,JLEV,3)

      PXF(JROF,JLEV)= &
       & ZA*ZSI + ZB*ZIS + ZC*ZYY1 + ZD*ZYY2
      ZMAXZ=MAX(ZSI,ZIS)
      ZMINZ=MIN(ZSI,ZIS)
      PXF(JROF,JLEV)=MAX(ZMINZ,MIN(ZMAXZ,PXF(JROF,JLEV)))

    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITSPQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAITSPQM
