SUBROUTINE LAIHVTQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PCLA,PDLO,KL0,PDVER,PVDERW,PDZ,&
 & PXSL,PXF)  

#ifdef DOC
!**** *LAIHVTQM  -  semi-LAgrangian scheme:
!                   TRI-dimensional interpolations with quasi-monotonic
!                   constraint.
!                     12 points horizontal interpolations.
!                     Hermite cubic vertical interpolations.

!     Purpose.
!     --------
!       Performs tri-dimensional interpolations.

!         ------------- Layer 'SS'

!         ------------- Layer 'SI'
!               O       (interpolation point).
!         ------------- Layer 'IS'

!         ------------- Layer 'II'

!         Horizontal interpolation: 12 points on layers 'SI' and 'IS'.
!                                   bilinear on layers 'SS' and 'II'.
!         Vertical interpolation: Hermite cubic interpolation.
!         Quasi-monotonic constraint is applied to horizontal and vertical
!         interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIHVTQM(...)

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
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights for linear vertical interpolation
!          PVDERW  - weights for computation of vertical derivatives.
!          PDZ     - weights for Hermite cubic vertical interpolation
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

!     Author.
!     -------
!        K. YESSAD
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : AUGUST 1996.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
!     INPUT:

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDERW(KPROMB,KFLEV,2,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDZ(KPROMB,KFLEV,4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 
! * OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3,&
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2, &
 & JLEV, JROF  

REAL(KIND=JPRB) :: PD, ZCLA2, ZCLA3, ZCLA4, ZDLAT, ZDLO, ZDLO1,&
 & ZDLO2, ZDLO3, ZDV1IS, ZDV1SI, ZDVER, ZF111, &
 & ZF112, ZF121, ZF122, ZF211, ZF212, ZF221, &
 & ZF222, ZII, ZIILO1, ZIILO2, ZIS, ZISLO, ZISLO1, &
 & ZISLO2, ZISLO3, ZMAXX1, ZMAXX2, ZMAXX3, ZMAXX4, &
 & ZMAXY1, ZMAXY2, ZMAXZ, ZMINX1, ZMINX2, ZMINX3, &
 & ZMINX4, ZMINY1, ZMINY2, ZMINZ, ZSI, ZSILO, &
 & ZSILO1, ZSILO2, ZSILO3, ZSS, ZSSLO1, ZSSLO2  
REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6._JPRB

REAL(KIND=JPRB) :: FCLO1
REAL(KIND=JPRB) :: FCLO2
REAL(KIND=JPRB) :: FCLO3
REAL(KIND=JPRB) :: FCLO4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

FCLO1(PD)=-PD*(PD-1.0_JPRB)*(PD-2.0_JPRB)*Z6_R
FCLO2(PD)= 0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)*(PD-1.0_JPRB)
FCLO3(PD)=-0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)* PD
FCLO4(PD)=PD*(PD-1.0_JPRB)*(PD+1.0_JPRB)*Z6_R

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAIHVTQM',0,ZHOOK_HANDLE)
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

    ZCLA2 =PCLA(JROF,JLEV,2)
    ZCLA3 =PCLA(JROF,JLEV,3)
    ZCLA4 =PCLA(JROF,JLEV,4)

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

!         Zonal interpolation.

    ZSSLO1=PXSL(KL0(JROF,JLEV,1)+IV0L1) + ZDLO1*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1) )  
    ZSSLO2=PXSL(KL0(JROF,JLEV,2)+IV0L1) + ZDLO2*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1) )  

    ZSILO =PXSL(KL0(JROF,JLEV,0)+IV1L1) + ZDLO *&
     & ( PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1) )  
    ZSILO1=PXSL(KL0(JROF,JLEV,1)+IV1L0)&
     & +FCLO2(ZDLO1)*&
     & ( ZF111-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +FCLO3(ZDLO1)*&
     & ( ZF211-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +FCLO4(ZDLO1)*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV1L3)-PXSL(KL0(JROF,JLEV,1)+IV1L0) )  
    ZMAXX1=MAX(ZF111,ZF211)
    ZMINX1=MIN(ZF111,ZF211)
    ZSILO1=MAX(ZMINX1,MIN(ZMAXX1,ZSILO1))
    ZSILO2=PXSL(KL0(JROF,JLEV,2)+IV1L0)&
     & +FCLO2(ZDLO2)*&
     & ( ZF121-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +FCLO3(ZDLO2)*&
     & ( ZF221-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +FCLO4(ZDLO2)*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV1L3)-PXSL(KL0(JROF,JLEV,2)+IV1L0) )  
    ZMAXX2=MAX(ZF121,ZF221)
    ZMINX2=MIN(ZF121,ZF221)
    ZSILO2=MAX(ZMINX2,MIN(ZMAXX2,ZSILO2))
    ZSILO3=PXSL(KL0(JROF,JLEV,3)+IV1L1) + ZDLO3*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1) )  

    ZISLO =PXSL(KL0(JROF,JLEV,0)+IV2L1) + ZDLO *&
     & ( PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1) )  
    ZISLO1=PXSL(KL0(JROF,JLEV,1)+IV2L0)&
     & +FCLO2(ZDLO1)*&
     & ( ZF112-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +FCLO3(ZDLO1)*&
     & ( ZF212-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +FCLO4(ZDLO1)*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV2L3)-PXSL(KL0(JROF,JLEV,1)+IV2L0) )  
    ZMAXX3=MAX(ZF112,ZF212)
    ZMINX3=MIN(ZF112,ZF212)
    ZISLO1=MAX(ZMINX3,MIN(ZMAXX3,ZISLO1))
    ZISLO2=PXSL(KL0(JROF,JLEV,2)+IV2L0)&
     & +FCLO2(ZDLO2)*&
     & ( ZF122-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +FCLO3(ZDLO2)*&
     & ( ZF222-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +FCLO4(ZDLO2)*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV2L3)-PXSL(KL0(JROF,JLEV,2)+IV2L0) )  
    ZMAXX4=MAX(ZF122,ZF222)
    ZMINX4=MIN(ZF122,ZF222)
    ZISLO2=MAX(ZMINX4,MIN(ZMAXX4,ZISLO2))
    ZISLO3=PXSL(KL0(JROF,JLEV,3)+IV2L1) + ZDLO3*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1) )  

    ZIILO1=PXSL(KL0(JROF,JLEV,1)+IV3L1) + ZDLO1*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1) )  
    ZIILO2=PXSL(KL0(JROF,JLEV,2)+IV3L1) + ZDLO2*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1) )  

!         Meridian interpolation.

    ZSS   = ZSSLO1 + ZDLAT * (ZSSLO2-ZSSLO1)
    ZSI   = ZSILO  + ZCLA2 * (ZSILO1-ZSILO )&
     & + ZCLA3 * (ZSILO2-ZSILO )&
     & + ZCLA4 * (ZSILO3-ZSILO )  
    ZMAXY1=MAX(ZSILO1,ZSILO2)
    ZMINY1=MIN(ZSILO1,ZSILO2)
    ZSI=MAX(ZMINY1,MIN(ZMAXY1,ZSI))
    ZIS   = ZISLO  + ZCLA2 * (ZISLO1-ZISLO )&
     & + ZCLA3 * (ZISLO2-ZISLO )&
     & + ZCLA4 * (ZISLO3-ZISLO )  
    ZMAXY2=MAX(ZISLO1,ZISLO2)
    ZMINY2=MIN(ZISLO1,ZISLO2)
    ZIS=MAX(ZMINY2,MIN(ZMAXY2,ZIS))
    ZII   = ZIILO1 + ZDLAT * (ZIILO2-ZIILO1)

!         Vertical interpolation.

    ZDV1SI=PVDERW(JROF,JLEV,1,1)*(ZSI-ZSS)+PVDERW(JROF,JLEV,2,1)*(ZIS-ZSI)
    ZDV1IS=PVDERW(JROF,JLEV,1,2)*(ZIS-ZSI)+PVDERW(JROF,JLEV,2,2)*(ZII-ZIS)

    PXF(JROF,JLEV)= PDZ(JROF,JLEV,1)*ZSI &
     & +PDZ(JROF,JLEV,2)*ZIS &
     & +PDZ(JROF,JLEV,3)*ZDV1SI &
     & +PDZ(JROF,JLEV,4)*ZDV1IS  
    ZMAXZ=MAX(ZSI,ZIS)
    ZMINZ=MIN(ZSI,ZIS)
    PXF(JROF,JLEV)=MAX(ZMINZ,MIN(ZMAXZ,PXF(JROF,JLEV)))

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('LAIHVTQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAIHVTQM

