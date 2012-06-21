SUBROUTINE LAITRITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,LDADV55,&
 & PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0,&
 & PDVER,PVINTW,PDVER5,PVINTW5,&
 & PXSL,PXSL5,PXF,PXF5)  

#ifdef DOC
!**** *LAITRITL - semi-LAgrangian scheme:   (tangent-linear version)
!                 TRI-dimensional 32 points interpolations.

!     Purpose.
!     --------
!       Performs tri-dimensional 32 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAITRITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0
!                      ,PDVER,PVINTW,PDVER5,PVINTW5
!                      ,PXSL,PXSL5,PXF,PXF5)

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
!          LDADV55  - field advected without wind increments
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!---------------------- trajectory variables --------------------------
!          PDLAT5  - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          PFUN5   - precomputed functions of PDLO5.
!----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights for linear vertical interpolation (not used!)
!          PVINTW  - weights for cubic vertical interpolation
!---------------------- trajectory variables --------------------------
!          PDVER5  - weights for linear vertical interpolation (not used!)
!          PVINTW5 - weights for cubic vertical interpolation
!----------------------------------------------------------------------
!          PXSL    - semi-lagrangian variable.
!          PXSL5   - semi-lagrangian variable.   (trajectory)

!        OUTPUT:
!          PXF     - interpolated variable.
!          PXF5    - interpolated variable.   (trajectory)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINTL.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/07
!        Modified 00-03-01 by C. Temperton: precompute functions (PFUN5).
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        E.Holm   07/06/27  Field advected without wind increments (LDADV55)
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
LOGICAL           ,INTENT(IN)    :: LDADV55
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFUN5(KPROMB,KFLEV,12) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)                  :: PDVER(KPROMB,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)                  :: PDVER5(KPROMB,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF5(KPROMB,KFLEV) 
! * OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3,&
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2, &
 & JLEV, JROF  

REAL(KIND=JPRB) :: ZCLA2, ZCLA3, ZCLA4, ZDLAT, ZDLO, ZDLO1,&
 & ZDLO2, ZDLO3, ZF111, ZF112, ZF121, &
 & ZF122, ZF211, ZF212, ZF221, ZF222, ZII, ZIILO1, &
 & ZIILO2, ZIS, ZISLO, ZISLO1, ZISLO2, ZISLO3, &
 & ZSI, ZSILO, ZSILO1, ZSILO2, ZSILO3, ZSS, &
 & ZSSLO1, ZSSLO2, &
 & ZCLA25, ZCLA35, ZCLA45, ZDLAT5, ZDLO5, ZDLO15,&
 & ZDLO25, ZDLO35, ZF1115, ZF1125, ZF1215, &
 & ZF1225, ZF2115, ZF2125, ZF2215, ZF2225, ZII5, ZIILO15, &
 & ZIILO25, ZIS5, ZISLO5, ZISLO15, ZISLO25, ZISLO35, &
 & ZSI5, ZSILO5, ZSILO15, ZSILO25, ZSILO35, ZSS5, &
 & ZSSLO15, ZSSLO25, &
 & ZFCLO215,ZFCLO315,ZFCLO415,ZFCLO225,ZFCLO325,ZFCLO425, &
 & ZFDCLO215,ZFDCLO315,ZFDCLO415,ZFDCLO225,ZFDCLO325,ZFDCLO425  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAITRITL',0,ZHOOK_HANDLE)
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

ZDLAT =0._JPRB

ZCLA2 =0._JPRB
ZCLA3 =0._JPRB
ZCLA4 =0._JPRB

ZDLO  =0._JPRB
ZDLO1 =0._JPRB
ZDLO2 =0._JPRB
ZDLO3 =0._JPRB

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZDLAT5=PDLAT5(JROF,JLEV)

    ZCLA25=PCLA5(JROF,JLEV,2)
    ZCLA35=PCLA5(JROF,JLEV,3)
    ZCLA45=PCLA5(JROF,JLEV,4)

    ZDLO5 =PDLO5(JROF,JLEV,0)
    ZDLO15=PDLO5(JROF,JLEV,1)
    ZDLO25=PDLO5(JROF,JLEV,2)
    ZDLO35=PDLO5(JROF,JLEV,3)

    IF (.NOT. LDADV55) THEN
      ZDLAT =PDLAT(JROF,JLEV)

      ZCLA2 =PCLA(JROF,JLEV,2)
      ZCLA3 =PCLA(JROF,JLEV,3)
      ZCLA4 =PCLA(JROF,JLEV,4)

      ZDLO  =PDLO(JROF,JLEV,0)
      ZDLO1 =PDLO(JROF,JLEV,1)
      ZDLO2 =PDLO(JROF,JLEV,2)
      ZDLO3 =PDLO(JROF,JLEV,3)
    ENDIF

    ZFCLO215=PFUN5(JROF,JLEV,1)          ! FCLO2(ZDLO15)
    ZFCLO315=PFUN5(JROF,JLEV,2)          ! FCLO3(ZDLO15)
    ZFCLO415=PFUN5(JROF,JLEV,3)          ! FCLO4(ZDLO15)
    ZFCLO225=PFUN5(JROF,JLEV,4)          ! FCLO2(ZDLO25)
    ZFCLO325=PFUN5(JROF,JLEV,5)          ! FCLO3(ZDLO25)
    ZFCLO425=PFUN5(JROF,JLEV,6)          ! FCLO4(ZDLO25)
    ZFDCLO215=PFUN5(JROF,JLEV,7)         ! FDCLO2(ZDLO15)
    ZFDCLO315=PFUN5(JROF,JLEV,8)         ! FDCLO3(ZDLO15)
    ZFDCLO415=PFUN5(JROF,JLEV,9)         ! FDCLO4(ZDLO15)
    ZFDCLO225=PFUN5(JROF,JLEV,10)        ! FDCLO2(ZDLO25)
    ZFDCLO325=PFUN5(JROF,JLEV,11)        ! FDCLO3(ZDLO25)
    ZFDCLO425=PFUN5(JROF,JLEV,12)        ! FDCLO4(ZDLO25)

    ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
    ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
    ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
    ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
    ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
    ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)
    ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
    ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)

    ZF1115=PXSL5(KL0(JROF,JLEV,1)+IV1L1)
    ZF2115=PXSL5(KL0(JROF,JLEV,1)+IV1L2)
    ZF1215=PXSL5(KL0(JROF,JLEV,2)+IV1L1)
    ZF2215=PXSL5(KL0(JROF,JLEV,2)+IV1L2)
    ZF1125=PXSL5(KL0(JROF,JLEV,1)+IV2L1)
    ZF2125=PXSL5(KL0(JROF,JLEV,1)+IV2L2)
    ZF1225=PXSL5(KL0(JROF,JLEV,2)+IV2L1)
    ZF2225=PXSL5(KL0(JROF,JLEV,2)+IV2L2)

!     32 points interpolation.

    ZSSLO15=PXSL5(KL0(JROF,JLEV,1)+IV0L1) + ZDLO15*&
     & ( PXSL5(KL0(JROF,JLEV,1)+IV0L2)-PXSL5(KL0(JROF,JLEV,1)+IV0L1) )  
    ZSSLO25=PXSL5(KL0(JROF,JLEV,2)+IV0L1) + ZDLO25*&
     & ( PXSL5(KL0(JROF,JLEV,2)+IV0L2)-PXSL5(KL0(JROF,JLEV,2)+IV0L1) )  

    ZSSLO1=PXSL(KL0(JROF,JLEV,1)+IV0L1) + ZDLO15*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1) )&
     & +ZDLO1* &
     & ( PXSL5(KL0(JROF,JLEV,1)+IV0L2)-PXSL5(KL0(JROF,JLEV,1)+IV0L1) )  
    ZSSLO2=PXSL(KL0(JROF,JLEV,2)+IV0L1) + ZDLO25*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1) )&
     & +ZDLO2* &
     & ( PXSL5(KL0(JROF,JLEV,2)+IV0L2)-PXSL5(KL0(JROF,JLEV,2)+IV0L1) )  

    ZSILO5 =PXSL5(KL0(JROF,JLEV,0)+IV1L1) + ZDLO5 *&
     & ( PXSL5(KL0(JROF,JLEV,0)+IV1L2)-PXSL5(KL0(JROF,JLEV,0)+IV1L1) )  
    ZSILO15=PXSL5(KL0(JROF,JLEV,1)+IV1L0)&
     & +ZFCLO215*&
     & ( ZF1115-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFCLO315*&
     & ( ZF2115-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFCLO415*&
     & ( PXSL5(KL0(JROF,JLEV,1)+IV1L3)-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )  
    ZSILO25=PXSL5(KL0(JROF,JLEV,2)+IV1L0)&
     & +ZFCLO225*&
     & ( ZF1215-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFCLO325*&
     & ( ZF2215-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFCLO425*&
     & ( PXSL5(KL0(JROF,JLEV,2)+IV1L3)-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )  
    ZSILO35=PXSL5(KL0(JROF,JLEV,3)+IV1L1) + ZDLO35*&
     & ( PXSL5(KL0(JROF,JLEV,3)+IV1L2)-PXSL5(KL0(JROF,JLEV,3)+IV1L1) )  

    ZSILO =PXSL(KL0(JROF,JLEV,0)+IV1L1) + ZDLO5 *&
     & ( PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1) )&
     & +ZDLO * &
     & ( PXSL5(KL0(JROF,JLEV,0)+IV1L2)-PXSL5(KL0(JROF,JLEV,0)+IV1L1) )  
    ZSILO1=PXSL(KL0(JROF,JLEV,1)+IV1L0)&
     & +ZFCLO215*&
     & ( ZF111-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFDCLO215*ZDLO1*&
     & ( ZF1115-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFCLO315*&
     & ( ZF211-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFDCLO315*ZDLO1*&
     & ( ZF2115-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFCLO415*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV1L3)-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +ZFDCLO415*ZDLO1*&
     & ( PXSL5(KL0(JROF,JLEV,1)+IV1L3)-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )  
    ZSILO2=PXSL(KL0(JROF,JLEV,2)+IV1L0)&
     & +ZFCLO225*&
     & ( ZF121-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFDCLO225*ZDLO2*&
     & ( ZF1215-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFCLO325*&
     & ( ZF221-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFDCLO325*ZDLO2*&
     & ( ZF2215-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFCLO425*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV1L3)-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +ZFDCLO425*ZDLO2*&
     & ( PXSL5(KL0(JROF,JLEV,2)+IV1L3)-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )  
    ZSILO3=PXSL(KL0(JROF,JLEV,3)+IV1L1) + ZDLO35*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1) )&
     & +ZDLO3* &
     & ( PXSL5(KL0(JROF,JLEV,3)+IV1L2)-PXSL5(KL0(JROF,JLEV,3)+IV1L1) )  

    ZISLO5 =PXSL5(KL0(JROF,JLEV,0)+IV2L1) + ZDLO5 *&
     & ( PXSL5(KL0(JROF,JLEV,0)+IV2L2)-PXSL5(KL0(JROF,JLEV,0)+IV2L1) )  
    ZISLO15=PXSL5(KL0(JROF,JLEV,1)+IV2L0)&
     & +ZFCLO215*&
     & ( ZF1125-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFCLO315*&
     & ( ZF2125-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFCLO415*&
     & ( PXSL5(KL0(JROF,JLEV,1)+IV2L3)-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )  
    ZISLO25=PXSL5(KL0(JROF,JLEV,2)+IV2L0)&
     & +ZFCLO225*&
     & ( ZF1225-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFCLO325*&
     & ( ZF2225-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFCLO425*&
     & ( PXSL5(KL0(JROF,JLEV,2)+IV2L3)-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )  
    ZISLO35=PXSL5(KL0(JROF,JLEV,3)+IV2L1) + ZDLO35*&
     & ( PXSL5(KL0(JROF,JLEV,3)+IV2L2)-PXSL5(KL0(JROF,JLEV,3)+IV2L1) )  

    ZISLO =PXSL(KL0(JROF,JLEV,0)+IV2L1) + ZDLO5 *&
     & ( PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1) )&
     & + ZDLO* &
     & ( PXSL5(KL0(JROF,JLEV,0)+IV2L2)-PXSL5(KL0(JROF,JLEV,0)+IV2L1) )  
    ZISLO1=PXSL(KL0(JROF,JLEV,1)+IV2L0)&
     & +ZFCLO215*&
     & ( ZF112-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFDCLO215*ZDLO1*&
     & ( ZF1125-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFCLO315*&
     & ( ZF212-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFDCLO315*ZDLO1*&
     & ( ZF2125-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFCLO415*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV2L3)-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +ZFDCLO415*ZDLO1*&
     & ( PXSL5(KL0(JROF,JLEV,1)+IV2L3)-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )  
    ZISLO2=PXSL(KL0(JROF,JLEV,2)+IV2L0)&
     & +ZFCLO225*&
     & ( ZF122-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFDCLO225*ZDLO2*&
     & ( ZF1225-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFCLO325*&
     & ( ZF222-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFDCLO325*ZDLO2*&
     & ( ZF2225-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFCLO425*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV2L3)-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +ZFDCLO425*ZDLO2*&
     & ( PXSL5(KL0(JROF,JLEV,2)+IV2L3)-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )  
    ZISLO3=PXSL(KL0(JROF,JLEV,3)+IV2L1) + ZDLO35*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1) )&
     & + ZDLO3* &
     & ( PXSL5(KL0(JROF,JLEV,3)+IV2L2)-PXSL5(KL0(JROF,JLEV,3)+IV2L1) )  

    ZIILO15=PXSL5(KL0(JROF,JLEV,1)+IV3L1) + ZDLO15*&
     & ( PXSL5(KL0(JROF,JLEV,1)+IV3L2)-PXSL5(KL0(JROF,JLEV,1)+IV3L1) )  
    ZIILO25=PXSL5(KL0(JROF,JLEV,2)+IV3L1) + ZDLO25*&
     & ( PXSL5(KL0(JROF,JLEV,2)+IV3L2)-PXSL5(KL0(JROF,JLEV,2)+IV3L1) )  

    ZIILO1=PXSL(KL0(JROF,JLEV,1)+IV3L1) + ZDLO15*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1) )&
     & + ZDLO1* &
     & ( PXSL5(KL0(JROF,JLEV,1)+IV3L2)-PXSL5(KL0(JROF,JLEV,1)+IV3L1) )  
    ZIILO2=PXSL(KL0(JROF,JLEV,2)+IV3L1) + ZDLO25*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1) )&
     & + ZDLO2* &
     & ( PXSL5(KL0(JROF,JLEV,2)+IV3L2)-PXSL5(KL0(JROF,JLEV,2)+IV3L1) )  

    ZSS5   = ZSSLO15 + ZDLAT5 * (ZSSLO25-ZSSLO15)
    ZSI5   = ZSILO5  + ZCLA25 * (ZSILO15-ZSILO5 )&
     & + ZCLA35 * (ZSILO25-ZSILO5 )&
     & + ZCLA45 * (ZSILO35-ZSILO5 )  
    ZIS5   = ZISLO5  + ZCLA25 * (ZISLO15-ZISLO5 )&
     & + ZCLA35 * (ZISLO25-ZISLO5 )&
     & + ZCLA45 * (ZISLO35-ZISLO5 )  
    ZII5   = ZIILO15 + ZDLAT5 * (ZIILO25-ZIILO15)

    ZSS   = ZSSLO1 + ZDLAT5*(ZSSLO2-ZSSLO1) +ZDLAT*(ZSSLO25-ZSSLO15)
    ZSI   = ZSILO  + ZCLA25* (ZSILO1-ZSILO )&
     & + ZCLA35* (ZSILO2-ZSILO )&
     & + ZCLA45* (ZSILO3-ZSILO )&
     & + ZCLA2 * (ZSILO15-ZSILO5 )&
     & + ZCLA3 * (ZSILO25-ZSILO5 )&
     & + ZCLA4 * (ZSILO35-ZSILO5 )  
    ZIS   = ZISLO  + ZCLA25* (ZISLO1-ZISLO )&
     & + ZCLA35* (ZISLO2-ZISLO )&
     & + ZCLA45* (ZISLO3-ZISLO )&
     & + ZCLA2 * (ZISLO15-ZISLO5 )&
     & + ZCLA3 * (ZISLO25-ZISLO5 )&
     & + ZCLA4 * (ZISLO35-ZISLO5 )  
    ZII   = ZIILO1 + ZDLAT5*(ZIILO2-ZIILO1) +ZDLAT*(ZIILO25-ZIILO15)

    PXF5(JROF,JLEV)=      ZSS5 &
     & +(ZSI5-ZSS5)*PVINTW5(JROF,JLEV,2)&
     & +(ZIS5-ZSS5)*PVINTW5(JROF,JLEV,3)&
     & +(ZII5-ZSS5)*PVINTW5(JROF,JLEV,4)  

    IF (.NOT. LDADV55) THEN
      PXF(JROF,JLEV)=      ZSS &
       & +(ZSI-ZSS)*PVINTW5(JROF,JLEV,2)&
       & +(ZIS-ZSS)*PVINTW5(JROF,JLEV,3)&
       & +(ZII-ZSS)*PVINTW5(JROF,JLEV,4)&
       & +(ZSI5-ZSS5)*PVINTW(JROF,JLEV,2)&
       & +(ZIS5-ZSS5)*PVINTW(JROF,JLEV,3)&
       & +(ZII5-ZSS5)*PVINTW(JROF,JLEV,4)  
    ELSE
      PXF(JROF,JLEV)=      ZSS &
       & +(ZSI-ZSS)*PVINTW5(JROF,JLEV,2)&
       & +(ZIS-ZSS)*PVINTW5(JROF,JLEV,3)&
       & +(ZII-ZSS)*PVINTW5(JROF,JLEV,4) 
    ENDIF

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('LAITRITL',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRITL

