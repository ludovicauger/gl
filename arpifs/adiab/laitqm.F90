#ifdef RS6K
@PROCESS NOHOT
#endif
SUBROUTINE LAITQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW,&
 & PXSL,PXF)  

#ifdef DOC
!**** *LAITQMH  -  semi-LAgrangian scheme:
!                 TRI-dimensional 32 points interpolations
!                 with quasi-monotone interpolations.

!     Purpose.
!     --------
!       Performs tri-dimensional 32 points QM interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAITQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW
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
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights for linear vertical interpolation
!          PVINTW  - weights for cubic vertical interpolation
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
!        M. HORTAL, ECMWF, after the subroutine LAITRI

!     Modifications.
!     --------------
!        Original : SEPTEMBER 1994.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPIA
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 
! * OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIA) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3,&
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2  
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: PD,  ZDLO, ZDLO1,&
 & ZDLO2, ZDLO3, ZF111, ZF112, ZF121, &
 & ZF122, ZF211, ZF212, ZF221, ZF222, ZII, ZIILO1(KSTART:KPROF), &
 & ZIILO2(KSTART:KPROF), ZIS, ZISLO(KSTART:KPROF), ZISLO1(KSTART:KPROF), ZISLO2(KSTART:KPROF), ZISLO3(KSTART:KPROF), &
 & ZMAXX1, ZMAXX2, ZMAXX3, ZMAXX4, ZMAXY1, ZMAXY2, &
 & ZMAXZ, ZMINX1, ZMINX2, ZMINX3, ZMINX4, ZMINY1, &
 & ZMINY2, ZMINZ, ZSI, ZSILO(KSTART:KPROF), ZSILO1(KSTART:KPROF), ZSILO2(KSTART:KPROF), &
 & ZSILO3(KSTART:KPROF), ZSS, ZSSLO1(KSTART:KPROF), ZSSLO2(KSTART:KPROF)
REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6._JPRB

REAL(KIND=JPRB) :: FCLO1
REAL(KIND=JPRB) :: FCLO2
REAL(KIND=JPRB) :: FCLO3
REAL(KIND=JPRB) :: FCLO4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: X,Y,MAXJ,MINJ
#ifdef RS6K
MAXJ(X,Y)=FSEL(X-Y,X,Y)
MINJ(X,Y)=FSEL(X-Y,Y,X)
#else
MAXJ(X,Y)=MAX(X,Y)
MINJ(X,Y)=MIN(X,Y)
#endif

FCLO1(PD)=-PD*(PD-1.0_JPRB)*(PD-2.0_JPRB)*Z6_R
FCLO2(PD)= 0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)*(PD-1.0_JPRB)
FCLO3(PD)=-0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)* PD
FCLO4(PD)=PD*(PD-1.0_JPRB)*(PD+1.0_JPRB)*Z6_R

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAITQM',0,ZHOOK_HANDLE)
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

    ZDLO  =PDLO(JROF,JLEV,0)
    ZSILO(JROF) =PXSL(KL0(JROF,JLEV,0)+IV1L1) + ZDLO *&
     & ( PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1) )  
    ZISLO(JROF) =PXSL(KL0(JROF,JLEV,0)+IV2L1) + ZDLO *&
     & ( PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1) )  
  ENDDO
  DO JROF=KSTART,KPROF

    ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
    ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
    ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
    ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)

    ZDLO1 =PDLO(JROF,JLEV,1)
    ZSSLO1(JROF)=PXSL(KL0(JROF,JLEV,1)+IV0L1) + ZDLO1*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1) )  
    ZIILO1(JROF)=PXSL(KL0(JROF,JLEV,1)+IV3L1) + ZDLO1*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1) )  
    ZSILO1(JROF)=PXSL(KL0(JROF,JLEV,1)+IV1L0)&
     & +FCLO2(ZDLO1)*&
     & ( ZF111-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +FCLO3(ZDLO1)*&
     & ( ZF211-PXSL(KL0(JROF,JLEV,1)+IV1L0) )&
     & +FCLO4(ZDLO1)*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV1L3)-PXSL(KL0(JROF,JLEV,1)+IV1L0) )
    ZISLO1(JROF)=PXSL(KL0(JROF,JLEV,1)+IV2L0)&
     & +FCLO2(ZDLO1)*&
     & ( ZF112-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +FCLO3(ZDLO1)*&
     & ( ZF212-PXSL(KL0(JROF,JLEV,1)+IV2L0) )&
     & +FCLO4(ZDLO1)*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV2L3)-PXSL(KL0(JROF,JLEV,1)+IV2L0) )  
    ZMAXX1=MAXJ(ZF111,ZF211)
    ZMINX1=MINJ(ZF111,ZF211)
    ZSILO1(JROF)=MAXJ(ZMINX1,MINJ(ZMAXX1,ZSILO1(JROF)))
    ZMAXX3=MAXJ(ZF112,ZF212)
    ZMINX3=MINJ(ZF112,ZF212)
    ZISLO1(JROF)=MAXJ(ZMINX3,MINJ(ZMAXX3,ZISLO1(JROF)))
  ENDDO
  DO JROF=KSTART,KPROF

    ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
    ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
    ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
    ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)

    ZDLO2 =PDLO(JROF,JLEV,2)
    ZSSLO2(JROF)=PXSL(KL0(JROF,JLEV,2)+IV0L1) + ZDLO2*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1) )  
    ZIILO2(JROF)=PXSL(KL0(JROF,JLEV,2)+IV3L1) + ZDLO2*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1) )  
    ZSILO2(JROF)=PXSL(KL0(JROF,JLEV,2)+IV1L0)&
     & +FCLO2(ZDLO2)*&
     & ( ZF121-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +FCLO3(ZDLO2)*&
     & ( ZF221-PXSL(KL0(JROF,JLEV,2)+IV1L0) )&
     & +FCLO4(ZDLO2)*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV1L3)-PXSL(KL0(JROF,JLEV,2)+IV1L0) )
    ZISLO2(JROF)=PXSL(KL0(JROF,JLEV,2)+IV2L0)&
     & +FCLO2(ZDLO2)*&
     & ( ZF122-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +FCLO3(ZDLO2)*&
     & ( ZF222-PXSL(KL0(JROF,JLEV,2)+IV2L0) )&
     & +FCLO4(ZDLO2)*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV2L3)-PXSL(KL0(JROF,JLEV,2)+IV2L0) )  
    ZMAXX2=MAXJ(ZF121,ZF221)
    ZMINX2=MINJ(ZF121,ZF221)
    ZSILO2(JROF)=MAXJ(ZMINX2,MINJ(ZMAXX2,ZSILO2(JROF)))
    ZMAXX4=MAXJ(ZF122,ZF222)
    ZMINX4=MINJ(ZF122,ZF222)
    ZISLO2(JROF)=MAXJ(ZMINX4,MINJ(ZMAXX4,ZISLO2(JROF)))
  ENDDO
  DO JROF=KSTART,KPROF

    ZDLO3 =PDLO(JROF,JLEV,3)
    ZSILO3(JROF)=PXSL(KL0(JROF,JLEV,3)+IV1L1) + ZDLO3*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1) )  
    ZISLO3(JROF)=PXSL(KL0(JROF,JLEV,3)+IV2L1) + ZDLO3*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1) )  

  ENDDO
  DO JROF=KSTART,KPROF

!     32 points interpolation.

    ZSS = ZSSLO1(JROF) +PDLAT(JROF,JLEV) * (ZSSLO2(JROF)-ZSSLO1(JROF))
    ZSI = ZSILO(JROF) &
     & + PCLA(JROF,JLEV,2) * (ZSILO1(JROF)-ZSILO(JROF) )&
     & + PCLA(JROF,JLEV,3) * (ZSILO2(JROF)-ZSILO(JROF) )&
     & + PCLA(JROF,JLEV,4) * (ZSILO3(JROF)-ZSILO(JROF) )  
    ZMAXY1=MAXJ(ZSILO1(JROF),ZSILO2(JROF))
    ZMINY1=MINJ(ZSILO1(JROF),ZSILO2(JROF))
    ZSI=MAXJ(ZMINY1,MINJ(ZMAXY1,ZSI))
    ZIS   = ZISLO(JROF) &
     & + PCLA(JROF,JLEV,2) * (ZISLO1(JROF)-ZISLO(JROF) )&
     & + PCLA(JROF,JLEV,3) * (ZISLO2(JROF)-ZISLO(JROF) )&
     & + PCLA(JROF,JLEV,4) * (ZISLO3(JROF)-ZISLO(JROF) )  
    ZMAXY2=MAXJ(ZISLO1(JROF),ZISLO2(JROF))
    ZMINY2=MINJ(ZISLO1(JROF),ZISLO2(JROF))
    ZIS=MAXJ(ZMINY2,MINJ(ZMAXY2,ZIS))
    ZII   = ZIILO1(JROF)+ PDLAT(JROF,JLEV) * (ZIILO2(JROF)-ZIILO1(JROF))

    PXF(JROF,JLEV)=      ZSS   +(ZSI-ZSS)*PVINTW(JROF,JLEV,2)&
     & +(ZIS-ZSS)*PVINTW(JROF,JLEV,3)&
     & +(ZII-ZSS)*PVINTW(JROF,JLEV,4)  
    ZMAXZ=MAXJ(ZSI,ZIS)
    ZMINZ=MINJ(ZSI,ZIS)
    PXF(JROF,JLEV)=MAXJ(ZMINZ,MINJ(ZMAXZ,PXF(JROF,JLEV)))

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('LAITQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAITQM
