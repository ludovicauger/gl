SUBROUTINE LAITRITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF,KBASE,KSEP &
                 &,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0 &
                 &,PDVER,PVINTW,PDVER5,PVINTW5 &
                 &,KINC,PZINC,KDIM,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAITRITLAD - semi-LAgrangian scheme:   (adjoint version)
!                 TRI-dimensional 32 points interpolations.

!     Purpose.
!     --------
!       Performs tri-dimensional 32 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAITRITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF,KBASE,KSEP
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0
!                      ,PDVER,PVINTW,PDVER5,PVINTW5
!                      ,KINC,PZINC,KDIM,PXSL5,PXF,PXF5)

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
!          KBUF    - number of buffers.
!          KBASE   - base address for increments.
!          KSEP    - vertical separation for updates.
!          KDIM    - first dimension of KINC and PZINC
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
!---------------------- trajectory variables --------------------------
!          PDVER5  - weights for linear vertical interpolation (not used!)
!          PVINTW5 - weights for cubic vertical interpolation
!          PXSL5   - semi-lagrangian variable.   (trajectory)
!----------------------------------------------------------------------
!          PXF     - interpolated variable.

!        OUTPUT:
!          KINC    - addresses for increments.
!          PZINC   - increments (saved for later).
!          PXF5    - interpolated variable.   (trajectory)

!        INPUT/OUTPUT:
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          PDVER   - weights for linear vertical interpolation (not used!)
!          PVINTW  - weights for cubic vertical interpolation

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/09/22
!      Modified 00-02-04 by C. Temperton: KINC array transposed.
!      Modified 00-02-09 by C. Temperton: KSEP introduced.     
!      Modified 00-02-17 by C. Temperton: more optimization....
!      Modified 00-03-01 by C. Temperton: precompute functions (PFUN5).
!     ------------------------------------------------------------------
#endif
!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUF
INTEGER_M :: KFLDN
INTEGER_M :: KFLDX
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KPROMB
INTEGER_M :: KSTART
INTEGER_M :: KBASE
INTEGER_M :: KSEP
INTEGER_M :: KDIM

REAL_B :: PDLAT5(KPROMB,KFLEV)
REAL_B :: PCLA5 (KPROMB,KFLEV,2:4)
REAL_B :: PDLO5 (KPROMB,KFLEV,0:3)
REAL_B :: PFUN5 (KPROMB,KFLEV,12)
INTEGER_M :: KL0(KPROMB,KFLEV,0:3)
REAL_B :: PDVER5(KPROMB,KFLEV)
REAL_B :: PVINTW5(KPROMB,KFLEV,2:4)
REAL_B :: PXSL5(KPROMA*(KFLDX-KFLDN+1)*KBUF)
REAL_B :: PXF (KPROMB,KFLEV)
!     OUTPUT:
INTEGER_M :: KINC(KDIM*KFLEV+1,KPROMB)
REAL_B :: PZINC(KDIM*KFLEV+1,KPROMB)
REAL_B :: PXF5(KPROMB,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PDLAT(KPROMB,KFLEV)
REAL_B :: PCLA (KPROMB,KFLEV,2:4)
REAL_B :: PDLO (KPROMB,KFLEV,0:3)
REAL_B :: PDVER(KPROMB,KFLEV)
REAL_B :: PVINTW(KPROMB,KFLEV,2:4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3,&
             &IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2, &
             &IB, ILEV, JJLEV, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZCLA2, ZCLA3, ZCLA4, ZDLAT, ZDLO, ZDLO1,&
          &ZDLO2, ZDLO3, ZDVER, ZII, ZIILO1, &
          &ZIILO2, ZIS, ZISLO, ZISLO1, ZISLO2, ZISLO3, &
          &ZSI, ZSILO, ZSILO1, ZSILO2, ZSILO3, ZSS, &
          &ZSSLO1, ZSSLO2, &
          &ZCLA25, ZCLA35, ZCLA45, ZDLAT5, ZDLO5, ZDLO15,&
          &ZDLO25, ZDLO35, ZDVER5, ZF1115, ZF1125, ZF1215, &
          &ZF1225, ZF2115, ZF2125, ZF2215, ZF2225, ZII5, ZIILO15, &
          &ZIILO25, ZIS5, ZISLO5, ZISLO15, ZISLO25, ZISLO35, &
          &ZSI5, ZSILO5, ZSILO15, ZSILO25, ZSILO35, ZSS5, &
          &ZSSLO15, ZSSLO25, &
          &ZFCLO215,ZFCLO315,ZFCLO415,ZFCLO225,ZFCLO325,ZFCLO425, &
          &ZFDCLO215,ZFDCLO315,ZFDCLO415,ZFDCLO225,ZFDCLO325,ZFDCLO425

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

ILEV=1
DO JJLEV=1,KSEP 
  DO JLEV=JJLEV,KFLEV,KSEP

    IB=(ILEV-1)*KDIM

!OCL NOVREC
    DO JROF=KSTART,KPROF

!   Interpolation (trajectory)

      ZDLAT5=PDLAT5(JROF,JLEV)

      ZCLA25=PCLA5(JROF,JLEV,2)
      ZCLA35=PCLA5(JROF,JLEV,3)
      ZCLA45=PCLA5(JROF,JLEV,4)

      ZDLO5 =PDLO5(JROF,JLEV,0)
      ZDLO15=PDLO5(JROF,JLEV,1)
      ZDLO25=PDLO5(JROF,JLEV,2)
      ZDLO35=PDLO5(JROF,JLEV,3)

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
       &( PXSL5(KL0(JROF,JLEV,1)+IV0L2)-PXSL5(KL0(JROF,JLEV,1)+IV0L1) )
      ZSSLO25=PXSL5(KL0(JROF,JLEV,2)+IV0L1) + ZDLO25*&
       &( PXSL5(KL0(JROF,JLEV,2)+IV0L2)-PXSL5(KL0(JROF,JLEV,2)+IV0L1) )

      ZSILO5 =PXSL5(KL0(JROF,JLEV,0)+IV1L1) + ZDLO5 *&
       &( PXSL5(KL0(JROF,JLEV,0)+IV1L2)-PXSL5(KL0(JROF,JLEV,0)+IV1L1) )
      ZSILO15=PXSL5(KL0(JROF,JLEV,1)+IV1L0)&
       &+ZFCLO215*&
       &( ZF1115-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )&
       &+ZFCLO315*&
       &( ZF2115-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )&
       &+ZFCLO415*&
       &( PXSL5(KL0(JROF,JLEV,1)+IV1L3)-PXSL5(KL0(JROF,JLEV,1)+IV1L0) )
      ZSILO25=PXSL5(KL0(JROF,JLEV,2)+IV1L0)&
       &+ZFCLO225*&
       &( ZF1215-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )&
       &+ZFCLO325*&
       &( ZF2215-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )&
       &+ZFCLO425*&
       &( PXSL5(KL0(JROF,JLEV,2)+IV1L3)-PXSL5(KL0(JROF,JLEV,2)+IV1L0) )
      ZSILO35=PXSL5(KL0(JROF,JLEV,3)+IV1L1) + ZDLO35*&
       &( PXSL5(KL0(JROF,JLEV,3)+IV1L2)-PXSL5(KL0(JROF,JLEV,3)+IV1L1) )

      ZISLO5 =PXSL5(KL0(JROF,JLEV,0)+IV2L1) + ZDLO5 *&
       &( PXSL5(KL0(JROF,JLEV,0)+IV2L2)-PXSL5(KL0(JROF,JLEV,0)+IV2L1) )
      ZISLO15=PXSL5(KL0(JROF,JLEV,1)+IV2L0)&
       &+ZFCLO215*&
       &( ZF1125-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )&
       &+ZFCLO315*&
       &( ZF2125-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )&
       &+ZFCLO415*&
       &( PXSL5(KL0(JROF,JLEV,1)+IV2L3)-PXSL5(KL0(JROF,JLEV,1)+IV2L0) )
      ZISLO25=PXSL5(KL0(JROF,JLEV,2)+IV2L0)&
       &+ZFCLO225*&
       &( ZF1225-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )&
       &+ZFCLO325*&
       &( ZF2225-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )&
       &+ZFCLO425*&
       &( PXSL5(KL0(JROF,JLEV,2)+IV2L3)-PXSL5(KL0(JROF,JLEV,2)+IV2L0) )
      ZISLO35=PXSL5(KL0(JROF,JLEV,3)+IV2L1) + ZDLO35*&
       &( PXSL5(KL0(JROF,JLEV,3)+IV2L2)-PXSL5(KL0(JROF,JLEV,3)+IV2L1) )

      ZIILO15=PXSL5(KL0(JROF,JLEV,1)+IV3L1) + ZDLO15*&
       &( PXSL5(KL0(JROF,JLEV,1)+IV3L2)-PXSL5(KL0(JROF,JLEV,1)+IV3L1) )
      ZIILO25=PXSL5(KL0(JROF,JLEV,2)+IV3L1) + ZDLO25*&
       &( PXSL5(KL0(JROF,JLEV,2)+IV3L2)-PXSL5(KL0(JROF,JLEV,2)+IV3L1) )

      ZSS5   = ZSSLO15 + ZDLAT5 * (ZSSLO25-ZSSLO15)
      ZSI5   = ZSILO5  + ZCLA25 * (ZSILO15-ZSILO5 )&
       &+ ZCLA35 * (ZSILO25-ZSILO5 )&
       &+ ZCLA45 * (ZSILO35-ZSILO5 )
      ZIS5   = ZISLO5  + ZCLA25 * (ZISLO15-ZISLO5 )&
       &+ ZCLA35 * (ZISLO25-ZISLO5 )&
       &+ ZCLA45 * (ZISLO35-ZISLO5 )
      ZII5   = ZIILO15 + ZDLAT5 * (ZIILO25-ZIILO15)

      PXF5(JROF,JLEV)=      ZSS5 &
       &+(ZSI5-ZSS5)*PVINTW5(JROF,JLEV,2)&
       &+(ZIS5-ZSS5)*PVINTW5(JROF,JLEV,3)&
       &+(ZII5-ZSS5)*PVINTW5(JROF,JLEV,4)

!   Interpolation (adjoint)

      KINC(IB+1,JROF)=KBASE+KL0(JROF,JLEV,0)+IV1L1
      KINC(IB+2,JROF)=KBASE+KL0(JROF,JLEV,0)+IV1L2
      KINC(IB+3,JROF)=KBASE+KL0(JROF,JLEV,0)+IV2L1
      KINC(IB+4,JROF)=KBASE+KL0(JROF,JLEV,0)+IV2L2
      KINC(IB+5,JROF)=KBASE+KL0(JROF,JLEV,1)+IV0L1
      KINC(IB+6,JROF)=KBASE+KL0(JROF,JLEV,1)+IV0L2
      KINC(IB+7,JROF)=KBASE+KL0(JROF,JLEV,1)+IV1L0
      KINC(IB+8,JROF)=KBASE+KL0(JROF,JLEV,1)+IV1L1
      KINC(IB+9,JROF)=KBASE+KL0(JROF,JLEV,1)+IV1L2
      KINC(IB+10,JROF)=KBASE+KL0(JROF,JLEV,1)+IV1L3
      KINC(IB+11,JROF)=KBASE+KL0(JROF,JLEV,1)+IV2L0
      KINC(IB+12,JROF)=KBASE+KL0(JROF,JLEV,1)+IV2L1
      KINC(IB+13,JROF)=KBASE+KL0(JROF,JLEV,1)+IV2L2
      KINC(IB+14,JROF)=KBASE+KL0(JROF,JLEV,1)+IV2L3
      KINC(IB+15,JROF)=KBASE+KL0(JROF,JLEV,1)+IV3L1
      KINC(IB+16,JROF)=KBASE+KL0(JROF,JLEV,1)+IV3L2
      KINC(IB+17,JROF)=KBASE+KL0(JROF,JLEV,2)+IV0L1
      KINC(IB+18,JROF)=KBASE+KL0(JROF,JLEV,2)+IV0L2
      KINC(IB+19,JROF)=KBASE+KL0(JROF,JLEV,2)+IV1L0
      KINC(IB+20,JROF)=KBASE+KL0(JROF,JLEV,2)+IV1L1
      KINC(IB+21,JROF)=KBASE+KL0(JROF,JLEV,2)+IV1L2
      KINC(IB+22,JROF)=KBASE+KL0(JROF,JLEV,2)+IV1L3
      KINC(IB+23,JROF)=KBASE+KL0(JROF,JLEV,2)+IV2L0
      KINC(IB+24,JROF)=KBASE+KL0(JROF,JLEV,2)+IV2L1
      KINC(IB+25,JROF)=KBASE+KL0(JROF,JLEV,2)+IV2L2
      KINC(IB+26,JROF)=KBASE+KL0(JROF,JLEV,2)+IV2L3
      KINC(IB+27,JROF)=KBASE+KL0(JROF,JLEV,2)+IV3L1
      KINC(IB+28,JROF)=KBASE+KL0(JROF,JLEV,2)+IV3L2
      KINC(IB+29,JROF)=KBASE+KL0(JROF,JLEV,3)+IV1L1
      KINC(IB+30,JROF)=KBASE+KL0(JROF,JLEV,3)+IV1L2
      KINC(IB+31,JROF)=KBASE+KL0(JROF,JLEV,3)+IV2L1
      KINC(IB+32,JROF)=KBASE+KL0(JROF,JLEV,3)+IV2L2

!     32 points interpolation.

      ZSI=PVINTW5(JROF,JLEV,2)*PXF(JROF,JLEV)
      ZIS=PVINTW5(JROF,JLEV,3)*PXF(JROF,JLEV)
      ZII=PVINTW5(JROF,JLEV,4)*PXF(JROF,JLEV)
      ZSS=PXF(JROF,JLEV)-ZSI-ZIS-ZII

      PVINTW(JROF,JLEV,2)=PVINTW(JROF,JLEV,2)+(ZSI5-ZSS5)*PXF(JROF,JLEV)
      PVINTW(JROF,JLEV,3)=PVINTW(JROF,JLEV,3)+(ZIS5-ZSS5)*PXF(JROF,JLEV)
      PVINTW(JROF,JLEV,4)=PVINTW(JROF,JLEV,4)+(ZII5-ZSS5)*PXF(JROF,JLEV)

      ZSILO1=ZCLA25*ZSI
      ZSILO2=ZCLA35*ZSI
      ZSILO3=ZCLA45*ZSI
      ZSILO=ZSI-ZSILO1-ZSILO2-ZSILO3
      ZISLO1=ZCLA25*ZIS
      ZISLO2=ZCLA35*ZIS
      ZISLO3=ZCLA45*ZIS
      ZISLO=ZIS-ZISLO1-ZISLO2-ZISLO3
      ZSSLO2=ZDLAT5*ZSS
      ZSSLO1=ZSS-ZSSLO2
      ZIILO2=ZDLAT5*ZII
      ZIILO1=ZII-ZIILO2
      ZDLAT=(ZSSLO25-ZSSLO15)*ZSS+(ZIILO25-ZIILO15)*ZII
      ZCLA2=(ZSILO15-ZSILO5)*ZSI+(ZISLO15-ZISLO5)*ZIS
      ZCLA3=(ZSILO25-ZSILO5)*ZSI+(ZISLO25-ZISLO5)*ZIS
      ZCLA4=(ZSILO35-ZSILO5)*ZSI+(ZISLO35-ZISLO5)*ZIS

      PZINC(IB+15,JROF)=(_ONE_-ZDLO15)*ZIILO1
      PZINC(IB+16,JROF)=ZDLO15*ZIILO1
      ZDLO1=(PXSL5(KL0(JROF,JLEV,1)+IV3L2)-PXSL5(KL0(JROF,JLEV,1)+IV3L1))&
       &*ZIILO1
      PZINC(IB+27,JROF)=(_ONE_-ZDLO25)*ZIILO2
      PZINC(IB+28,JROF)=ZDLO25*ZIILO2
      ZDLO2=(PXSL5(KL0(JROF,JLEV,2)+IV3L2)-PXSL5(KL0(JROF,JLEV,2)+IV3L1))&
       &*ZIILO2

      PZINC(IB+3,JROF)=(_ONE_-ZDLO5)*ZISLO
      PZINC(IB+4,JROF)=ZDLO5*ZISLO
      ZDLO=(PXSL5(KL0(JROF,JLEV,0)+IV2L2)-PXSL5(KL0(JROF,JLEV,0)+IV2L1))&
       &*ZISLO
      PZINC(IB+12,JROF)=ZFCLO215*ZISLO1
      PZINC(IB+13,JROF)=ZFCLO315*ZISLO1
      PZINC(IB+11,JROF)=(_ONE_-ZFCLO415)*ZISLO1&
       &-PZINC(IB+12,JROF)-PZINC(IB+13,JROF)
      PZINC(IB+14,JROF)=ZFCLO415*ZISLO1
      ZDLO1=ZDLO1+&
       &(ZFDCLO215*(ZF1125-PXSL5(KL0(JROF,JLEV,1)+IV2L0))&
       &+ZFDCLO315*(ZF2125-PXSL5(KL0(JROF,JLEV,1)+IV2L0))&
       &+ZFDCLO415*&
       &(PXSL5(KL0(JROF,JLEV,1)+IV2L3)-PXSL5(KL0(JROF,JLEV,1)+IV2L0)))&
       &*ZISLO1
      PZINC(IB+24,JROF)=ZFCLO225*ZISLO2
      PZINC(IB+25,JROF)=ZFCLO325*ZISLO2
      PZINC(IB+23,JROF)=(_ONE_-ZFCLO425)*ZISLO2&
       &-PZINC(IB+24,JROF)-PZINC(IB+25,JROF)
      PZINC(IB+26,JROF)=ZFCLO425*ZISLO2
      ZDLO2=ZDLO2+&
       &(ZFDCLO225*(ZF1225-PXSL5(KL0(JROF,JLEV,2)+IV2L0))&
       &+ZFDCLO325*(ZF2225-PXSL5(KL0(JROF,JLEV,2)+IV2L0))&
       &+ZFDCLO425*&
       &(PXSL5(KL0(JROF,JLEV,2)+IV2L3)-PXSL5(KL0(JROF,JLEV,2)+IV2L0)))&
       &*ZISLO2
      PZINC(IB+31,JROF)=(_ONE_-ZDLO35)*ZISLO3
      PZINC(IB+32,JROF)=ZDLO35*ZISLO3
      ZDLO3=(PXSL5(KL0(JROF,JLEV,3)+IV2L2)-PXSL5(KL0(JROF,JLEV,3)+IV2L1))&
       &*ZISLO3

      PZINC(IB+1,JROF)=(_ONE_-ZDLO5)*ZSILO
      PZINC(IB+2,JROF)=ZDLO5*ZSILO
      ZDLO=ZDLO+&
       &(PXSL5(KL0(JROF,JLEV,0)+IV1L2)-PXSL5(KL0(JROF,JLEV,0)+IV1L1))&
       &*ZSILO
      PZINC(IB+8,JROF)=ZFCLO215*ZSILO1
      PZINC(IB+9,JROF)=ZFCLO315*ZSILO1
      PZINC(IB+7,JROF)=(_ONE_-ZFCLO415)*ZSILO1&
       &-PZINC(IB+8,JROF)-PZINC(IB+9,JROF)
      PZINC(IB+10,JROF)=ZFCLO415*ZSILO1
      ZDLO1=ZDLO1+&
       &(ZFDCLO215*(ZF1115-PXSL5(KL0(JROF,JLEV,1)+IV1L0))&
       &+ZFDCLO315*(ZF2115-PXSL5(KL0(JROF,JLEV,1)+IV1L0))&
       &+ZFDCLO415*&
       &(PXSL5(KL0(JROF,JLEV,1)+IV1L3)-PXSL5(KL0(JROF,JLEV,1)+IV1L0)))&
       &*ZSILO1
      PZINC(IB+20,JROF)=ZFCLO225*ZSILO2
      PZINC(IB+21,JROF)=ZFCLO325*ZSILO2
      PZINC(IB+19,JROF)=(_ONE_-ZFCLO425)*ZSILO2&
       &-PZINC(IB+20,JROF)-PZINC(IB+21,JROF)
      PZINC(IB+22,JROF)=ZFCLO425*ZSILO2
      ZDLO2=ZDLO2+&
       &(ZFDCLO225*(ZF1215-PXSL5(KL0(JROF,JLEV,2)+IV1L0))&
       &+ZFDCLO325*(ZF2215-PXSL5(KL0(JROF,JLEV,2)+IV1L0))&
       &+ZFDCLO425*&
       &(PXSL5(KL0(JROF,JLEV,2)+IV1L3)-PXSL5(KL0(JROF,JLEV,2)+IV1L0)))&
       &*ZSILO2
      PZINC(IB+29,JROF)=(_ONE_-ZDLO35)*ZSILO3
      PZINC(IB+30,JROF)=ZDLO35*ZSILO3
      ZDLO3=ZDLO3+&
       &(PXSL5(KL0(JROF,JLEV,3)+IV1L2)-PXSL5(KL0(JROF,JLEV,3)+IV1L1))&
       &*ZSILO3

      PZINC(IB+5,JROF)=(_ONE_-ZDLO15)*ZSSLO1
      PZINC(IB+6,JROF)=ZDLO15*ZSSLO1
      ZDLO1=ZDLO1+&
       &(PXSL5(KL0(JROF,JLEV,1)+IV0L2)-PXSL5(KL0(JROF,JLEV,1)+IV0L1))&
       &*ZSSLO1
      PZINC(IB+17,JROF)=(_ONE_-ZDLO25)*ZSSLO2
      PZINC(IB+18,JROF)=ZDLO25*ZSSLO2
      ZDLO2=ZDLO2+&
       &(PXSL5(KL0(JROF,JLEV,2)+IV0L2)-PXSL5(KL0(JROF,JLEV,2)+IV0L1))&
       &*ZSSLO2

      PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3

      PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
      PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
      PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4

      PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT

    ENDDO
    ILEV=ILEV+1
  ENDDO
ENDDO

RETURN
END SUBROUTINE LAITRITLAD



