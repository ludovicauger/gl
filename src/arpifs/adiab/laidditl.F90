SUBROUTINE LAIDDITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0,&
 & PXSL,PXSL5,PXF,PXF5)  

#ifdef DOC
!**** *LAIDDITL - semi-LAgrangian scheme:    (tangent-linear version)
!                 BI-dimensional 12 points interpolations.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0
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
!          PDLAT   - latitudinal distance
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
! ----------------------- trajectory variables ----------------------------
!          PDLAT5  - latitudinal distance
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          PFUN5   - precomputed functions of PDLO5.
! -------------------------------------------------------------------------
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXSL    - semi-lagrangian variable.
!          PXSL5   - semi-lagrangian variable.   (trajectory)

!        OUTPUT:
!          PXF     - interpolated variable.
!          PXF5    - interpolated variable.    (trajectory)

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
!        Original : 98/06/13.
!        Modified 00-03-01 by C. Temperton: precompute functions (PFUN5).
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFUN5(KPROMB,KFLEV,12) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF5(KPROMB,KFLEV) 
! * OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: Z11, Z115, Z12, Z125, Z21, Z215, Z22,&
 & Z225, ZCLA2, ZCLA25, ZCLA3, ZCLA35, ZCLA4, &
 & ZCLA45, ZDLAT, ZDLAT5, ZDLO, ZDLO1, ZDLO15, &
 & ZDLO2, ZDLO25, ZDLO3, ZDLO35, ZDLO5, ZVALLO, &
 & ZVALLO1, ZVALLO15, ZVALLO2, ZVALLO25, ZVALLO3, &
 & ZVALLO35, ZVALLO5, &
 & ZFCLO215,ZFCLO315,ZFCLO415,ZFCLO225,ZFCLO325,ZFCLO425, &
 & ZFDCLO215,ZFDCLO315,ZFDCLO415,ZFDCLO225,ZFDCLO325,ZFDCLO425  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAIDDITL',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF

    ZDLAT5 =PDLAT5(JROF,JLEV)
    ZCLA25 =PCLA5(JROF,JLEV,2)
    ZCLA35 =PCLA5(JROF,JLEV,3)
    ZCLA45 =PCLA5(JROF,JLEV,4)

    ZDLAT =PDLAT(JROF,JLEV)
    ZCLA2 =PCLA(JROF,JLEV,2)
    ZCLA3 =PCLA(JROF,JLEV,3)
    ZCLA4 =PCLA(JROF,JLEV,4)

    ZDLO5  =PDLO5(JROF,JLEV,0)
    ZDLO15 =PDLO5(JROF,JLEV,1)
    ZDLO25 =PDLO5(JROF,JLEV,2)
    ZDLO35 =PDLO5(JROF,JLEV,3)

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

    ZDLO  =PDLO(JROF,JLEV,0)
    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)
    ZDLO3 =PDLO(JROF,JLEV,3)

    Z115=PXSL5(KL0(JROF,JLEV,1)+1)
    Z215=PXSL5(KL0(JROF,JLEV,1)+2)
    Z125=PXSL5(KL0(JROF,JLEV,2)+1)
    Z225=PXSL5(KL0(JROF,JLEV,2)+2)

    Z11=PXSL(KL0(JROF,JLEV,1)+1)
    Z21=PXSL(KL0(JROF,JLEV,1)+2)
    Z12=PXSL(KL0(JROF,JLEV,2)+1)
    Z22=PXSL(KL0(JROF,JLEV,2)+2)

!        interpolation.

    ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
     & ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )  
    ZVALLO =PXSL(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
     & ( PXSL(KL0(JROF,JLEV,0)+2)-PXSL(KL0(JROF,JLEV,0)+1) )&
     & + ZDLO *&
     & ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )  
    ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
     & +ZFCLO215*&
     & ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
     & +ZFCLO315*&
     & ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
     & +ZFCLO415*&
     & ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )  
    ZVALLO1=PXSL(KL0(JROF,JLEV,1)  )&
     & +ZFCLO215*&
     & ( Z11-PXSL(KL0(JROF,JLEV,1)  ) )&
     & +ZFCLO315*&
     & ( Z21-PXSL(KL0(JROF,JLEV,1)  ) )&
     & +ZFCLO415*&
     & ( PXSL(KL0(JROF,JLEV,1)+3)-PXSL(KL0(JROF,JLEV,1)  ) )&
     & +ZFDCLO215*ZDLO1*&
     & ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
     & +ZFDCLO315*ZDLO1*&
     & ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
     & +ZFDCLO415*ZDLO1*&
     & ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )  
    ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
     & +ZFCLO225*&
     & ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
     & +ZFCLO325*&
     & ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
     & +ZFCLO425*&
     & ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )  
    ZVALLO2=PXSL(KL0(JROF,JLEV,2)  )&
     & +ZFCLO225*&
     & ( Z12-PXSL(KL0(JROF,JLEV,2)  ) )&
     & +ZFCLO325*&
     & ( Z22-PXSL(KL0(JROF,JLEV,2)  ) )&
     & +ZFCLO425*&
     & ( PXSL(KL0(JROF,JLEV,2)+3)-PXSL(KL0(JROF,JLEV,2)  ) )&
     & +ZFDCLO225*ZDLO2*&
     & ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
     & +ZFDCLO325*ZDLO2*&
     & ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
     & +ZFDCLO425*ZDLO2*&
     & ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )  
    ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
     & ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )  
    ZVALLO3=PXSL(KL0(JROF,JLEV,3)+1) + ZDLO35*&
     & ( PXSL(KL0(JROF,JLEV,3)+2)-PXSL(KL0(JROF,JLEV,3)+1) )&
     & + ZDLO3 *&
     & ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )  

    PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
     & + ZCLA35 * (ZVALLO25-ZVALLO5 )&
     & + ZCLA45 * (ZVALLO35-ZVALLO5 )  
    PXF(JROF,JLEV)= ZVALLO  + ZCLA25 * (ZVALLO1-ZVALLO )&
     & + ZCLA35 * (ZVALLO2-ZVALLO )&
     & + ZCLA45 * (ZVALLO3-ZVALLO )&
     & + ZCLA2 * (ZVALLO15-ZVALLO5 )&
     & + ZCLA3 * (ZVALLO25-ZVALLO5 )&
     & + ZCLA4 * (ZVALLO35-ZVALLO5 )  

  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('LAIDDITL',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDITL

