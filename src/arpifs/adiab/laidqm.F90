SUBROUTINE LAIDQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PCLA,PDLO,KL0,&
 & PXSL,PXF)  

#ifdef DOC
!**** *LAIDDI  -  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations
!                 using quasi-monotone scheme.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PDLAT,PCLA,PDLO,KL0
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
!          PDLAT   - latitudinal distance
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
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
!        Called by LARCIN.

!     Reference.
!     ----------

!     Author.
!     -------
!        M. HORTAL, ECMWF, after the subroutine LAIDDI

!     Modifications.
!     --------------
!        Original : SEPTEMBER 1994.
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
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 
! * OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: PD, Z11, Z12, Z21, Z22, ZCLA2, ZCLA3, ZCLA4,&
 & ZDLAT, ZDLO, ZDLO1, ZDLO2, ZDLO3, ZMAXX1, &
 & ZMAXX2, ZMAXY, ZMINX1, ZMINX2, ZMINY, ZVALLO, &
 & ZVALLO1, ZVALLO2, ZVALLO3  

REAL(KIND=JPRB) :: FCLO1
REAL(KIND=JPRB) :: FCLO2
REAL(KIND=JPRB) :: FCLO3
REAL(KIND=JPRB) :: FCLO4

REAL(KIND=JPRB),PARAMETER :: Z6_R=1.0_JPRB/6._JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     FUNCTIONS:
FCLO1(PD)=-PD*(PD-1.0_JPRB)*(PD-2.0_JPRB)*Z6_R
FCLO2(PD)= 0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)*(PD-1.0_JPRB)
FCLO3(PD)=-0.5_JPRB*(PD+1.0_JPRB)*(PD-2.0_JPRB)* PD
FCLO4(PD)=PD*(PD-1.0_JPRB)*(PD+1.0_JPRB)*Z6_R

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAIDQM',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF

    ZDLAT =PDLAT(JROF,JLEV)
    ZCLA2 =PCLA(JROF,JLEV,2)
    ZCLA3 =PCLA(JROF,JLEV,3)
    ZCLA4 =PCLA(JROF,JLEV,4)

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
    ZVALLO1=PXSL(KL0(JROF,JLEV,1)  )&
     & +FCLO2(ZDLO1)*&
     & ( Z11-PXSL(KL0(JROF,JLEV,1)  ) )&
     & +FCLO3(ZDLO1)*&
     & ( Z21-PXSL(KL0(JROF,JLEV,1)  ) )&
     & +FCLO4(ZDLO1)*&
     & ( PXSL(KL0(JROF,JLEV,1)+3)-PXSL(KL0(JROF,JLEV,1)  ) )  
    ZMAXX1=MAX(Z11,Z21)
    ZMINX1=MIN(Z11,Z21)
    ZVALLO1=MAX(ZMINX1,MIN(ZMAXX1,ZVALLO1))
    ZVALLO2=PXSL(KL0(JROF,JLEV,2)  )&
     & +FCLO2(ZDLO2)*&
     & ( Z12-PXSL(KL0(JROF,JLEV,2)  ) )&
     & +FCLO3(ZDLO2)*&
     & ( Z22-PXSL(KL0(JROF,JLEV,2)  ) )&
     & +FCLO4(ZDLO2)*&
     & ( PXSL(KL0(JROF,JLEV,2)+3)-PXSL(KL0(JROF,JLEV,2)  ) )  
    ZMAXX2=MAX(Z12,Z22)
    ZMINX2=MIN(Z12,Z22)
    ZVALLO2=MAX(ZMINX2,MIN(ZMAXX2,ZVALLO2))
    ZVALLO3=PXSL(KL0(JROF,JLEV,3)+1) + ZDLO3*&
     & ( PXSL(KL0(JROF,JLEV,3)+2)-PXSL(KL0(JROF,JLEV,3)+1) )  

    PXF(JROF,JLEV)= ZVALLO  + ZCLA2 * (ZVALLO1-ZVALLO )&
     & + ZCLA3 * (ZVALLO2-ZVALLO )&
     & + ZCLA4 * (ZVALLO3-ZVALLO )  
    ZMAXY=MAX(ZVALLO1,ZVALLO2)
    ZMINY=MIN(ZVALLO1,ZVALLO2)
    PXF(JROF,JLEV)=MAX(ZMINY,MIN(ZMAXY,PXF(JROF,JLEV)))

  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('LAIDQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDQM
