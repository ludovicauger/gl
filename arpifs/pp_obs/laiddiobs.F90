SUBROUTINE LAIDDIOBS(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PCLA,PDLO,KL0,LDTDLX,KDLX,&
 & PXSL,PXF)  

#ifdef DOC
!**** *LAIDDIOBS  -  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDIOBS(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PCLA,PDLO,KL0,LDTDLX,KDLX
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
!          LDTDLX  - .T.: test of useless interpolation is made.
!                    .F.: interpolation already made.
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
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
!        K. YESSAD, after the subroutine LAGINT2
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        Modification : JANV 1993: K. YESSAD
!                       (set up interpolated term to 0 if useless).
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,0:3,0:3) 
LOGICAL                          :: LDTDLX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLX ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 
!     INPUT:
!     OUTPUT:
INTEGER(KIND=JPIM) :: IP01, IP02, IP10, IP11, IP12, IP13, IP20,&
 & IP21, IP22, IP23, IP31, IP32, JLEV, JROF  

REAL(KIND=JPRB) :: PD, ZCLA2, ZCLA3, ZCLA4, ZDLO, ZDLO1, ZDLO2,&
 & ZDLO3, ZVALLO, ZVALLO1, ZVALLO2, ZVALLO3  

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

IF (LHOOK) CALL DR_HOOK('LAIDDIOBS',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF

    ZCLA2 = PCLA(JROF,2)
    ZCLA3 = PCLA(JROF,3)
    ZCLA4 = PCLA(JROF,4)

    ZDLO  = PDLO(JROF,0)
    ZDLO1 = PDLO(JROF,1)
    ZDLO2 = PDLO(JROF,2)
    ZDLO3 = PDLO(JROF,3)

    IP31 = KL0(JROF,3,1)+(JLEV-1)*KPROMA
    IP32 = KL0(JROF,3,2)+(JLEV-1)*KPROMA
    IP20 = KL0(JROF,2,0)+(JLEV-1)*KPROMA
    IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
    IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA
    IP23 = KL0(JROF,2,3)+(JLEV-1)*KPROMA
    IP10 = KL0(JROF,1,0)+(JLEV-1)*KPROMA
    IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
    IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
    IP13 = KL0(JROF,1,3)+(JLEV-1)*KPROMA
    IP01 = KL0(JROF,0,1)+(JLEV-1)*KPROMA
    IP02 = KL0(JROF,0,2)+(JLEV-1)*KPROMA

!        interpolation.

    ZVALLO =PXSL(IP01) + ZDLO * ( PXSL(IP02)-PXSL(IP01) )
    ZVALLO1=PXSL(IP10)&
     & +FCLO2(ZDLO1)*( PXSL(IP11)-PXSL(IP10) )&
     & +FCLO3(ZDLO1)*( PXSL(IP12)-PXSL(IP10) )&
     & +FCLO4(ZDLO1)*( PXSL(IP13)-PXSL(IP10) )  
    ZVALLO2=PXSL(IP20)&
     & +FCLO2(ZDLO2)*( PXSL(IP21)-PXSL(IP20) )&
     & +FCLO3(ZDLO2)*( PXSL(IP22)-PXSL(IP20) )&
     & +FCLO4(ZDLO2)*( PXSL(IP23)-PXSL(IP20) )  
    ZVALLO3=PXSL(IP31) + ZDLO3*( PXSL(IP32)-PXSL(IP31) )

    PXF(JROF,JLEV)= ZVALLO  + ZCLA2 * (ZVALLO1-ZVALLO )&
     & + ZCLA3 * (ZVALLO2-ZVALLO )&
     & + ZCLA4 * (ZVALLO3-ZVALLO )  

  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('LAIDDIOBS',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDIOBS
