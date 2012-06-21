SUBROUTINE LAITLI_HD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PDLO,KL0,PDVER,&
 & PXSL,PXF)  

#ifdef DOC
!**** *LAITLI_HD  -  semi-LAgrangian scheme:
!                    Trilinear interpolations for one variable.
!                    Modified in order to be always diffusive in
!                    the horizontal direction.

!     Purpose.
!     --------
!       Performs trilinear interpolations for one variable with
!       aditional horizontal smoothing near the model grid.

!**   Interface.
!     ----------
!        *CALL* *LAITLI_HD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                         ,KFLDN,KFLDX
!                         ,PDLAT,PDLO,KL0,PDVER
!                         ,PXSL,PXF)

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
!          PDLO    - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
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
!        F. Vana, after the subroutine LAITLI written by K. Yessad
!        *LACE* CHMI.

!     Modifications.
!     --------------
!        Original : JULY 2003.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana       17-Dec-2003 Momotonic smoother & optimization
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN   , ONLY : ALPHINT, GAMMAX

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IV1L0, IV1L1, IV1L2, IV1L3,&
 & IV2L0, IV2L1, IV2L2, IV2L3,&
 & JLEV, JROF  

REAL(KIND=JPRB) :: ZDLAT, ZDLO0, ZDLO1, ZDLO2, ZDLO3, ZDVER,&
 & ZINF, ZINFLO0, ZINFLO1, ZINFLO2, ZINFLO3,&
 & ZSUP, ZSUPLO0, ZSUPLO1, ZSUPLO2, ZSUPLO3,&
 & ZGAMMALO1, ZGAMMALO2, ZGAMMALA, ZEPSILON  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fcslhdint.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITLI_HD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    INTERPOLATIONS.
!              ---------------

IF (ALPHINT == 0.0_JPRB) THEN
  ZEPSILON= 0.0_JPRB
ELSE
  ZEPSILON=1.0_JPRB/ALPHINT
ENDIF

IV1L0=  KPROMA
IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV1L3=3+KPROMA
IV2L0=IV1L0+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA
IV2L3=IV1L3+KPROMA

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!   * Computation of coordinates and distances.

    ZDLAT =PDLAT(JROF,JLEV)

    ZDLO0 =PDLO(JROF,JLEV,0)
    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)
    ZDLO3 =PDLO(JROF,JLEV,3)

    ZDVER =PDVER(JROF,JLEV)

    ZGAMMALO1  = ( GAMMAPROF1(ZDLO1) + GAMMAPROF2(ZDLO1) ) * GAMMAX
    ZGAMMALO2  = ( GAMMAPROF1(ZDLO2) + GAMMAPROF2(ZDLO2) ) * GAMMAX
    ZGAMMALA   = ( GAMMAPROF1(ZDLAT) + GAMMAPROF2(ZDLAT) ) * GAMMAX

!   * Interpolation.

    ZSUPLO0=PXSL(KL0(JROF,JLEV,0)+IV1L1) + ZDLO0*&
     & ( PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1) )  

    ZSUPLO1=PXSL(KL0(JROF,JLEV,1)+IV1L1) + ZDLO1*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV1L2)-PXSL(KL0(JROF,JLEV,1)+IV1L1) )  
    ZSUPLO1= (1.0_JPRB - ZGAMMALO1) * ZSUPLO1 + &
     &((PXSL(KL0(JROF,JLEV,1)+IV1L0) + PXSL(KL0(JROF,JLEV,1)+IV1L2)) &
     & * ( 1.0_JPRB - ZDLO1 ) + ZDLO1 * &
     & (PXSL(KL0(JROF,JLEV,1)+IV1L1) + PXSL(KL0(JROF,JLEV,1)+IV1L3)) &
     &) * 0.5_JPRB * ZGAMMALO1

    ZSUPLO2=PXSL(KL0(JROF,JLEV,2)+IV1L1) + ZDLO2*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV1L2)-PXSL(KL0(JROF,JLEV,2)+IV1L1) )  
    ZSUPLO2= (1.0_JPRB - ZGAMMALO2) * ZSUPLO2 + &
     &((PXSL(KL0(JROF,JLEV,2)+IV1L0) + PXSL(KL0(JROF,JLEV,2)+IV1L2)) &   
     & * ( 1.0_JPRB - ZDLO2 ) + ZDLO2 * & 
     & (PXSL(KL0(JROF,JLEV,2)+IV1L1) + PXSL(KL0(JROF,JLEV,2)+IV1L3)) &
     &) * 0.5_JPRB * ZGAMMALO2

    ZSUPLO3=PXSL(KL0(JROF,JLEV,3)+IV1L1) + ZDLO0*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1) )  

    ZSUP   =  ZSUPLO1 + ZDLAT*(ZSUPLO2-ZSUPLO1)
    ZSUP   = (1.0_JPRB - ZGAMMALA) * ZSUP     + &
     &((ZSUPLO0 + ZSUPLO2) * ( 1.0_JPRB - ZDLAT ) + &
     & (ZSUPLO1 + ZSUPLO3) * ZDLAT ) * 0.5_JPRB * ZGAMMALA

    ZINFLO0=PXSL(KL0(JROF,JLEV,0)+IV2L1) + ZDLO0*&
     & ( PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1) )  

    ZINFLO1=PXSL(KL0(JROF,JLEV,1)+IV2L1) + ZDLO1*&
     & ( PXSL(KL0(JROF,JLEV,1)+IV2L2)-PXSL(KL0(JROF,JLEV,1)+IV2L1) )  
    ZINFLO1= (1.0_JPRB - ZGAMMALO1) * ZINFLO1 + &
     &((PXSL(KL0(JROF,JLEV,1)+IV2L0) + PXSL(KL0(JROF,JLEV,1)+IV2L2)) &   
     & * ( 1.0_JPRB - ZDLO1 ) + ZDLO1 * &
     & (PXSL(KL0(JROF,JLEV,1)+IV2L1) + PXSL(KL0(JROF,JLEV,1)+IV2L3)) &
     &) * 0.5_JPRB * ZGAMMALO1

    ZINFLO2=PXSL(KL0(JROF,JLEV,2)+IV2L1) + ZDLO2*&
     & ( PXSL(KL0(JROF,JLEV,2)+IV2L2)-PXSL(KL0(JROF,JLEV,2)+IV2L1) )  
    ZINFLO2= (1.0_JPRB - ZGAMMALO2) * ZINFLO2 + &
     &((PXSL(KL0(JROF,JLEV,2)+IV2L0) + PXSL(KL0(JROF,JLEV,2)+IV2L2)) &   
     & * ( 1.0_JPRB - ZDLO2 ) + ZDLO2 * &
     & (PXSL(KL0(JROF,JLEV,2)+IV2L1) + PXSL(KL0(JROF,JLEV,2)+IV2L3)) &
     &) * 0.5_JPRB * ZGAMMALO2

    ZINFLO3=PXSL(KL0(JROF,JLEV,3)+IV2L1) + ZDLO3*&
     & ( PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1) )  

    ZINF   =  ZINFLO1 + ZDLAT*(ZINFLO2-ZINFLO1)
    ZINF   = (1.0_JPRB - ZGAMMALA) * ZINF     + &
     &((ZINFLO0 + ZINFLO2) * ( 1.0_JPRB - ZDLAT ) + &
     & (ZINFLO1 + ZINFLO3) * ZDLAT ) * 0.5_JPRB * ZGAMMALA

    PXF(JROF,JLEV)= ZSUP + ZDVER*(ZINF-ZSUP)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITLI_HD',1,ZHOOK_HANDLE)
END SUBROUTINE LAITLI_HD
