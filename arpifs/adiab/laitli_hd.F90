SUBROUTINE LAITLI_HD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX &
                 &,PDLAT,PDLO,KL0,PDVER &
                 &,PXSL,PXF)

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
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMDYN   , ONLY : ALPHINT, GAMMAX

!     ------------------------------------------------------------------
IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KPROMB
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KFLEV
INTEGER_M,INTENT(IN) :: KFLDN
INTEGER_M,INTENT(IN) :: KFLDX
REAL_B,INTENT(IN)    :: PDLAT(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PDLO (KPROMB,KFLEV,0:3)
INTEGER_M,INTENT(IN) :: KL0(KPROMB,KFLEV,0:3)
REAL_B,INTENT(IN)    :: PDVER(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))

! * OUTPUT:
REAL_B,INTENT(OUT)   :: PXF(KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IV1L0, IV1L1, IV1L2, IV1L3,&
            &IV2L0, IV2L1, IV2L2, IV2L3,&
            &JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLO0, ZDLO1, ZDLO2, ZDLO3, ZDVER,&
          &ZINF, ZINFLO0, ZINFLO1, ZINFLO2, ZINFLO3,&
          &ZSUP, ZSUPLO0, ZSUPLO1, ZSUPLO2, ZSUPLO3,&
          &ZGAMMA1LO1, ZGAMMA2LO1, ZGAMMALO1,&
          &ZGAMMA1LO2, ZGAMMA2LO2, ZGAMMALO2,&
          &ZGAMMA1LA,  ZGAMMA2LA,  ZGAMMALA, ZEPSILON

!     ------------------------------------------------------------------

! * FUNCTIONS:
#include "fcslhdint.h"

!     ------------------------------------------------------------------
!*       1.    INTERPOLATIONS.
!              ---------------

IF (ALPHINT == _ZERO_) THEN
  ZEPSILON= _ZERO_
ELSE
  ZEPSILON=_ONE_/ALPHINT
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

    ZGAMMA1LO1 = GAMMAPROF1(ZDLO1) * GAMMAX
    ZGAMMA2LO1 = GAMMAPROF2(ZDLO1) * GAMMAX
    ZGAMMALO1  = GAMMAPROF (ZDLO1) * GAMMAX

    ZGAMMA1LO2 = GAMMAPROF1(ZDLO2) * GAMMAX
    ZGAMMA2LO2 = GAMMAPROF2(ZDLO2) * GAMMAX
    ZGAMMALO2  = GAMMAPROF (ZDLO2) * GAMMAX

    ZGAMMA1LA  = GAMMAPROF1(ZDLAT) * GAMMAX
    ZGAMMA2LA  = GAMMAPROF2(ZDLAT) * GAMMAX
    ZGAMMALA   = GAMMAPROF (ZDLAT) * GAMMAX

!   * Interpolation.

    ZSUPLO0=PXSL(KL0(JROF,JLEV,0)+IV1L1) + ZDLO0*&
     &( PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1) )

    ZSUPLO1=PXSL(KL0(JROF,JLEV,1)+IV1L1) + ZDLO1*&
     &( PXSL(KL0(JROF,JLEV,1)+IV1L2)-PXSL(KL0(JROF,JLEV,1)+IV1L1) )
    ZSUPLO1= (_ONE_ - ZGAMMALO1) * ZSUPLO1 +  _HALF_ *&
     &((PXSL(KL0(JROF,JLEV,1)+IV1L0) + PXSL(KL0(JROF,JLEV,1)+IV1L2))&
     & * ZGAMMA1LO1 + ZGAMMA2LO1 * &
     & (PXSL(KL0(JROF,JLEV,1)+IV1L1) + PXSL(KL0(JROF,JLEV,1)+IV1L3)) )

    ZSUPLO2=PXSL(KL0(JROF,JLEV,2)+IV1L1) + ZDLO2*&
     &( PXSL(KL0(JROF,JLEV,2)+IV1L2)-PXSL(KL0(JROF,JLEV,2)+IV1L1) )
    ZSUPLO2= (_ONE_ - ZGAMMALO2) * ZSUPLO2 +  _HALF_ *&
     &((PXSL(KL0(JROF,JLEV,2)+IV1L0) + PXSL(KL0(JROF,JLEV,2)+IV1L2))&   
     & * ZGAMMA1LO2 + ZGAMMA2LO2 * & 
     & (PXSL(KL0(JROF,JLEV,2)+IV1L1) + PXSL(KL0(JROF,JLEV,2)+IV1L3)) )

    ZSUPLO3=PXSL(KL0(JROF,JLEV,3)+IV1L1) + ZDLO0*&
     &( PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1) )

    ZSUP   =  ZSUPLO1 + ZDLAT*(ZSUPLO2-ZSUPLO1)
    ZSUP   = (_ONE_ - ZGAMMALA) * ZSUP     + _HALF_ *&
     &((ZSUPLO0 + ZSUPLO2) * ZGAMMA1LA + ZGAMMA2LA *&
     & (ZSUPLO1 + ZSUPLO3) )


    ZINFLO0=PXSL(KL0(JROF,JLEV,0)+IV2L1) + ZDLO0*&
     &( PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1) )

    ZINFLO1=PXSL(KL0(JROF,JLEV,1)+IV2L1) + ZDLO1*&
     &( PXSL(KL0(JROF,JLEV,1)+IV2L2)-PXSL(KL0(JROF,JLEV,1)+IV2L1) )
    ZINFLO1= (_ONE_ - ZGAMMALO1) * ZINFLO1 +  _HALF_ *&
     &((PXSL(KL0(JROF,JLEV,1)+IV2L0) + PXSL(KL0(JROF,JLEV,1)+IV2L2))&   
     & * ZGAMMA1LO1 + ZGAMMA2LO1 * & 
     & (PXSL(KL0(JROF,JLEV,1)+IV2L1) + PXSL(KL0(JROF,JLEV,1)+IV2L3)) )

    ZINFLO2=PXSL(KL0(JROF,JLEV,2)+IV2L1) + ZDLO2*&
     &( PXSL(KL0(JROF,JLEV,2)+IV2L2)-PXSL(KL0(JROF,JLEV,2)+IV2L1) )
    ZINFLO2= (_ONE_ - ZGAMMALO2) * ZINFLO2 +  _HALF_ *&
     &((PXSL(KL0(JROF,JLEV,2)+IV2L0) + PXSL(KL0(JROF,JLEV,2)+IV2L2))&   
     & * ZGAMMA1LO2 + ZGAMMA2LO2 * & 
     & (PXSL(KL0(JROF,JLEV,2)+IV2L1) + PXSL(KL0(JROF,JLEV,2)+IV2L3)) )

    ZINFLO3=PXSL(KL0(JROF,JLEV,3)+IV2L1) + ZDLO3*&
     &( PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1) )
    ZINF   =  ZINFLO1 + ZDLAT*(ZINFLO2-ZINFLO1)
    ZINF   = (_ONE_ - ZGAMMALA) * ZINF     + _HALF_ *&
     &((ZINFLO0 + ZINFLO2) * ZGAMMA1LA + ZGAMMA2LA *&
     & (ZINFLO1 + ZINFLO3) )

    PXF(JROF,JLEV)= ZSUP + ZDVER*(ZINF-ZSUP)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAITLI_HD
