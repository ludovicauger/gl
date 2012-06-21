SUBROUTINE ELISLAP(P,KLATG,KLONG,KPDG,POCE,PSPCM)

!**** *ELISLAP*

!     PURPOSE.
!     --------

!       Spatial smoothing of a field by adding the laplacian times a constant
!     factor. This enables to deal with the inhomogeneity of the grid point
!     density. This routine may be called several times to increase smoothing.
!     In the present version, the logarithm of the field is smoothed.

!**   INTERFACE.
!     ----------

!     *CALL* *ELISLAP*(P,KLATG,KLONG,KPDG,POCE,PSPCM)

!       *P*           - Field to be smoothed (input/output)
!       *KLONG*       - Number of longitudes of the final grid
!       *KLATG*       - Number of latitudes of the final grid
!       *KPDG*        - Number of grid points
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the final grid

!     METHOD.
!     -------

!       The laplacian is calculated with 5 grid-points .
!     The local scale factor allows
!     to take into account the actual density. The values are not modified
!     over ocean or sea ice (POCE(.).GT.PSPCM)

!     EXTERNALS.
!     ----------

!           NONE

!     AUTHOR.
!     -------

!         M. DEQUE   1 FEB 91.

!     MODIFICATIONS.
!     --------------

!        Ryad el Khatib 26 Mars 93 : value of ZPCO increased to 15000.
!        L. Gerard       5/06/1997 : value of ZPC0 decreased to 4000 for LAM

#include "tsmbkind.h"

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMDIM   , ONLY : NDGUN    ,NDLUN
USE YOMGEM   , ONLY : NSTAGP
USE YOMGC    , ONLY : GM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLATG
INTEGER_M :: KLONG
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PSPCM




!     ZPCO = Characteristic length of the smoothing : if the mesh size is DX,
!     the smoothing consists approximately of weighting the grid-point value
!     by 1-4*(ZPCO/DX)**2 , and the average of the neighbouring points by
!     4*(ZPCO/DX)**2 . The choice of ZPCO must lead to positive values of the
!     former weight , its minimum value being about .25, so that in the high
!     density area the smoothing acts as the previous 9-point smoothing.

REAL_B :: P(KPDG),ZWORK(KPDG),ZMASK(KPDG),POCE(KPDG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IND, JI, JJ, JK

!     LOCAL REAL SCALARS
REAL_B :: ZDELTA, ZDELX, ZDELY, ZPCO, ZRAX, ZRAY, ZSF


!     ------------------------------------------------------------------
!*
!     1.  SET INITIAL VALUES
!         ------------------



ZRAX=_ONE_
ZRAY=_ONE_
ZPCO=4000._JPRB

!     Working array = LOG(initial field) if the point is not over the ocean or
!     sea ice

DO JK=1,KPDG
  ZWORK(JK)=LOG(P(JK))
  ZMASK(JK)=MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(JK)))
ENDDO

!     ------------------------------------------------------------------
!*
!     2. CALCULATION OF THE LAPLACIAN ; MODIFICATION OF THE INNER POINTS
!        ------------------------------------------------------



DO JJ=2,KLATG-1
  DO JI=2,KLONG-1
    IND=(JJ-1)*KLONG+JI
    ZSF=GM(JI+NDLUN-1+NSTAGP(JJ+NDGUN-1))**2*&
     &MIN(ZPCO**2,0.25_JPRB*(EDELX/&
     &GM(JI+NDLUN-1+NSTAGP(JJ+NDGUN-1)))**2,&
     &0.25_JPRB*(EDELY/GM(JI+NDLUN-1+NSTAGP(JJ+NDGUN-1)))**2)
!     Laplacian
    ZDELX=EDELX
    ZDELY=EDELY
    ZDELTA=ZSF*((ZMASK(IND+1)*(ZWORK(IND+1)-ZWORK(IND))&
     &+ZMASK(IND-1)*(ZWORK(IND-1)-ZWORK(IND)))/ZDELX**2 &
     &+(ZMASK(IND+KLONG)*(ZWORK(IND+KLONG)-ZWORK(IND))&
     &+ZMASK(IND-KLONG)*(ZWORK(IND-KLONG)-ZWORK(IND)))/ZDELY**2)

!     Smoothing (only over continent)
    P(IND)=ZWORK(IND)+ZDELTA*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND)))

  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*
!     3   RETURN TO ACTUAL UNITS
!         ----------------------



DO JJ=2,KLATG-1
  DO JI=2,KLONG-1
    IND=(JJ-1)*KLONG+JI
    P(IND)=EXP(P(IND))
  ENDDO
ENDDO

RETURN
END SUBROUTINE ELISLAP
