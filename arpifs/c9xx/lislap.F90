SUBROUTINE LISLAP(P,KINIP,KLATG,KLONG,KPDG,PCOS,PLAT,PFAC,POCE,PSPCM)

!**** *LISLAP*

!     PURPOSE.
!     --------

!       Spatial smoothing of a field by adding the laplacian times a constant
!     factor. This enables to deal with the inhomogeneity of the grid point
!     density. This routine may be called several times to increase smoothing.
!     In the present version, the logarithm of the field is smoothed.

!**   INTERFACE.
!     ----------

!     *CALL* *LISLAP*(P,KINIP,KLATG,KLONG,KPDG,PCOS,PLAT,PFAC,POCE,PSPCM)

!       *P*           - Field to be smoothed (input/output)
!       *KINIP*       - Number of longitudes per latitude
!       *KLONG*       - Number of longitudes of the gaussian grid
!       *KLATG*       - Number of latitudes of the gaussian grid
!       *KPDG*        - Number of grid points
!       *PCOS*        - Cosine of the latitude
!       *PLAT*        - Latitude (Radian)
!       *PFAC*        - Stretching factor
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the gaussian grid

!     METHOD.
!     -------

!       The laplacian is calculated with 7 grid-points (5 grid-points when  no
!     reduction of the number of longitudes). The local stretching factor allows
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

!        Michel Deque 15 JUL 91 :suppression of the last rotation and
!                    security on the weights (limitation to 0.25)
!        Ryad el Khatib 26 Mars 93 : value of ZPCO increased to 15000.


#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI      ,RA


!     ZPCO = Characteristic length of the smoothing : if the mesh size is DX,
!     the smoothing consists approximately of weighting the grid-point value
!     by 1-4*(ZPCO/DX)**2 , and the average of the neighbouring points by
!     4*(ZPCO/DX)**2 . The choice of ZPCO must lead to positive values of the
!     former weight , its minimum value being about .25, so that in the high
!     density area the smoothing acts as the previous 9-point smoothing.
!     However the weights are maintained to positive values even when DX becomes
!     small.


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLATG
INTEGER_M :: KLONG
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PFAC
REAL_B :: PSPCM

REAL_B :: P(KPDG),ZWORK(KPDG),PCOS(KLATG),PLAT(KLATG),POCE(KPDG)
INTEGER_M :: KINIP(KLATG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IIM1, IINN, IINNP1, IINS, IINSP1, IIP1, IK1,&
             &IK2, IK3, IKM1, IKP1, ILONN, ILONS, IND11, &
             &IND12, IND21, IND22, IND23, IND31, IND32, &
             &JI, JK

!     LOCAL REAL SCALARS
REAL_B :: ZCOSR2, ZDELTA, ZDX, ZDYN, ZDYS, ZPCO, ZSF,&
          &ZW1, ZW11, ZW12, ZW2, ZW21, ZW22, ZW23, ZW3, &
          &ZW31, ZW32, ZWMAX, ZXIN, ZXIS, ZXN, ZXS


!     ------------------------------------------------------------------
!*
!     1.  SET INITIAL VALUES
!         ------------------



!     Radius of the earth
ZPCO=4000._JPRB
!      ZPCO=15000.
ZCOSR2=(ZPCO/RA)**2

!     Working array = LOG(initial field)
DO JK=1,KPDG
  ZWORK(JK)=LOG(P(JK))
ENDDO
IK1=0
IK2=0
IK3=0

!     ------------------------------------------------------------------
!*
!     2. CALCULATION OF THE LAPLACIAN : LOOP OVER THE LATITUDES
!        ------------------------------------------------------


DO JK=1,KLATG

!     2.1 Latitude dependent terms


  ILONN=0
  ILONS=0
  IKP1=JK+1
  IKM1=JK-1
  IF(JK == 1)THEN
    ILONN=KINIP(1)/2
    IKM1=1
    IK3=KINIP(1)
  ENDIF
  IF(JK == 2)THEN
    IK2=KINIP(1)
    IK3=IK3+KINIP(2)
  ENDIF
  IF(JK > 2.AND.JK < KLATG)THEN
    IK1=IK1+KINIP(JK-2)
    IK2=IK2+KINIP(JK-1)
    IK3=IK3+KINIP(JK)
  ENDIF
  IF(JK == KLATG)THEN
    ILONS=KINIP(KLATG)/2
    IKP1=KLATG
    IK1=IK1+KINIP(JK-2)
    IK2=IK2+KINIP(JK-1)
  ENDIF

!     Latitude and longitude increments
  ZDX=_TWO_*RPI*PCOS(JK)/KINIP(JK)
  ZDYN=PLAT(IKM1)-PLAT(JK)
  ZDYS=PLAT(JK)-PLAT(IKP1)
  IF(JK == 1)THEN
    ZDYN=RPI-_TWO_*PLAT(1)
  ENDIF
  IF(JK == KLATG)THEN
    ZDYS=_TWO_*PLAT(KLATG)+RPI
  ENDIF

!     Configuration of the neighbouring grid points

!             P11      P13                      N
!         P21       P22       P23             W . E
!               P31                P32          S

!      Weights used to calculate the Laplacian
  ZW1=_TWO_/ZDYN/(ZDYN+ZDYS)
  ZW2=_ONE_/ZDX/ZDX
  ZW3=_TWO_/ZDYS/(ZDYN+ZDYS)

!     ZSF = Local stretching factor
  ZSF=(((PFAC**2+1)+(PFAC**2-1)*SIN(PLAT(JK)))*_HALF_/PFAC)**2

!     Security on the weights
  ZWMAX=0.25_JPRB/(ZSF*ZCOSR2)
  ZW1=MIN(ZW1,ZWMAX)
  ZW2=MIN(ZW2,ZWMAX)
  ZW3=MIN(ZW3,ZWMAX)

!     2.2 Loop over the longitudes


  DO JI=1,KINIP(JK)

!     Indices of the western and eastern point
    IIP1=1+MOD(JI,KINIP(JK))
    IIM1=1+MOD(JI-2+KINIP(JK),KINIP(JK))
    IND21=IK2+IIM1
    IND22=IK2+JI
    IND23=IK2+IIP1

!     Indices of the northern and southern points.
!     An interpolation of the field on the latitude circles is necessary
!     when the number of longitudes per latitude varies
    ZXN=REAL(JI-1,JPRB)*REAL(KINIP(IKM1),JPRB)/REAL(KINIP(JK),JPRB)
    ZXS=REAL(JI-1,JPRB)*REAL(KINIP(IKP1),JPRB)/REAL(KINIP(JK),JPRB)
    IINN=INT(ZXN)+1
    IINS=INT(ZXS)+1
    ZXIN=REAL(IINN,JPRB)-ZXN
    ZXIS=REAL(IINS,JPRB)-ZXS
    IINN=1+MOD(IINN+ILONN-1,KINIP(IKM1))
    IINS=1+MOD(IINS+ILONS-1,KINIP(IKP1))
    IINNP1=1+MOD(IINN,KINIP(IKM1))
    IINSP1=1+MOD(IINS,KINIP(IKP1))
    IND11=IK1+IINN
    IND12=IK1+IINNP1
    IND31=IK3+IINS
    IND32=IK3+IINSP1

!      Calculation of the weights of the neighbouring points
!      Only the points over continent are taken
    ZW11=ZW1*ZXIN*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND11)))
    ZW12=ZW1*(_ONE_-ZXIN)*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND12)))
    ZW21=ZW2*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND21)))
    ZW23=ZW2*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND23)))
    ZW31=ZW3*ZXIS*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND31)))
    ZW32=ZW3*(_ONE_-ZXIS)*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND32)))
    ZW22=-(ZW11+ZW12+ZW21+ZW23+ZW31+ZW32)

!     Laplacian
    ZDELTA=ZSF*(ZW11*ZWORK(IND11)+ZW12*ZWORK(IND12)&
     &+ZW21*ZWORK(IND21)+ZW22*ZWORK(IND22)+ZW23*ZWORK(IND23)&
     &+ZW31*ZWORK(IND31)+ZW32*ZWORK(IND32))

!     Smoothing (only over continent)
    P(IND22)=ZWORK(IND22)+ZCOSR2*ZDELTA &
     &*MAX(_ZERO_,SIGN(_ONE_,PSPCM-POCE(IND22)))

  ENDDO

ENDDO

!     ------------------------------------------------------------------
!*
!     3   RETURN TO ACTUAL UNITS
!         ----------------------


DO JK=1,KPDG
  P(JK)=EXP(P(JK))
ENDDO

RETURN
END SUBROUTINE LISLAP
