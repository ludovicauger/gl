SUBROUTINE INIPZ(POCE,PSPCM,KPDG)

!**** *INIPZ*

!     PURPOSE.
!     --------

!       Calculates the weights of the grid points

!**   INTERFACE.
!     ----------

!     *CALL* *INIPZ*(POCE,PSPCM,KPDG)

!       *KPDG*        - Number of grid points
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the gaussian grid

!     METHOD.
!     -------

!       The weights are the ratio of the local dilatation factor over a sphere
!     with an enhanced stretching factor by the local dilatation factor over the
!     working sphere. The new stretching factor is calculated so that the weight
!     at the pole of interest is *FACE*.
!       The weights are increased over the oceans.
!       This routine works for the Operational Model (*OM*) or for the Climate
!     Version (*CV*).

!     EXTERNALS.
!     ----------

!           TRACARE
!           TRARECA

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.

! Modified by Y.Bouteloup 08/93 (New cost function)
! Modified by R. EL Khatib : 94-03-08 comdecks YOMCLA and PTRSPOR
! Modified by P. Le Moigne : 95-01-18 (New cost function)
! Modified by Y. Bouteloup : 95-08-16 (Bug correction and tuning  ...
!                            IF LNEWORO .AND..NOT. LELAM)
! Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout
! Modified : 00-09-15 D. Giard    message passing


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON
USE PTRSPOR  , ONLY : XREV     ,XPDS
USE YOMLEG   , ONLY : RMU
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,RSTRET
USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,GLOPO    ,FACDI
USE YOMCST   , ONLY : RPI
USE YOMCLA   , ONLY : FACE     ,QMAX     ,QMIN     ,HMIN     ,&
           &XINCOC   ,LNEWORO  ,LNEWORO2
USE YOMCT0   , ONLY : LELAM    ,LMESSP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PSPCM



REAL_B :: ZSLAC(NDLON),ZSLOC(NDLON),ZCLOC(NDLON)
REAL_B :: ZSLAR(NDLON),ZSLOR(NDLON),ZCLOR(NDLON)
REAL_B :: ZRMUP2(NDLON)
REAL_B :: ZLAMBDA

REAL_B :: POCE(KPDG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADR, ID, INDC, INDK, JI, JK

!     LOCAL REAL SCALARS
REAL_B :: ZC12M1, ZC12P1, ZC2, ZC22M1, ZC22P1, ZC2M1,&
          &ZC2P1, ZDEUPI, ZFACDN, ZFAK, ZFPRIM1, ZFPRIM2, &
          &ZINCOC, ZMU, ZPIS2, ZRMUP1


!     ------------------------------------------------------------------

!*    1. SET INITIAL VALUES.
!        -------------------

IF (LMESSP) THEN
  ID= 1
ELSE
  ID= 0
ENDIF

ZPIS2 = RPI/_TWO_
ZDEUPI = _TWO_*RPI
ZFACDN =FACDI*SQRT(FACE)
ZC12M1 =ZFACDN*ZFACDN - _ONE_
ZC12P1 =ZFACDN*ZFACDN + _ONE_
ZC22M1 =FACDI*FACDI - _ONE_
ZC22P1 =FACDI*FACDI + _ONE_

IF (.NOT.LNEWORO.AND..NOT.LNEWORO2) THEN

!     ------------------------------------------------------------------

!*    2. CALCULATION OF THE LOCAL DILATATION FACTOR.
!        -------------------------------------------

  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      ZLAMBDA = (ZDEUPI/REAL(NLOEN(JK),JPRB)) * REAL(JI-1,JPRB)
      ZSLAC(JI) = RMU(JK)
      ZCLOC(JI) = COS(ZLAMBDA)
      ZSLOC(JI) = SIN(ZLAMBDA)
      ZRMUP2(JI) = - SIN(ZPIS2 - ASIN(RMU(JK))) * ZCLOC(JI)
    ENDDO
    CALL TRACARE(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NLOEN(JK)&
               &,SLAPO,GLAPO,SLOPO,GLOPO,FACDI,NPOTYP)
    CALL TRARECA(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NLOEN(JK)&
               &,SLAPO,GLAPO,SLOPO,GLOPO,ZFACDN,NPOTYP)
    DO JI=1,NLOEN(JK)
      ZRMUP1 = - SIN(ZPIS2 - ASIN(ZSLAC(JI))) * ZCLOC(JI)
      ZFPRIM1 = ((ZC12P1 + ZC12M1*ZRMUP1)*_HALF_/ZFACDN)**2
      ZFPRIM2 = ((ZC22P1 + ZC22M1*ZRMUP2(JI))*_HALF_/FACDI)**2
      XPDS(JI+NSTAGP(JK)-ID) = ZFPRIM1 / ZFPRIM2
    ENDDO
  ENDDO

!     ------------------------------------------------------------------

!*    3. INCREASE OF THE WEIGHTS OVER OCEANS.
!        ------------------------------------

  ZINCOC=XINCOC
  INDK=0
  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      INDC=INDK+JI
      IADR=JI+NSTAGP(JK)-ID
      IF (POCE(INDC) > PSPCM) THEN
        XPDS(IADR) = ZINCOC*XPDS(IADR)
      ENDIF
    ENDDO
    INDK=INDK+NLOEN(JK)
  ENDDO

!     ------------------------------------------------------------------

!*    4  NEW COST FUNCTIONS.
!        -------------------

ELSEIF ( LNEWORO.AND..NOT.LNEWORO2 ) THEN

  ZC2P1=RSTRET*RSTRET+_ONE_
  ZC2M1=RSTRET*RSTRET-_ONE_
  ZC2  = ZC2M1/ZC2P1
  DO JK=1,NDGL
    IF (LELAM) THEN
      ZFAK=_ONE_
    ELSE
      ZMU=(RMU(JK)-_ONE_)/(ZC2P1+RMU(JK)*ZC2M1)
      ZFAK=_ONE_+ZC2*ZMU
    ENDIF
    DO JI=1,NLOEN(JK)
      IADR=JI+NSTAGP(JK)-ID
      XPDS(IADR)=QMIN +(QMAX-QMIN)*ZFAK*EXP(-ABS(XREV(IADR))/HMIN)
    ENDDO
  ENDDO

ELSEIF ( LNEWORO2.AND..NOT.LNEWORO ) THEN

  ZC2=(RSTRET*RSTRET-_ONE_)/(RSTRET*RSTRET+_ONE_)
  DO JK=1,NDGL
    IF (LELAM) THEN
      ZFAK=_ONE_
    ELSE
      ZFAK=_ONE_+ZC2*((RMU(JK)-1)/_TWO_)
    ENDIF
    DO JI=1,NLOEN(JK)
      IADR=JI+NSTAGP(JK)-ID
      XPDS(IADR)=_ONE_+(XINCOC-_ONE_)*ZFAK*EXP(-ABS(XREV(IADR))/HMIN)
    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE INIPZ
