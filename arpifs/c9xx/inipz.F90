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
! Modified : 01-03-08 S. Alexandru management of the extension zone
!                                  introduction of sea fraction
!                                  unified notations for cost functions
! Modified : 01-11-19 D. Giard    memory saving (allocatable arrays)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NDGUXG   ,NDLUXG
USE PTRSPOR  , ONLY : XREV     ,XPDS     ,XEXT
USE YOMLEG   , ONLY : RMU
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NTSTAGP  ,RSTRET
USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,GLOPO    ,FACDI
USE YOMCST   , ONLY : RPI
USE YOMCLA   , ONLY : FACE     ,QMAX     ,QMIN     ,HMIN     ,&
           &XINCOC   ,LNEWORO  ,LNEWORO2
USE YOMCT0   , ONLY : LELAM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PSPCM

REAL_B :: POCE(KPDG)

!     LOCAL ARRAYS 
REAL_B ,ALLOCATABLE :: ZSLAC(:),ZSLOC(:),ZCLOC(:)
REAL_B ,ALLOCATABLE :: ZSLAR(:),ZSLOR(:),ZCLOR(:)
REAL_B ,ALLOCATABLE :: ZRMUP2(:)
REAL_B :: ZOCE(NDLON,NDGLG)

INTEGER_M :: IADL(NDGLG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADR, INDC, INDK, JI, JL

!     LOCAL REAL SCALARS
REAL_B :: ZC12M1, ZC12P1, ZC2, ZC22M1, ZC22P1, ZC2M1,&
         &ZC2P1, ZFACDN, ZFAK, ZFPRIM1, ZFPRIM2, &
         &ZMU, ZPIS2, Z2PI, ZRMUP1, ZLAMBDA

!     ------------------------------------------------------------------

!*    1. SET INITIAL VALUES.
!        -------------------

!*    1.1. MANAGEMENT OF ADDRESSES

IF (LELAM) THEN
  IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1
ELSE
  IADL(1:NDGLG)=NSTAGP(1:NDGLG)-1
ENDIF  

!*    1.2. MANAGEMENT OF SEA-FRACTION

ZOCE(:,:)= _ZERO_

IF (LELAM) THEN
  DO JL=1,NDGUXG
    DO JI=1,NDLUXG
      ZOCE(JI,JL)= POCE((JL-1)*NDLUXG+JI)
    ENDDO
  ENDDO
ELSE
  INDK= 0
  DO JL=1,NDGLG
    DO JI=1,NLOENG(JL)
      INDC= INDK+JI
      ZOCE(JI,JL)= POCE(INDC)
    ENDDO
    INDK= INDK+NLOENG(JL)
  ENDDO
ENDIF

!*    1.3. MANAGEMENT OF EXTENSION ZONE

XEXT(:,:)= _ONE_

!XEXT(:,:)= -ZERO_
!IF (LELAM) THEN
!  DO JL=1,NDGUXG
!    DO JI=1,NDLUXG
!      XEXT(JI,JL)= _ONE_
!    ENDDO
!    DO JI=NDLUXG+1,NDLON
!      XEXT(JI,JL)= _ZERO_
!    ENDDO
!  ENDDO
!  DO JL=NDGUXG+1,NDGLG
!    DO JI=1,NDLON
!      XEXT(JI,JL)= _ZERO_
!    ENDDO
!  ENDDO
!ELSE
!  DO JL=1,NDGLG
!    DO JI=1,NLOENG(JL)
!     XEXT(JI,JL)= _ONE_
!    ENDDO
!  ENDDO
!ENDIF

!     ------------------------------------------------------------------

!*    2. OLD COST FUNCTION. 
!        ------------------

IF (.NOT.LNEWORO.AND..NOT.LNEWORO2) THEN

!*    2.1. CALCULATION OF THE LOCAL DILATATION FACTOR.

  IF (LELAM) THEN
     DO JL=1,NDGLG
       DO JI=1,NLOENG(JL)
         IADR= JI+IADL(JL)
         XPDS(IADR)= _ONE_
       ENDDO
     ENDDO
  ELSE
    ALLOCATE ( ZSLAC(NDLON) )
    ALLOCATE ( ZSLOC(NDLON) )
    ALLOCATE ( ZCLOC(NDLON) )
    ALLOCATE ( ZSLAR(NDLON) )
    ALLOCATE ( ZSLOR(NDLON) )
    ALLOCATE ( ZCLOR(NDLON) )
    ALLOCATE ( ZRMUP2(NDLON) )

    ZPIS2= RPI/_TWO_
    Z2PI= _TWO_*RPI
    ZFACDN= FACDI*SQRT(FACE)
    ZC12M1= ZFACDN*ZFACDN - _ONE_
    ZC12P1= ZFACDN*ZFACDN + _ONE_
    ZC22M1= FACDI*FACDI - _ONE_
    ZC22P1= FACDI*FACDI + _ONE_

    DO JL=1,NDGLG
      DO JI=1,NLOENG(JL)
        ZLAMBDA= (Z2PI/REAL(NLOENG(JL),JPRB)) * REAL(JI-1,JPRB)
        ZSLAC(JI)= RMU(JL)
        ZCLOC(JI)= COS(ZLAMBDA)
        ZSLOC(JI)= SIN(ZLAMBDA)
        ZRMUP2(JI)= - SIN(ZPIS2 - ASIN(RMU(JL))) * ZCLOC(JI)
      ENDDO
      CALL TRACARE(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NLOENG(JL)&
                 &,SLAPO,GLAPO,SLOPO,GLOPO,FACDI,NPOTYP)
      CALL TRARECA(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NLOENG(JL)&
                 &,SLAPO,GLAPO,SLOPO,GLOPO,ZFACDN,NPOTYP)
      DO JI=1,NLOENG(JL)
        ZRMUP1= - SIN(ZPIS2 - ASIN(ZSLAC(JI))) * ZCLOC(JI)
        ZFPRIM1= ((ZC12P1 + ZC12M1*ZRMUP1)*_HALF_/ZFACDN)**2
        ZFPRIM2= ((ZC22P1 + ZC22M1*ZRMUP2(JI))*_HALF_/FACDI)**2
        IADR= JI+IADL(JL)
        XPDS(IADR)= ZFPRIM1/ZFPRIM2
      ENDDO
    ENDDO

    DEALLOCATE ( ZSLAC )
    DEALLOCATE ( ZSLOC )
    DEALLOCATE ( ZCLOC )
    DEALLOCATE ( ZSLAR )
    DEALLOCATE ( ZSLOR )
    DEALLOCATE ( ZCLOR )
    DEALLOCATE ( ZRMUP2 )
  ENDIF

!*    2.2. INCREASE OF THE WEIGHTS OVER OCEANS.

  DO JL=1,NDGLG
    DO JI=1,NLOENG(JL)
      IADR= JI+IADL(JL)
      IF (ZOCE(JI,JL) > PSPCM) THEN
        XPDS(IADR)= XINCOC*XPDS(IADR)
      ENDIF
    ENDDO
  ENDDO

!     ------------------------------------------------------------------

!*    3. NEW COST FUNCTION : BOUTELOUP.
!        ------------------------------

ELSEIF ( LNEWORO.AND..NOT.LNEWORO2 ) THEN

  ZC2P1= RSTRET*RSTRET+_ONE_
  ZC2M1= RSTRET*RSTRET-_ONE_
  ZC2  = ZC2M1/ZC2P1
  DO JL=1,NDGLG
    IF (LELAM) THEN
      ZFAK= _ONE_
    ELSE
      ZMU= (RMU(JL)-_ONE_)/(ZC2P1+RMU(JL)*ZC2M1)
      ZFAK= _ONE_+ZC2*ZMU
    ENDIF
    DO JI=1,NLOENG(JL)
      IADR= JI+IADL(JL)
      XPDS(IADR)= QMIN +(QMAX-QMIN)*ZFAK*EXP(-ABS(XREV(IADR))/HMIN)&
                                  &*(_ONE_+XINCOC*ZOCE(JI,JL))
    ENDDO
  ENDDO

!     ------------------------------------------------------------------

!*    4. NEW COST FUNCTION : JERCZYNSKI.
!        -------------------------------

ELSEIF ( LNEWORO2.AND..NOT.LNEWORO ) THEN

  ZC2= (RSTRET*RSTRET-_ONE_)/(RSTRET*RSTRET+_ONE_)
  DO JL=1,NDGLG
    IF (LELAM) THEN
      ZFAK= _ONE_
    ELSE
      ZFAK= _ONE_+ZC2*((RMU(JL)-_ONE_)/_TWO_)
    ENDIF
    DO JI=1,NLOENG(JL)
      IADR= JI+IADL(JL)
      XPDS(IADR)= (QMIN+(QMAX-QMIN)*ZFAK*EXP(-ABS(XREV(IADR))/HMIN))&
                 &*(_ONE_+XINCOC*ZOCE(JI,JL))
    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE INIPZ
