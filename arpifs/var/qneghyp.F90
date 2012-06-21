SUBROUTINE QNEGHYP(KGL1,KGL2,KSTART,KPROF,PQT,PTT,PSPT)
!****-------------------------------------------------------------------
!**** *QNEGHYP* - takes care of negative and hypersaturated humidities
!****-----------------------------------------------------------------
!**   Interface.
!     ----------
!        *CALL* *QNEGHYP(...)
!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
!        PQT       : humidity field
!        PTT       : temperature field
!        PSP       : surface pressure field
!        Implicit arguments :
!        --------------------
!     Method.
!     -------
!     Externals.
!     ----------
!     Reference.
!        J-N. Thepaut  *ECMWF*
!     Modifications.
!     --------------
!        Original   : 94-04-06
!        Mike Fisher 96/03/13 - use QNEGLIM to limit negative humidities
!        L. Isaksen   94-04-06  Adapted for Message Passing
!        M. Janiskova 99-01-25  Correction in limitation of
!                               hypersaturated humidity
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMSC2   , ONLY : NDIST    ,NDIEND
USE YOMDYN   , ONLY : NLOSP
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KPROF
INTEGER_M :: KSTART



!     ------------------------------------------------------------------
!     arrays.
!     -------
REAL_B :: PQT  (NPROMA,NFLEVG),PTT  (NPROMA,NFLEVG)
REAL_B :: PSPT(NPROMA)

!     === COMPUTED BY GPPRE ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL_B :: ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPXYB ===
! ZDELP0 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP0: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR0 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH0 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR0 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE0 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP0  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

REAL_B :: ZDELP0(NPROMA,0:NFLEVG+1),ZRDELP0(NPROMA,NFLEVG)
REAL_B :: ZLNPR0(NPROMA,  NFLEVG  ),ZALPH0 (NPROMA,NFLEVG)
REAL_B :: ZRTGR0(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE0(NPROMA,  NFLEVG  ),ZRPP0(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IST, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEIGE

!     LOCAL REAL SCALARS
REAL_B :: Z, ZA1, ZB1, ZC1, ZC2, ZC3, ZDELTA, ZEW, ZEWSP, ZQSAT

!     ------------------------------------------------------------------

!*       0.    FUNCTIONS.
!              ----------
#include "fcttrm.h"

!   ----------------------------------------------------------------------

!*       1. INITIALISE AUXILLARY ARRAYS.

IF (LMESSP) THEN
  IST   = KSTART
  IEND  = KPROF
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
ENDIF

!*    1.1   Compute suface pressure

DO JROF=IST,IEND
  IF(NLOSP == 0) THEN
    ZPRE0(JROF,NFLEVG)=EXP(PSPT(JROF))
  ELSE
    ZPRE0(JROF,NFLEVG)=PSPT(JROF)
  ENDIF
ENDDO

!*    1.2   Compute pressure

CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)

!*    1.3   Compute auxiliary arrays related to the vertical

CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0 &
          &,ZRPRE0,ZRPP0)
CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F)

!     ------------------------------------------------------------------


!*       2.    NEGATIVE HUMIDITIES FIRST.

!              ------------------------------------------------

CALL QNEGLIM (PQT,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)

!     ------------------------------------------------------------------
!*       3.    HYPERSATURATED HUMIDITIES.

!              THE PURPOSE IS TO USE A PARABOLA WHICH TANGENTS 0.
!              WHEN Q/QSAT >= 1.1, AND TANGENTS 1. WHEN Q/QSAT<=1..
!              RQ: the coefficients have been precomputed and have
!              to be recomputed if we change the thresholds.
!              ------------------------------------------------

ZA1=1.2_JPRB
ZB1=_ONE_
ZC1=-2.5_JPRB
ZC2=6._JPRB
ZC3=-2.5_JPRB

DO JLEV = 1,NFLEVG
  DO JROF = IST,IEND

!         at the moment we ignore the snow effect.

    LLNEIGE=.FALSE.
    IF(LLNEIGE) THEN
      ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PTT(JROF,JLEV)))
    ELSE
      ZDELTA=_ZERO_
    ENDIF
    ZEW=FOEW(PTT(JROF,JLEV),ZDELTA)
    ZEWSP=ZEW/ZPRE0F(JROF,JLEV)
    ZQSAT=FOQS(ZEWSP)
    Z=PQT(JROF,JLEV)/ZQSAT
    IF(Z > ZB1) THEN
      IF(Z <= ZA1) THEN
        PQT(JROF,JLEV)=ZQSAT*(ZC1*Z**2 + ZC2*Z + ZC3)
      ELSE
        PQT(JROF,JLEV)=ZQSAT*((ZA1+ZB1)/_TWO_)
      ENDIF
    ELSE
      PQT(JROF,JLEV)=PQT(JROF,JLEV)
    ENDIF
    PTT(JROF,JLEV)=PTT(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE QNEGHYP
