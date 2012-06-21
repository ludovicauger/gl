SUBROUTINE MLTEPSAD

!**** *MLTEPSAD* - WEIGHT ROSSBY AND GRAVITY COMPONENTS IN CHANGE OF
!                   VARIABLE -- ADJOINT

!     PURPOSE.
!     --------

!     SPLIT INCREMENTS INTO ROSSBY AND GRAVITY WAVE COMPONENTS, MULTIPLY
!     COMPONENTS BY APPROPRIATE WEIGHTS AND RECOMBINE

!**   INTERFACE.
!     ----------

!        *CALL* *MLTEPSAD*

!        INPUT:  SPVOR, SPDIV, SPT

!        OUTPUT: SPVOR, SPDIV, SPT

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *FLTBALAD*  - calculate linearly balanced mass from vorticity


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        Mike Fisher *ECMWF*

!     MODIFICATIONS.
!     --------------

!        11:07:94 Mike Fisher --- original
!        15:05:95 Mike Fisher --- make MLTEPS and MLTEPSIN exact inverses
!        06:06:95 L.Isaksen   --- Reordering of spectral arrays
!        20:02:96 L.Isaksen   --- Adapted for Message Passing
!        30:05:96 Mike Fisher --- Removed calls to CVARU2AD and CVARU2IAD
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
USE YOMJG    , ONLY : NFGMASS  ,NFGGRAV  ,EPSBALM  ,EPSBALW
USE YOMLAP   , ONLY : NASM0    ,MYMS


IMPLICIT NONE



REAL_B :: ZGVOR(NFLEVL,NSPEC2),ZGDIV(NFLEVL,NSPEC2)
REAL_B :: ZGT(NFLEVL,NSPEC2)

REAL_B :: ZBALRM(0:NSMAX),     ZBALGM(0:NSMAX)&
    &,ZBALRW(0:NSMAX),     ZBALGW(0:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGRAV0, IGRAV1, IGRAV2, IM, IMN, JIR, JLEV, JMLOC, JMN, JN

!     LOCAL REAL SCALARS
REAL_B :: ZBALU, ZGM, ZGW, ZRM, ZRW, ZWG


!     ------------------------------------------------------------------

!*    1.    Spectrally varying EPSBAL
!           -------------------------

NFGMASS=2
IGRAV0 = NFGGRAV
IGRAV1 = NFGGRAV+1
IGRAV2 = NFGGRAV+2
ZBALU  = SQRT(_ONE_)

DO JN=0,NSMAX
  ZBALRM(JN) = SQRT(_HALF_/(_ONE_ - EPSBALM(JN)))
  ZBALGM(JN) = SQRT(_HALF_/EPSBALM(JN))
  ZBALRW(JN) = SQRT(_HALF_/(_ONE_ - EPSBALW(JN)))
  ZBALGW(JN) = SQRT(_HALF_/EPSBALW(JN))
ENDDO

!     ------------------------------------------------------------------

!*    6.  Weight the components and recombine
!         -----------------------------------


ZGDIV(:,:) = _ZERO_
ZGT  (:,:) = _ZERO_

DO JMLOC=0,NSMAX
  IM=MYMS(JMLOC)
  DO JIR=0,MIN(1,IM)
    DO JN =IM,NSMAX
      IF (IM == 0.AND.JN <= IGRAV0) THEN
        ZRW=ZBALU
        ZWG=ZBALU
        ZRM=ZBALU
        ZGM=ZBALU
      ELSEIF (IM == 1.AND.JN <= IGRAV1) THEN
        ZRW=ZBALU
        ZGW=ZBALU
        ZRM=ZBALU
        ZGM=ZBALU
      ELSEIF (IM == 2.AND.JN <= IGRAV2) THEN
        ZRW=ZBALU
        ZGW=ZBALU
        ZRM=ZBALU
        ZGM=ZBALU
      ELSEIF (JN <= NFGMASS) THEN
        ZRW=ZBALRW(JN)
        ZGW=ZBALGW(JN)
        ZRM=ZBALRM(JN)
        ZGM=ZBALGM(JN)
      ELSE
        ZRW=ZBALRW(JN)
        ZGW=ZBALGW(JN)
        ZRM=_ZERO_
        ZGM=ZBALGM(JN)
      ENDIF

      IMN = NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        ZGT(JLEV,IMN)   = SPT(JLEV,IMN)*ZGM + ZGT(JLEV,IMN)
        SPT(JLEV,IMN)   = SPT(JLEV,IMN)*(ZRM-ZGM)
        ZGDIV(JLEV,IMN) = SPDIV(JLEV,IMN)*ZGW
        SPDIV(JLEV,IMN) = _ZERO_
        SPVOR(JLEV,IMN) = SPVOR(JLEV,IMN)*ZRW
      ENDDO
    ENDDO
  ENDDO
ENDDO

!     3.  Tides are treated univariately
!         ------------------------------

DO JMLOC=0,NSMAX
  IM=MYMS(JMLOC)
  DO JIR=0,MIN(1,IM)
    DO JN =IM,NSMAX
      IF ((IM == 0.AND.JN <= IGRAV0) .OR.&
       &(IM == 1.AND.JN <= IGRAV1) .OR.&
       &(IM == 2.AND.JN <= IGRAV2)) THEN

        IMN = NASM0(IM)+(JN-IM)*2+JIR
        DO JLEV=1,NFLEVL
          SPT  (JLEV,IMN) = _ZERO_
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDDO

CALL FLTLBALAD

DO JMN=1,NSPEC2
  DO JLEV=1,NFLEVL
    SPDIV(JLEV,JMN) = SPDIV(JLEV,JMN) + ZGDIV(JLEV,JMN)
    SPT  (JLEV,JMN) = SPT  (JLEV,JMN) + ZGT  (JLEV,JMN)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MLTEPSAD
