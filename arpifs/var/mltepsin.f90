SUBROUTINE MLTEPSIN

!**** *MLTEPSIN*  - WEIGHT ROSSBY AND GRAVITY COMPONENTS IN CHANGE OF
!                   VARIABLE - INVERSE

!     PURPOSE.
!     --------

!     SPLIT INCREMENTS INTO ROSSBY AND GRAVITY WAVE COMPONENTS, MULTIPLY
!     COMPONENTS BY APPROPRIATE WEIGHTS AND RECOMBINE

!**   INTERFACE.
!     ----------

!        *CALL* *MLTEPSIN*

!        INPUT:  SPVOR, SPDIV, SPT

!        OUTPUT: SPVOR, SPDIV, SPT

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *FLTLBAL* - calculate balanced mass field from vorticity


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        Mike Fisher *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Original:  11:07:94 Mike Fisher
!        Modified:  06:06:95 L.Isaksen   Reordering of spectral arrays
!        Modified:  20:02:96 L.Isaksen   Adapted for Message Passing
!        30:05:96 Mike Fisher --- Removed calls to CVARU2 and CVARU2I
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NUMP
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
REAL_B :: ZBALU, ZGM, ZGW, ZRM, ZRW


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


!*    2.    Undo weighting of vorticity
!           ----------------------------

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JIR=0,MIN(1,IM)
    DO JN =IM,NSMAX
      IF ((IM == 0.AND.JN <= IGRAV0) .OR.&
       &(IM == 1.AND.JN <= IGRAV1) .OR.&
       &(IM == 2.AND.JN <= IGRAV2)) THEN
        ZRW=ZBALU
      ELSE
        ZRW=ZBALRW(JN)
      ENDIF

      IMN = NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        SPVOR(JLEV,IMN) = SPVOR(JLEV,IMN)/ZRW
      ENDDO
    ENDDO
  ENDDO
ENDDO

!     3.  Reconstruct Rossby component of mass from vorticity
!         ---------------------------------------------------

DO JMN=1,NSPEC2
  DO JLEV=1,NFLEVL
    ZGDIV(JLEV,JMN) = SPDIV(JLEV,JMN)
    ZGT  (JLEV,JMN) = SPT  (JLEV,JMN)
  ENDDO
ENDDO

CALL FLTLBAL

!*    4.  Tides are treated univariately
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

!     5.  Undo weighting of gravity components
!         ------------------------------------

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      IF ((IM == 0.AND.JN <= IGRAV0) .OR.&
       &(IM == 1.AND.JN <= IGRAV1) .OR.&
       &(IM == 2.AND.JN <= IGRAV2)) THEN
        ZGW=ZBALU
        ZRM=ZBALU
        ZGM=ZBALU
      ELSEIF (JN <= NFGMASS) THEN
        ZGW=ZBALGW(JN)
        ZRM=ZBALRM(JN)
        ZGM=ZBALGM(JN)
      ELSE
        ZGW=ZBALGW(JN)
        ZRM=_ZERO_
        ZGM=ZBALGM(JN)
      ENDIF

      IMN = NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        SPDIV(JLEV,IMN) = ZGDIV(JLEV,IMN)/ZGW
        SPT  (JLEV,IMN) = SPT(JLEV,IMN)&
         &+ (ZGT(JLEV,IMN) - ZRM*SPT(JLEV,IMN))/ZGM
      ENDDO
    ENDDO
  ENDDO
ENDDO


RETURN
END SUBROUTINE MLTEPSIN
