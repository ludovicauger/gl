SUBROUTINE GPTF1(LDFULLIMP,KSTART,KPROF,LDLSTEP,&
 &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
 &PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,&
 &PUT9,PVT9,PTT9,PQT9,PO3T9,PDIVT9,PTT9L,PTT9M,PSVT9,PSPT9,PSPT9L,&
 &PSPT9M,PLT9,PIT9,PAT9,PSPD9,PSVD9,PSPD9L,PSVD9L,PSPD9M,PSVD9M,&
 &PVORT0,PUT0L,PVT0L,PVORT9,PUT9L,PVT9L)

!**** *GPTF1* - Timefilter part 1

!     Purpose.
!     --------
!           Performs part 1 of the time-filtering for the t-dt array.

!**   Interface.
!     ----------
!        *CALL* *GPTF1(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              P.T0 - timestep t
!                              P.T9 - timestep t-dt
!                              LDLSTEP - check on the last time step.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-02-01
!      Modified 94-06-20 by M.Hamrud : upper air grid-point file
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 96-03-07 by C. Temperton (no time-filter if LTWOTL)
!      Modified 96-02-20 by L.Isaksen (Adapted for Message Passing)
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 98-01-08 by E.Holm (Included spectral ozone)
!      Modified 99-08-16 by C. Temperton (removed redundant RKROMA)
!      Modified 15-10-01 D.Salmond FULLIMP mods
!      J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMDYN   , ONLY : REPS1    ,REPS2    ,REPSM1   ,REPSM2
USE YOMCT0   , ONLY : LTWOTL   ,LNHDYN   ,LVSLWBC  ,LPC_FULL


IMPLICIT NONE


LOGICAL LDFULLIMP
!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART

!     DUMMY LOGICAL SCALARS
LOGICAL LDLSTEP



REAL_B :: PUT0(NPROMA,NFLEVG),PUT9(NPROMA,NFLEVG)
REAL_B :: PVT0(NPROMA,NFLEVG),PVT9(NPROMA,NFLEVG)
REAL_B :: PTT0(NPROMA,NFLEVG),PTT9(NPROMA,NFLEVG)
REAL_B :: PQT0(NPROMA,NFLEVG),PQT9(NPROMA,NFLEVG)
REAL_B :: PO3T0(NPROMA,NFLEVG),PO3T9(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG),PDIVT9(NPROMA,NFLEVG)
REAL_B :: PTT0L(NPROMA,NFLEVG),PTT9L(NPROMA,NFLEVG)
REAL_B :: PTT0M(NPROMA,NFLEVG),PTT9M(NPROMA,NFLEVG)
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS),PSVT9(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0 (NPROMA),PSPT9 (NPROMA)
REAL_B :: PSPT0L(NPROMA),PSPT9L(NPROMA)
REAL_B :: PSPT0M(NPROMA),PSPT9M(NPROMA)
REAL_B :: PLT0(NPROMA,NFLEVG),PLT9(NPROMA,NFLEVG)
REAL_B :: PIT0(NPROMA,NFLEVG),PIT9(NPROMA,NFLEVG)
REAL_B :: PAT0(NPROMA,NFLEVG),PAT9(NPROMA,NFLEVG)
REAL_B :: PSPD0(NPROMA,NFLEVG),PSPD9(NPROMA,NFLEVG)
REAL_B :: PSVD0(NPROMA,NFLEVG),PSVD9(NPROMA,NFLEVG)
REAL_B :: PSPD0L(NPROMA,NFLEVG),PSPD9L(NPROMA,NFLEVG)
REAL_B :: PSVD0L(NPROMA,NFLEVG),PSVD9L(NPROMA,NFLEVG)
REAL_B :: PSPD0M(NPROMA,NFLEVG),PSPD9M(NPROMA,NFLEVG)
REAL_B :: PSVD0M(NPROMA,NFLEVG),PSVD9M(NPROMA,NFLEVG)
REAL_B :: PVORT0(NPROMA,NFLEVG),PVORT9(NPROMA,NFLEVG)
REAL_B :: PUT0L(NPROMA,NFLEVG),PUT9L(NPROMA,NFLEVG)
REAL_B :: PVT0L(NPROMA,NFLEVG),PVT9L(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZREST, ZRESTM

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER (PART 1)
!           ----------------------------

IF (LTWOTL) THEN

  DO JK=1,NFLEVG
    DO JL=KSTART,KPROF
      PUT9(JL,JK)=PUT0(JL,JK)
      PVT9(JL,JK)=PVT0(JL,JK)
      IF(LDFULLIMP.OR.LPC_FULL)THEN
        IF(NFTHER.GE.1) THEN
          PTT9(JL,JK)  = PTT0(JL,JK)
          PTT9L(JL,JK) = PTT0L(JL,JK)
          PTT9M(JL,JK) = PTT0M(JL,JK)
        ENDIF
        IF(LSPQ.OR.LGPQ) THEN
          PQT9(JL,JK) = PQT0(JL,JK)
        ENDIF
        IF(LSPO3.OR.LGPO3) THEN
          PO3T9(JL,JK) = PO3T0(JL,JK)
        ENDIF
        IF(LSPL.OR.LGPL) THEN
          PLT9(JL,JK) = PLT0(JL,JK)
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          PIT9(JL,JK) = PIT0(JL,JK)
        ENDIF
        IF(LSPA.OR.LGPA) THEN
          PAT9(JL,JK) = PAT0(JL,JK)
        ENDIF
        IF(LNHDYN) THEN
          PSPD9(JL,JK) = PSPD0(JL,JK)
          PSVD9(JL,JK) = PSVD0(JL,JK)
          PSPD9L(JL,JK) =PSPD0L(JL,JK)
          PSVD9L(JL,JK) =PSVD0L(JL,JK)
          PSPD9M(JL,JK) =PSPD0M(JL,JK)
          PSVD9M(JL,JK) =PSVD0M(JL,JK)
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  IF(LDFULLIMP.OR.LPC_FULL)THEN
    DO JL=KSTART,KPROF
      PSPT9(JL)  = PSPT0(JL)
      PSPT9L(JL) = PSPT0L(JL)
      PSPT9M(JL) = PSPT0M(JL)
    ENDDO

    DO JVAR=1,NFPASS
      DO JK=1,NFLEVG
        DO JL=KSTART,KPROF
          PSVT9(JL,JK,JVAR) = PSVT0(JL,JK,JVAR)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ELSE

  ZREST  = _ONE_-(REPS1+REPS2)
  ZRESTM = _ONE_-(REPSM1+REPSM2)
  IF(.NOT.LDLSTEP) THEN
    DO JK=1,NFLEVG
      DO JL=KSTART,KPROF
        PUT9(JL,JK)  = REPS1*PUT9(JL,JK)  +ZREST*PUT0(JL,JK)
        PVT9(JL,JK)  = REPS1*PVT9(JL,JK)  +ZREST*PVT0(JL,JK)
        PDIVT9(JL,JK)= REPS1*PDIVT9(JL,JK)+ZREST*PDIVT0(JL,JK)
        IF (LVSLWBC) THEN
          PVORT9(JL,JK)= REPS1*PVORT9(JL,JK)+ZREST*PVORT0(JL,JK)
          PUT9L(JL,JK)= REPS1*PUT9L(JL,JK)+ZREST*PUT0L(JL,JK)
          PVT9L(JL,JK)= REPS1*PVT9L(JL,JK)+ZREST*PVT0L(JL,JK)
        ENDIF
        IF(NFTHER >= 1) THEN
          PTT9(JL,JK)  = REPS1*PTT9(JL,JK) +ZREST*PTT0(JL,JK)
          PTT9L(JL,JK) = REPS1*PTT9L(JL,JK)+ZREST*PTT0L(JL,JK)
          PTT9M(JL,JK) = REPS1*PTT9M(JL,JK)+ZREST*PTT0M(JL,JK)
        ENDIF
        IF(LSPQ.OR.LGPQ) THEN
          PQT9(JL,JK) = REPSM1*PQT9(JL,JK)  +ZRESTM*PQT0(JL,JK)
        ENDIF
        IF(LSPO3.OR.LGPO3) THEN
          PO3T9(JL,JK) = REPSM1*PO3T9(JL,JK)+ZRESTM*PO3T0(JL,JK)
        ENDIF
        IF(LSPL.OR.LGPL) THEN
          PLT9(JL,JK) = REPSM1*PLT9(JL,JK)  +ZRESTM*PLT0(JL,JK)
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          PIT9(JL,JK) = REPSM1*PIT9(JL,JK)  +ZRESTM*PIT0(JL,JK)
        ENDIF
        IF(LSPA.OR.LGPA) THEN
          PAT9(JL,JK) = REPSM1*PAT9(JL,JK)+ZRESTM*PAT0(JL,JK)
        ENDIF
        IF(LNHDYN) THEN
          PSPD9(JL,JK) = REPSM1*PSPD9(JL,JK)+ZRESTM*PSPD0(JL,JK)
          PSVD9(JL,JK) = REPSM1*PSVD9(JL,JK)+ZRESTM*PSVD0(JL,JK)
          PSPD9L(JL,JK) =REPSM1*PSPD9L(JL,JK)+ZRESTM*PSPD0L(JL,JK)
          PSVD9L(JL,JK) =REPSM1*PSVD9L(JL,JK)+ZRESTM*PSVD0L(JL,JK)
          PSPD9M(JL,JK) =REPSM1*PSPD9M(JL,JK)+ZRESTM*PSPD0M(JL,JK)
          PSVD9M(JL,JK) =REPSM1*PSVD9M(JL,JK)+ZRESTM*PSVD0M(JL,JK)
        ENDIF
      ENDDO
    ENDDO

    DO JVAR=1,NFPASS
      DO JK=1,NFLEVG
        DO JL=KSTART,KPROF
          PSVT9(JL,JK,JVAR) = REPS1*PSVT9(JL,JK,JVAR)+ZREST*PSVT0(JL,JK,JVAR)
        ENDDO
      ENDDO
    ENDDO

    DO JL=KSTART,KPROF
      PSPT9(JL)  = REPS1*PSPT9(JL) +ZREST*PSPT0(JL)
      PSPT9L(JL) = REPS1*PSPT9L(JL)+ZREST*PSPT0L(JL)
      PSPT9M(JL) = REPS1*PSPT9M(JL)+ZREST*PSPT0M(JL)
    ENDDO

  ELSE

    DO JK=1,NFLEVG
      DO JL=KSTART,KPROF
        PUT9(JL,JK)   = _ZERO_
        PVT9(JL,JK)   = _ZERO_
        PDIVT9(JL,JK) = _ZERO_
        IF (LVSLWBC) THEN
          PVORT9(JL,JK) = _ZERO_
          PUT9L (JL,JK) = _ZERO_
          PVT9L (JL,JK) = _ZERO_
        ENDIF
        IF(NFTHER >= 1) THEN
          PTT9(JL,JK)  = _ZERO_
          PTT9L(JL,JK) = _ZERO_
          PTT9M(JL,JK) = _ZERO_
        ENDIF
        IF(LSPQ.OR.LGPQ) THEN
          PQT9(JL,JK) = _ZERO_
        ENDIF
        IF(LSPO3.OR.LGPO3) THEN
          PO3T9(JL,JK) = _ZERO_
        ENDIF
        IF(LSPL.OR.LGPL) THEN
          PLT9(JL,JK) = _ZERO_
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          PIT9(JL,JK) = _ZERO_
        ENDIF
        IF(LSPA.OR.LGPA) THEN
          PAT9(JL,JK) = _ZERO_
        ENDIF
        IF(LNHDYN) THEN
          PSPD9(JL,JK)  = _ZERO_
          PSVD9(JL,JK)  = _ZERO_
          PSPD9L(JL,JK) = _ZERO_
          PSVD9L(JL,JK) = _ZERO_
          PSPD9M(JL,JK) = _ZERO_
          PSVD9M(JL,JK) = _ZERO_
        ENDIF
      ENDDO
    ENDDO

    DO JVAR=1,NFPASS
      DO JK=1,NFLEVG
        DO JL=KSTART,KPROF
          PSVT9(JL,JK,JVAR) = _ZERO_
        ENDDO
      ENDDO
    ENDDO

    DO JL=KSTART,KPROF
      PSPT9(JL)  = _ZERO_
      PSPT9L(JL) = _ZERO_
      PSPT9M(JL) = _ZERO_
    ENDDO

  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPTF1
