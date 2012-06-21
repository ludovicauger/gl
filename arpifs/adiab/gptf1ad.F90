SUBROUTINE GPTF1AD( &
 ! --- INPUT ---------------------------------------------------------
 &KST,KEN,LDLSTEP,&
 ! --- INPUT-OUTPUT --------------------------------------------------
 &PGMV,PGMVS,PGFL,&
 ! --- INPUT-TEST ----------------------------------------------------
 &CDLOCK)


!**** *GPTF1AD* - Timefilter part 1. adjoint.

!     Purpose.
!     --------
!           Performs part 1 of the time-filtering for the t-dt array.adjoint

!**   Interface.
!     ----------
!        *CALL* *GPTF1AD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!         KST          : start of work
!         KEN          : depth of work
!         LDLSTEP      : check on the last time step.

!        INPUT/OUTPUT:
!         PGMV         : "t" and "t-dt" upper air GMV variables.
!         PGMVS        : "t" and "t-dt" surface GMV variables.
!         PGFL         : "t" and "t-dt" GFL variables.

!        INPUT-TEST:
!         CDLOCK       : contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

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
!        Jean-Noel THEPAUT  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-03-17
!        Modified 96-02-20 by L.Isaksen (Adapted for Message Passing)
!        Modified 98-01-08 by E.Holm (Included ozone)
!        Modified 99-08-16 by C.Temperton (removed redundant RKROMA)
!        Modofied 98-11-20 By M.Charron (Included NH variables)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFTHER,   NPROMA
USE YOMDYN   , ONLY : REPS1    ,REPS2    ,REPSM1   ,REPSM2
USE YOMCT0   , ONLY : LNHDYN   ,LVSLWBC
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMGMV

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEN
LOGICAL,INTENT(IN)    :: LDLSTEP

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)
REAL_B,INTENT(INOUT)  :: PGMV (NPROMA,NFLEVG,NDIMGMV)
REAL_B,INTENT(INOUT)  :: PGMVS(NPROMA,NDIMGMVS)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL:
INTEGER_M :: JGFL,JL,JK
REAL_B :: ZREST, ZRESTM

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPTF1AD') CALL ABOR1('GPTF1AD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER (PART 1)
!           ----------------------------


ZREST  = _ONE_ - (REPS1+REPS2)
ZRESTM = _ONE_ - (REPSM1+REPSM2)

IF(.NOT.LDLSTEP) THEN
  DO JK=1,NFLEVG
    DO JL=KST,KEN
      PGMV(JL,JK,YT0%MU)  =PGMV(JL,JK,YT0%MU)  +ZREST*PGMV(JL,JK,YT9%MU)
      PGMV(JL,JK,YT9%MU)  =REPS1*PGMV(JL,JK,YT9%MU)
      PGMV(JL,JK,YT0%MV)  =PGMV(JL,JK,YT0%MV)  +ZREST*PGMV(JL,JK,YT9%MV)
      PGMV(JL,JK,YT9%MV)  =REPS1*PGMV(JL,JK,YT9%MV)
      PGMV(JL,JK,YT0%MDIV)=PGMV(JL,JK,YT0%MDIV)+ZREST*PGMV(JL,JK,YT9%MDIV)
      PGMV(JL,JK,YT9%MDIV)=REPS1*PGMV(JL,JK,YT9%MDIV)
    ENDDO
    IF (LVSLWBC) THEN
      DO JL=KST,KEN
        PGMV(JL,JK,YT0%MVOR)=PGMV(JL,JK,YT0%MVOR)+ZREST*PGMV(JL,JK,YT9%MVOR)
        PGMV(JL,JK,YT9%MVOR)= REPS1*PGMV(JL,JK,YT9%MVOR)
        PGMV(JL,JK,YT0%MUL)=PGMV(JL,JK,YT0%MUL)+ZREST*PGMV(JL,JK,YT9%MUL)
        PGMV(JL,JK,YT9%MUL)= REPS1*PGMV(JL,JK,YT9%MUL)
        PGMV(JL,JK,YT0%MVL)=PGMV(JL,JK,YT0%MVL)+ZREST*PGMV(JL,JK,YT9%MVL)
        PGMV(JL,JK,YT9%MVL)= REPS1*PGMV(JL,JK,YT9%MVL)
      ENDDO
    ENDIF
    IF(NFTHER >= 1) THEN
      DO JL=KST,KEN
        PGMV(JL,JK,YT0%MT)  =PGMV(JL,JK,YT0%MT)  +ZREST*PGMV(JL,JK,YT9%MT)
        PGMV(JL,JK,YT9%MT)  =REPS1*PGMV(JL,JK,YT9%MT)
        PGMV(JL,JK,YT0%MTL) =PGMV(JL,JK,YT0%MTL) +ZREST*PGMV(JL,JK,YT9%MTL)
        PGMV(JL,JK,YT9%MTL) =REPS1*PGMV(JL,JK,YT9%MTL)
        PGMV(JL,JK,YT0%MTM) =PGMV(JL,JK,YT0%MTM) +ZREST*PGMV(JL,JK,YT9%MTM)
        PGMV(JL,JK,YT9%MTM) =REPS1*PGMV(JL,JK,YT9%MTM)
      ENDDO
    ENDIF
    IF(LNHDYN) THEN
      DO JL=KST,KEN
        PGMV(JL,JK,YT0%MSPD)=PGMV(JL,JK,YT0%MSPD)+ZRESTM*PGMV(JL,JK,YT9%MSPD)
        PGMV(JL,JK,YT9%MSPD) = REPSM1*PGMV(JL,JK,YT9%MSPD)
        PGMV(JL,JK,YT0%MSVD)=PGMV(JL,JK,YT0%MSVD)+ZRESTM*PGMV(JL,JK,YT9%MSVD)
        PGMV(JL,JK,YT9%MSVD) = REPSM1*PGMV(JL,JK,YT9%MSVD)
        PGMV(JL,JK,YT0%MSPDL)=PGMV(JL,JK,YT0%MSPDL)+ZRESTM*PGMV(JL,JK,YT9%MSPDL)
        PGMV(JL,JK,YT9%MSPDL) =REPSM1*PGMV(JL,JK,YT9%MSPDL)
        PGMV(JL,JK,YT0%MSVDL)=PGMV(JL,JK,YT0%MSVDL)+ZRESTM*PGMV(JL,JK,YT9%MSVDL)
        PGMV(JL,JK,YT9%MSVDL) =REPSM1*PGMV(JL,JK,YT9%MSVDL)
        PGMV(JL,JK,YT0%MSPDM)=PGMV(JL,JK,YT0%MSPDM)+ZRESTM*PGMV(JL,JK,YT9%MSPDM)
        PGMV(JL,JK,YT9%MSPDM) =REPSM1*PGMV(JL,JK,YT9%MSPDM)
        PGMV(JL,JK,YT0%MSVDM)=PGMV(JL,JK,YT0%MSVDM)+ZRESTM*PGMV(JL,JK,YT9%MSVDM)
        PGMV(JL,JK,YT9%MSVDM) =REPSM1*PGMV(JL,JK,YT9%MSVDM)
      ENDDO
    ENDIF
  ENDDO

  DO JGFL=1,YGFL%NUMFLDS
    DO JK=1,NFLEVG
      DO JL=KST,KEN
        PGFL(JL,JK,YGFLC(JGFL)%MP) = PGFL(JL,JK,YGFLC(JGFL)%MP)+&
        & ZRESTM*PGFL(JL,JK,YGFLC(JGFL)%MP9)
        PGFL(JL,JK,YGFLC(JGFL)%MP9)=REPSM1*PGFL(JL,JK,YGFLC(JGFL)%MP9)
      ENDDO
    ENDDO
  ENDDO


  DO JL=KST,KEN
    PGMVS(JL,YT0%MSP) =PGMVS(JL,YT0%MSP) +ZREST*PGMVS(JL,YT9%MSP)
    PGMVS(JL,YT9%MSP) =REPS1*PGMVS(JL,YT9%MSP)
    PGMVS(JL,YT0%MSPL)=PGMVS(JL,YT0%MSPL)+ZREST*PGMVS(JL,YT9%MSPL)
    PGMVS(JL,YT9%MSPL)=REPS1*PGMVS(JL,YT9%MSPL)
    PGMVS(JL,YT0%MSPM)=PGMVS(JL,YT0%MSPM)+ZREST*PGMVS(JL,YT9%MSPM)
    PGMVS(JL,YT9%MSPM)=REPS1*PGMVS(JL,YT9%MSPM)
  ENDDO

ELSE

  PGMV(:,:,YT0%NDIM+1:) = _ZERO_
  PGMVS(:,YT0%NDIMS+1:) = _ZERO_

  DO JGFL=1,YGFL%NUMFLDS
    DO JK=1,NFLEVG
      DO JL=KST,KEN
        PGFL(JL,JK,YGFLC(JGFL)%MP9) = _ZERO_
      ENDDO
    ENDDO
  ENDDO
  
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE GPTF1AD
