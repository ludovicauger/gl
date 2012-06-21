SUBROUTINE CVAR2IN (PVAZX)

!     CVAR2IN : Transformation of model fields, inverse

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals: CVARU3I CVARU2I MLTEPSIN BALSTAT BALVERT ADDFGS
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  15:06:92 - Remove the 2 delta eta wave in the T feled
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley, Erik Andersson, Philippe Courtier 07:06:93 - revised
!                                 approach to 2 delta eta noise problem
!        F. Bouttier   94-10-07   LLTOUCHQ switch = if humidity is changed
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSIN
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1,cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2I and MLTEPSIN
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        John Derber   96-08-27   No call to CVARU2I if LSTABAL
!        F. Bouttier   96-12-13   Change STABAL scalar product
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM and STABAL option
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBFG    ,LJBENER  ,&
                      &RAMENER  ,BFACT1   ,BFACT2   ,BFACT
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPQ
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2
USE YOMCVA   , ONLY : NVADIM   ,SCALPSQRT_DV
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

TYPE (distributed_vector),INTENT(INOUT) :: PVAZX

REAL_B :: ZZP(NFLSUR,NSPEC2)
TYPE (distributed_vector) :: ZVAZX,ZCHI
REAL_B, ALLOCATABLE         :: ZWORK1(:),ZWORK2(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ISTART, JI, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTOUCHQ

!     LOCAL REAL SCALARS
REAL_B :: ZPS

!     ------------------------------------------------------------------

IF (PVAZX%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVAR2IN: PVAZX%global_length  /=  NVADIM')

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
  CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
  ALLOCATE(ZWORK1(NSKFVECS))
  ALLOCATE(ZWORK2(NSKFVECS))

  ZCHI%local(:) = PVAZX%local(:) * SCALPSQRT_DV%local(:)

  DO JJ=1,NSKFVECS
    ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
    ISTART = MAX(JJ, ZVAZX%local_start)
    IEND   = ZVAZX%local_end
    ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)&
     &-ZPS*SKFROT(JJ)%local(ISTART:IEND)
  ENDDO

  DO JI=NSKFVECS,1,-1
    IF (JI >= ZVAZX%local_start .AND. JI <= ZVAZX%local_end)&
     &ZVAZX%local(JI) = ZCHI%local(JI)
    IF (JI < NSKFVECS) THEN
      ZWORK1(JI+1:NSKFVECS) = DVSECTION (ZVAZX,JI+1,NSKFVECS)
      DO JJ=JI+1,NSKFVECS
        ZWORK2(JI:JI) = DVSECTION (SKFMAT(JJ),JI,JI)
        IF (JI >= ZVAZX%local_start .AND. JI <= ZVAZX%local_end)&
         &ZVAZX%local(JI) = ZVAZX%local(JI)-ZWORK1(JJ)*ZWORK2(JI)
      ENDDO
    ENDIF
    IF (JI >= ZVAZX%local_start .AND. JI <= ZVAZX%local_end)&
     &ZVAZX%local(JI) = ZVAZX%local(JI)/SKFMAT(JI)%local(JI)
  ENDDO

  ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
  IEND   = ZVAZX%local_end
  ZVAZX%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)

  ZWORK1(:) = DVSECTION (ZVAZX,1,NSKFVECS)
  DO JJ=1,NSKFVECS
    ZVAZX%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)&
     &-SKFMAT(JJ)%local(ISTART:IEND)*ZWORK1(JJ)
  ENDDO

  DO JJ=NSKFVECS,1,-1
    ZPS =  DOT_PRODUCT (ZVAZX,SKFROT(JJ))
    ISTART = MAX(JJ, ZVAZX%local_start)
    IEND   = ZVAZX%local_end
    ZVAZX%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)&
     &-ZPS*SKFROT(JJ)%local(ISTART:IEND)
  ENDDO

  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    PVAZX%local(:) = ZVAZX%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    PVAZX%local(:) = _ZERO_
  ENDWHERE

  CALL DEALLOCATE_VECTOR (ZVAZX)
  CALL DEALLOCATE_VECTOR (ZCHI)
  DEALLOCATE(ZWORK1)
  DEALLOCATE(ZWORK2)
ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

LLTOUCHQ=.TRUE.
CALL CVARU3I (PVAZX,LLTOUCHQ)

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN
!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALSTAT(NFLEVL,NSMAX,NESM0,NSPEC2,SPVOR,SPDIV,SPQ,ZZP,BFACT)
    CALL EBALVERT(ZZP)
  ELSE
    CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    CALL BALVERT(ZZP)
  ENDIF
ENDIF

!     1.    Convert X into X+Xb : add first-guess
!           -------------------------------------

IF (LSUBFG) CALL ADDFGS

RETURN
END SUBROUTINE CVAR2IN
