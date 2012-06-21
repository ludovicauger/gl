SUBROUTINE CVAR2 (PVAZX)

!     CVAR2 : Transformation of model fields

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background

!     Externals: TRJDIFS CVARU2 MLTEPS BALSTAT BALVERTI CVARU3
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        F. Bouttier   94-10-07   LLTOUCHQ switch = if humidity is changed
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPS
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2 and MLTEPS
!        F. Bouttier   96-07-17   Clean comments
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM for LSTABAL option
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBFG   ,LJBENER  ,&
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

TYPE (distributed_vector), INTENT(OUT) :: PVAZX

REAL_B :: ZZP(NFLSUR,NSPEC2)
TYPE (distributed_vector) :: ZVAZX, ZCHI
REAL_B, ALLOCATABLE         :: ZWORK1(:),ZWORK2(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ISTART, JI, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTOUCHQ

!     LOCAL REAL SCALARS
REAL_B :: ZPS

!     ------------------------------------------------------------------

IF (PVAZX%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVAR2: PVAZX%global_length  /=  NVADIM')

!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

IF (LSUBFG) CALL TRJDIFS

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALSTAT(NFLEVL,NSMAX,NESM0,NSPEC2,SPVOR,SPDIV,SPQ,ZZP,BFACT)
    CALL EBALVERTI(ZZP)
  ELSE
    CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    CALL BALVERTI(ZZP)
  ENDIF
ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

LLTOUCHQ=.TRUE.
CALL CVARU3 (PVAZX,LLTOUCHQ)

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
  CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
  ALLOCATE (ZWORK1(NSKFVECS))
  ALLOCATE (ZWORK2(NSKFVECS))

  ZVAZX%local(:) = PVAZX%local(:) * SCALPSQRT_DV%local(:)

!*     Apply the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT (ZVAZX,SKFROT(JJ))
    ISTART = MAX(JJ, ZVAZX%local_start)
    IEND   = ZVAZX%local_end
    ZVAZX%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)&
     &-ZPS*SKFROT(JJ)%local(ISTART:IEND)
  ENDDO

!*     Apply the square root inverse covariance matrix

  ISTART = ZCHI%local_start
  IEND   = MIN(NSKFVECS, ZCHI%local_end)
  ZCHI%local(ISTART:IEND) = _ZERO_

  ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
  IEND   = ZVAZX%local_end
  ZCHI%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)

  ZWORK1(:) = DVSECTION (ZVAZX,1,NSKFVECS)

  DO JI=1,NSKFVECS
    DO JJ=JI,NSKFVECS
      ZWORK2(JI:JI) = DVSECTION (SKFMAT(JJ),JI,JI)
      IF (JI >= ZCHI%local_start .AND. JI <= ZCHI%local_end)&
       &ZCHI%local(JI) = ZCHI%local(JI) + ZWORK2(JI)*ZWORK1(JJ)
    ENDDO
  ENDDO

  ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
  IEND   = ZVAZX%local_end
  DO JJ=1,NSKFVECS
    ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)&
     &+SKFMAT(JJ)%local(ISTART:IEND)*ZWORK1(JJ)
  ENDDO

!*     Apply the inverse of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
    ISTART = MAX(JJ, ZVAZX%local_start)
    IEND   = ZVAZX%local_end
    ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)&
     &-ZPS*SKFROT(JJ)%local(ISTART:IEND)
  ENDDO

  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    PVAZX%local(:) = ZCHI%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    PVAZX%local(:) = _ZERO_
  ENDWHERE

  CALL DEALLOCATE_VECTOR (ZVAZX)
  CALL DEALLOCATE_VECTOR (ZCHI)
  DEALLOCATE (ZWORK1)
  DEALLOCATE (ZWORK2)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CVAR2
