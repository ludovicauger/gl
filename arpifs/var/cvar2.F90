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
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPS
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2 and MLTEPS
!        F. Bouttier   96-07-17   Clean comments
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM for LSTABAL option
!        Mike Fisher   00-10-26   Jb vertical coordinate
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBFG   ,LJBENER  ,L_JBVCOORD, &
                      &RAMENER  ,BFACT1   ,BFACT2   ,BFACT
USE YOMJGPV  , ONLY : LBALPV
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPQ
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2
USE YOMCVA   , ONLY : NVADIM   ,SCALPSQRT_DV
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT   ,SKFSUBMAT
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

TYPE (distributed_vector), INTENT(OUT) :: PVAZX

REAL_B :: ZZP(NFLSUR,NSPEC2)
TYPE (distributed_vector) :: ZVAZX, ZCHI
REAL_B, ALLOCATABLE         :: ZWORK1(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ISTART, JI, JJ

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
    CALL EBALSTAT(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
    CALL EBALVERTI(ZZP)
  ELSEIF (LBALPV) THEN
    CALL BALSTATPV
  ELSE
    CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    CALL BALVERTI(ZZP)
  ENDIF
ENDIF

!     2.5   Interpolate from model levels to Jb vertical coordinate

IF (L_JBVCOORD) CALL STEPO ('0AA00NAA0')

!     3.    Square root of correlation operator
!           -----------------------------------

CALL CVARU3 (PVAZX)

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
  CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
  ALLOCATE (ZWORK1(NSKFVECS))

  ZVAZX%local(:) = PVAZX%local(:) * SCALPSQRT_DV%local(:)

!*     Apply the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT (ZVAZX,SKFROT(JJ))
    ZVAZX%local(:) = ZVAZX%local(:) - ZPS*SKFROT(JJ)%local(:)
  ENDDO

!*     Apply the square root inverse covariance matrix

  ISTART = ZCHI%local_start
  IEND   = MIN(NSKFVECS, ZCHI%local_end)
  ZCHI%local(ISTART:IEND) = _ZERO_

  ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
  IEND   = ZVAZX%local_end
  ZCHI%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)

  ZWORK1(:) = DVSECTION (ZVAZX,1,NSKFVECS)

  DO JI=ZCHI%local_start,MIN(NSKFVECS,ZCHI%local_end)
!OCL NOVREC
      DO JJ=JI,NSKFVECS
        ZCHI%local(JI) = ZCHI%local(JI) + SKFSUBMAT(JI,JJ)*ZWORK1(JJ)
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
    ZCHI%local(:) = ZCHI%local(:) - ZPS*SKFROT(JJ)%local(:)
  ENDDO

  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    PVAZX%local(:) = ZCHI%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    PVAZX%local(:) = _ZERO_
  ENDWHERE

  CALL DEALLOCATE_VECTOR (ZVAZX)
  CALL DEALLOCATE_VECTOR (ZCHI)
  DEALLOCATE (ZWORK1)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CVAR2
