SUBROUTINE CVAR2AD (PVAZG)

!     CVAR2AD : Transformation of model fields, adjoint

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background, adjoint

!     Externals: CVARU3AD CVARU2AD MLTEPSAD BALVERTIAD BALSTATAD TRJDIFSA
!     ----------

!     Author.     W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSAD
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne.1 ,cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2AD and MLTEPSAD
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-06-16   LSTABAL & LELAM option
!        Mike Fisher   00-10-26   Jb vertical coordinate
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBFG    ,LJBENER  ,L_JBVCOORD, &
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

TYPE (distributed_vector), INTENT(INOUT) :: PVAZG

REAL_B :: ZZP(NFLSUR,NSPEC2)
TYPE (distributed_vector) :: ZVAZX, ZCHI
REAL_B, ALLOCATABLE :: ZWORK1(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ISTART, JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZPS, ZZ

!     ------------------------------------------------------------------

IF (PVAZG%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVAR2AD: PVAZG%global_length  /=  NVADIM')

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
  CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
  ALLOCATE(ZWORK1(NSKFVECS))

  ZCHI%local(:) = PVAZG%local(:) * SCALPSQRT_DV%local(:)

!*     Apply the inverse transpose of the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
    ZCHI%local(:) = ZCHI%local(:) - ZPS*SKFROT(JJ)%local(:)
  ENDDO

!*     Apply the square root inverse covariance matrix

  ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
  IEND   = ZVAZX%local_end
  ZVAZX%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)

  ZWORK1(:) = DVSECTION (ZCHI,1,NSKFVECS)
  DO JJ=1,NSKFVECS
    ZZ = DOT_PRODUCT (SKFMAT(JJ),ZCHI)&
     &-DOT_PRODUCT (SKFSUBMAT(1:NSKFVECS,JJ),ZWORK1(1:NSKFVECS))
    IF (JJ >= ZVAZX%local_start .AND. JJ <= ZVAZX%local_end)&
     &ZVAZX%local(JJ) = ZZ
  ENDDO

  ZWORK1(1:NSKFVECS) = DVSECTION (ZCHI,1,NSKFVECS)
  DO JI=1,NSKFVECS
!OCL NOVREC
    DO JJ=MAX(JI,ZVAZX%local_start),MIN(NSKFVECS,ZVAZX%local_end)
      ZVAZX%local(JJ) = ZVAZX%local(JJ) + SKFSUBMAT(JI,JJ)*ZWORK1(JI)
    ENDDO
  ENDDO

!*     Apply the transpose of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS =  DOT_PRODUCT (ZVAZX,SKFROT(JJ))
    ZVAZX%local(:) = ZVAZX%local(:) - ZPS*SKFROT(JJ)%local(:)
  ENDDO

  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    PVAZG%local(:) = ZVAZX%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    PVAZG%local(:) = _ZERO_
  ENDWHERE

  CALL DEALLOCATE_VECTOR (ZVAZX)
  CALL DEALLOCATE_VECTOR (ZCHI)
  DEALLOCATE(ZWORK1)
ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

CALL CVARU3AD (PVAZG)

!     2.5   Interpolate from model levels to Jb vertical coordinate

IF (L_JBVCOORD) CALL STEPOAD ('0AA00NAA0')

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALVERTIAD(ZZP)
    CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
  ELSEIF (LBALPV) THEN
    CALL BALSTATPVAD
  ELSE
    CALL BALVERTIAD(ZZP)
    CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  ENDIF
ENDIF

!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

!mf IF (LSUBFG) CALL TRJDIFSA <-- this routine does nothing!!

RETURN
END SUBROUTINE CVAR2AD
