SUBROUTINE CVAR2INAD (PVAZG)

!     CVAR2INAD : Transformation of model fields, inverse adjoint

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals: ADDFGSA MLTEPSINAD CVARU2IAD BALVERTAD BALSTATAD CVARU3IAD
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  15:06:92 - Remove the 2 delta eta wave in the T feled
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley, Erik Andersson, Philippe Courtier 07:06:93 - revised
!                                 approach to 2 delta eta noise problem
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSINAD
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne.1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2IAD and MLTEPSINAD
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        John Derber   96-08-27   No call to CVARU2I if LSTABAL
!        F. Bouttier   96-12-13   Change STABAL scalar product
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-06-16   LSTABAL & LELAM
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

TYPE (distributed_vector), INTENT(INOUT) :: PVAZG

REAL_B :: ZZP(NFLSUR,NSPEC2)
TYPE(distributed_vector) :: ZVAZX,ZCHI
REAL_B, ALLOCATABLE :: ZWORK1(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ISTART, JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZPS

!     ------------------------------------------------------------------


IF (PVAZG%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVAR2INAD: PVAZG%global_length  /=  NVADIM')

!     1.    Convert X into X+Xb : add first-guess
!           -------------------------------------

!mf IF (LSUBFG) CALL ADDFGSA <-- this routine does nothing!!

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALVERTAD(ZZP)
    CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
  ELSEIF (LBALPV) THEN
    CALL BALSTATPVAD
  ELSE
    CALL BALVERTAD(ZZP)
    CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  ENDIF
ENDIF

!     2.5   Interpolate from Jb vertical coordinate to model levels

IF (L_JBVCOORD) CALL STEPOAD ('0AA00MAA0')

!     3.    Square root of correlation operator
!           -----------------------------------


IF (.NOT.LSKF) THEN
  CALL CVARU3IAD (PVAZG)
ELSE
  CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
  ZVAZX = _ZERO_
  CALL CVARU3IAD (ZVAZX)

!     4.    Simplified Kalman Filter
!           ------------------------

  CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
  ALLOCATE(ZWORK1(NSKFVECS))

  ZVAZX%local(:) = ZVAZX%local(:) * SCALPSQRT_DV%local(:)

  DO JJ=1,NSKFVECS
    ZPS =  DOT_PRODUCT (ZVAZX,SKFROT(JJ))
    ZVAZX%local(:) = ZVAZX%local(:) - ZPS*SKFROT(JJ)%local(:)
  ENDDO

  ZWORK1(:) = DVSECTION (ZVAZX,1,NSKFVECS)
  DO JJ=1,NSKFVECS
    ZWORK1(JJ) = ZWORK1(JJ)&
     &-DOT_PRODUCT (SKFMAT(JJ),ZVAZX)&
     &+DOT_PRODUCT (SKFSUBMAT(1:NSKFVECS,JJ),ZWORK1(1:NSKFVECS))
    IF (JJ >= ZVAZX%local_start .AND. JJ <= ZVAZX%local_end)&
     &ZVAZX%local(JJ) = ZWORK1(JJ)
  ENDDO

  DO JI=1,NSKFVECS
    IF (JI >= ZVAZX%local_start .AND. JI <= ZVAZX%local_end)&
     &ZVAZX%local(JI) = ZVAZX%local(JI)/SKFMAT(JI)%local(JI)
    ZWORK1(JI:JI) = DVSECTION (ZVAZX,JI,JI)
!OCL NOVREC
    DO JJ=MAX(JI+1,ZVAZX%local_start),MIN(NSKFVECS,ZVAZX%local_end)
      ZVAZX%local(JJ) = ZVAZX%local(JJ) - ZWORK1(JI)*SKFSUBMAT(JI,JJ)
    ENDDO
    IF (JI >= ZVAZX%local_start .AND. JI <= ZVAZX%local_end)&
     &ZCHI%local(JI) = ZVAZX%local(JI)
  ENDDO

  ISTART = MAX(NSKFVECS+1, ZCHI%local_start)
  IEND   = ZCHI%local_end
  ZCHI%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)

  DO JJ=NSKFVECS,1,-1
    ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
    ZCHI%local(:) = ZCHI%local(:) - ZPS*SKFROT(JJ)%local(:)
  ENDDO

  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    PVAZG%local(:) = PVAZG%local(:) + ZCHI%local(:)/SCALPSQRT_DV%local(:)
  ENDWHERE

  CALL DEALLOCATE_VECTOR (ZVAZX)
  CALL DEALLOCATE_VECTOR (ZCHI )
  DEALLOCATE(ZWORK1)
ENDIF


RETURN
END SUBROUTINE CVAR2INAD
