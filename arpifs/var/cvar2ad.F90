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
!        Mike Fisher 2000-10-26   Jb vertical coordinate
!        Mike Fisher 2001-12-03   Omega-equation balance operator
!        Y.Tremolet  2002-08-05   Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LSUBFG    ,LJBENER  ,L_JBVCOORD, &
                      &RAMENER  ,BFACT1   ,BFACT2   ,BFACT, &
                      &LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPQ       ,SPT, SP7VOR, SP7T
USE YOMJGPV  , ONLY : LBALPV
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2
USE YOMCVA   , ONLY : SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT   ,SKFSUBMAT
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZG

REAL_B :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL_B :: ZWORK1(NSKFVECS), ZWORK2(NSKFVECS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZPS

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  PVAZG%data = PVAZG%data * SCALPSQRT_DV%data

!*     Apply the inverse transpose of the rotation matrix

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(PVAZG,SKFROT(JJ))
    PVAZG%data = PVAZG%data - ZPS*SKFROT(JJ)%data
  ENDDO

!*     Apply the square root inverse covariance matrix

  CALL ALLGATHER_CVSECTION(PVAZG,ZWORK2,1,NSKFVECS)

  ZWORK1=ZWORK2  ! Otherwise needs adding inside SET_CVSECTION

  DO ji=1,NSKFVECS
    DO jj=ji,NSKFVECS
      ZWORK1(jj) = ZWORK1(jj) + SKFSUBMAT(ji,jj)*ZWORK2(ji)
    ENDDO
  ENDDO

  DO jj=1,NSKFVECS
    ZWORK1(jj) = ZWORK1(jj) + DOT_PRODUCT(SKFMAT(jj),PVAZG)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,PVAZG,1,NSKFVECS)

!*     Apply the transpose of the rotation matrix

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(PVAZG,SKFROT(JJ))
    PVAZG%data = PVAZG%data - ZPS*SKFROT(JJ)%data
  ENDDO

  PVAZG%data = PVAZG%data * RSCALPSQRT_DV%data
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
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD (SPVOR,SP7VOR,ZZP)
    ELSE
      CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    ENDIF
    IF (LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = -SPDIV(:,:)
      CALL BALOMEGAAD (SPVOR,SPT,SP7VOR,SP7T,ZDIV)
    ENDIF
  ENDIF
ENDIF

!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

!mf IF (LSUBFG) CALL TRJDIFSA <-- this routine does nothing!!

RETURN
END SUBROUTINE CVAR2AD
