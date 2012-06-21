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

TYPE(control_vector) ,INTENT(IN) :: PVAZX

REAL_B :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL_B :: ZWORK1(NSKFVECS)
TYPE(control_vector) :: ZVAZX

!     LOCAL INTEGER SCALARS
INTEGER_M :: JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZPS

!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

IF (LSKF) THEN
  CALL ALLOCATE_CTLVEC(ZVAZX)
  ZVAZX%data = PVAZX%data * SCALPSQRT_DV%data

  DO JJ=1,NSKFVECS
    ZPS = DOT_PRODUCT(ZVAZX,SKFROT(JJ))
    ZVAZX%data = ZVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  CALL ALLGATHER_CVSECTION(ZVAZX,ZWORK1,1,NSKFVECS)

  DO JI=NSKFVECS,1,-1
    DO JJ=JI+1,NSKFVECS
      ZWORK1(JI) = ZWORK1(JI)-ZWORK1(JJ)*SKFSUBMAT(JI,JJ)
    ENDDO
    ZWORK1(JI) = ZWORK1(JI)/SKFSUBMAT(JI,JI)
  ENDDO

  DO jj=1,NSKFVECS
    ZVAZX%data = ZVAZX%data - SKFMAT(jj)%data * ZWORK1(jj)
  ENDDO

  CALL SET_CVSECTION(ZWORK1,ZVAZX,1,NSKFVECS)

  DO JJ=NSKFVECS,1,-1
    ZPS = DOT_PRODUCT(ZVAZX,SKFROT(JJ))
    ZVAZX%data = ZVAZX%data - ZPS*SKFROT(JJ)%data
  ENDDO

  ZVAZX%data = ZVAZX%data * RSCALPSQRT_DV%data

!     3.    Square root of correlation operator
!           -----------------------------------
  CALL CVARU3I(ZVAZX)
  CALL DEALLOCATE_CTLVEC(ZVAZX)
ELSE
  CALL CVARU3I(PVAZX)
ENDIF

!     2.5   Interpolate from Jb vertical coordinate to model levels

IF (L_JBVCOORD) CALL STEPO ('0AA00MAA0')

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN
!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALSTAT(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
    CALL EBALVERT(ZZP)
  ELSEIF (LBALPV) THEN
    CALL BALSTATPV
  ELSE
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINTL (SPVOR,SP7VOR,ZZP)
    ELSE
      CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    ENDIF
    CALL BALVERT(ZZP)
    IF (LJB_OMEGA_BALANCE) THEN
      CALL BALOMEGATL (SPVOR,SPT,SP7VOR,SP7T,ZDIV)
      SPDIV(:,:) = SPDIV(:,:) + ZDIV(:,:)
    ENDIF
  ENDIF
ENDIF

!     1.    Convert X into X+Xb : add first-guess
!           -------------------------------------

IF (LSUBFG) CALL ADDFGS

RETURN
END SUBROUTINE CVAR2IN
