SUBROUTINE REGVORP(NFLEV,NSMAX,NSPEC2,NASM0,NCASES,FACT1,FACT2)

!       Estimate empirical horizontal balance coefficients(fact1,fact2)
!       by a linear regression between vorticity and P differences :
!        first P_i = sigam (T_i)
!        then calibrate reglin P_b = [A].vor
!              with [A]=[cov(vor,vor)]^-1 . [cov(vor,P)]
!              and [A] restricted to be bidiagonal for each m :
!                   P(n,m) = f1(n,m).vor(n-1,m) + f2(n,m).vor(n+1,m)

!      Author : J. Derber ECMWF Oct 96
!      Cleaned by F. Bouttier, Oct 96

!   Output :
!     fact1,fact2  - horizontal balance coeffients (f1,f2)
!    ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV,NSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN) :: NASM0(0:NSMAX)
INTEGER(KIND=JPIM), INTENT(IN) :: NCASES
REAL(KIND=JPRB),    INTENT(OUT) :: FACT1(NSPEC2),FACT2(NSPEC2)

INTEGER(KIND=JPIM) :: JS, JNM, JM, JCASE, IRI, INM, IN2, IN1, IN
REAL(KIND=JPRB) :: SPVOR(NFLEV,NSPEC2),SPT (NFLEV,NSPEC2),SPDIV(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: SPQ  (NFLEV,NSPEC2),SPO3(NFLEV,NSPEC2),SPSP(NSPEC2)
REAL(KIND=JPRB) :: SPP(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: COV1(NSPEC2),COV2(NSPEC2),COV3(NSPEC2)
REAL(KIND=JPRB) :: RHSM1(NSPEC2),RHSM2(NSPEC2)
REAL(KIND=JPRB) :: ZZZ, ZSP, ZSD, ZMF

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!    ------------------------------------------------------------------

!           1. Compute (Vor,Vor) and (P,P) covariances

IF (LHOOK) CALL DR_HOOK('REGVORP',0,ZHOOK_HANDLE)
PRINT*,' regvorp: computing (vor,vor) and (P,P) covariances'
RHSM1(:)=0._JPRB
RHSM2(:)=0._JPRB
COV1(:)=0._JPRB
COV2(:)=0._JPRB
COV3(:)=0._JPRB
LOOPCASE : DO JCASE=1,NCASES
  WRITE(0,*) '            READING DATA, CASE=',JCASE
  CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,JCASE)
  WRITE(0,*) '      READING DONE '
  DO JS=1,NSPEC2
    CALL SIGAM(NFLEV,SPP(:,JS),SPT(:,JS),SPSP(JS))
  ENDDO
  WRITE(0,*) '      SIGAM DONE NSMAX NSPEC2 ',NSMAX,NSPEC2
  MLOOP : DO JM=0,NSMAX
    DO IRI=0,MIN(1,JM)
      IN2=NSMAX
      IN1=JM
!                             tridiagonal matrix, first and last lines
      IF (IN1<IN2) THEN
        INM=NASM0(JM)+(IN1-JM)*2+IRI
        COV1(INM)=COV1(INM)+SUM(SPVOR(:,INM+2)*SPVOR(:,INM+2))
        RHSM1(INM)=RHSM1(INM)+SUM(SPVOR(:,INM+2)*SPP(:,INM))
        INM=NASM0(JM)+(IN2-JM)*2+IRI
        COV2(INM)=COV2(INM)+SUM(SPVOR(:,INM-2)*SPVOR(:,INM-2))
        RHSM2(INM)=RHSM2(INM)+SUM(SPVOR(:,INM-2)*SPP(:,INM))
      ENDIF
!                                 tridiagonal matrix, central lines
      IF (IN1+1<=IN2-1) THEN
        DO IN=IN1+1,IN2-1
          INM=NASM0(JM)+(IN-JM)*2+IRI
          COV1(INM)=COV1(INM)+SUM(SPVOR(:,INM+2)*SPVOR(:,INM+2))
          COV2(INM)=COV2(INM)+SUM(SPVOR(:,INM-2)*SPVOR(:,INM-2))
          COV3(INM)=COV3(INM)+SUM(SPVOR(:,INM+2)*SPVOR(:,INM-2))
          RHSM2(INM)=RHSM2(INM)+SUM(SPVOR(:,INM-2)*SPP(:,INM))
          RHSM1(INM)=RHSM1(INM)+SUM(SPVOR(:,INM+2)*SPP(:,INM))
        ENDDO
      ENDIF
    ENDDO
  ENDDO MLOOP
ENDDO LOOPCASE

!        2. Solve linear regression problem P=f(vor) using the covariances

PRINT*,' regvorp: solving bidiagonal vor->P linear regression'
FACT1(:)=0._JPRB
FACT2(:)=0._JPRB
DO JNM=1,NSPEC2
  IF (COV1(JNM)<TINY(ZZZ)) THEN
    IF (COV2(JNM)>TINY(ZZZ)) FACT2(JNM)=RHSM2(JNM)/COV2(JNM)
  ELSEIF (COV2(JNM)<TINY(ZZZ)) THEN
    IF (COV1(JNM)>TINY(ZZZ)) FACT1(JNM)=RHSM1(JNM)/COV1(JNM)
  ELSE
    FACT1(JNM)=(COV2(JNM)*RHSM1(JNM)-COV3(JNM)*RHSM2(JNM))/ &
           & (COV2(JNM)*COV1(JNM)-COV3(JNM)*COV3(JNM)) 
    FACT2(JNM)=(COV1(JNM)*RHSM2(JNM)-COV3(JNM)*RHSM1(JNM))/ &
           & (COV2(JNM)*COV1(JNM)-COV3(JNM)*COV3(JNM)) 
  ENDIF
ENDDO
IF (LHOOK) CALL DR_HOOK('REGVORP',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE SIGAM(NFLEV,PP,PT,PSP)
!
!      linearized hydrostatic operator for a set of given vertical geometries
!      beware the geometry is assumed following nflev (ECMWF geometries)
!      beware of the definition of ref T and ps : SITR, SIPR.
!             input : pt(nflev) = T profile
!                     psp = log of surface pressure
!            output : pp(nflev) = linearized mass variable
!                                                      F. Bouttier Mar 97

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV
REAL(KIND=JPRB) :: SIPR,SITR,RD,SIRPRG
REAL(KIND=JPRB) :: ZVAH(0:NFLEV),ZVBH(0:NFLEV)
REAL(KIND=JPRB) :: PP(NFLEV),PT(NFLEV),PSP
REAL(KIND=JPRB) :: ZSPHI(0:NFLEV)
REAL(KIND=JPRB) :: PRESH(0:NFLEV),PRESF(NFLEV)
REAL(KIND=JPRB) :: PDELP(NFLEV),PRDELP(NFLEV),PLNPR(NFLEV),PALPH (NFLEV)
REAL(KIND=JPRB) :: ZTOPPRES
INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ----------------------------------------------------------------
!      1. Define constants (standard T and ps from SUDYN) and levels geometry
!
!     sipr=80000.
!     sitr=270.
IF (LHOOK) CALL DR_HOOK('SIGAM',0,ZHOOK_HANDLE)
SIPR=100000._JPRB
SITR=350._JPRB
RD=0.2870597E+03_JPRB
SIRPRG=RD*SITR
!                       Define the nflev+1 half-levels (like SUFPG printouts)
ZVAH(:)=0._JPRB
ZVBH(:)=0._JPRB
IF (.TRUE.) THEN
  CALL ABOR1('USE A NAMELIST INSTEAD')
ELSEIF(NFLEV==27) THEN
  !CALL DEFLEV27(ZVAH,ZVBH,NFLEV)
ELSEIF(NFLEV==31)THEN
  !CALL DEFLEV31(ZVAH,ZVBH,NFLEV)
ELSEIF(NFLEV==40)THEN
  !CALL DEFLEV40(ZVAH,ZVBH,NFLEV)
ELSEIF(NFLEV==41)THEN
  !CALL DEFLEV41(ZVAH,ZVBH,NFLEV)
ELSEIF(NFLEV==43)THEN
  !CALL DEFLEV43(ZVAH,ZVBH,NFLEV)
ELSE
  CALL ABOR1('VERTICAL SIGAM GEOMETRY NOT IMPLEMENTED.')
ENDIF
!
!       2.  Define pressures of half & full levels in standard atmosphere
!           (excerpts from GPPREH and GPPREF)
!           Define hydrostatics coefficients (excerpt from GPXYB)
!
PRESH(NFLEV)=SIPR
DO JLEV=0,NFLEV-1
  PRESH(JLEV)=ZVAH(JLEV)+ZVBH(JLEV)*PRESH(NFLEV)
ENDDO
!     do jlev=1,nflev
!       presf(jlev)=(presh(jlev-1)+presh(jlev))*.5
!     enddo
ZTOPPRES=0.1_JPRB
PDELP (1)=PRESH(1)-PRESH(0)
PRDELP(1)=1._JPRB/PDELP(1)
PLNPR (1)=LOG(PRESH(1)/ZTOPPRES)
!     palph (1)=alog(2.)
!
! meteo france definition
!
PALPH (1)=1._JPRB
DO JLEV=2,NFLEV
  PDELP (JLEV)=PRESH(JLEV)-PRESH(JLEV-1)
  PRDELP(JLEV)=1._JPRB/PDELP(JLEV)
  PLNPR (JLEV)=LOG(PRESH(JLEV)/PRESH(JLEV-1))
  PALPH (JLEV)=1._JPRB-PRESH(JLEV-1)*PRDELP(JLEV)*PLNPR(JLEV)
ENDDO
!
! meteo france definition of full model levels
!
DO JLEV=1,NFLEV
  PRESF(JLEV)=EXP(-PALPH(JLEV))*PRESH(JLEV)
ENDDO
!
!        3.  Solve hydrostatic balance : compute geopotential and mass
!
ZSPHI(NFLEV)=0._JPRB
DO JLEV=NFLEV,1,-1
  ZSPHI(JLEV-1)=ZSPHI(JLEV)+RD*PT(JLEV)*PLNPR(JLEV)
  PP(JLEV)=ZSPHI(JLEV)+PALPH(JLEV)*RD*PT(JLEV)+PSP*SIRPRG
ENDDO
!
IF (LHOOK) CALL DR_HOOK('SIGAM',1,ZHOOK_HANDLE)
END SUBROUTINE SIGAM

END SUBROUTINE REGVORP
