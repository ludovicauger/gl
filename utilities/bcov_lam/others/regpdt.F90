SUBROUTINE REGPDT(NFLEV,NSMAX,NSPEC2,NASM0,STPS,SDIV,FACT1,FACT2)

!       Estimate empirical vertical balance matrix stps by a linear
!     regression between (balanced mass, unbalanced div) and (T,ps):
!       Convert  divu = div - [B].Pb
!       Calibrate reglin (T,ps) = [C|D] [ Pb   ]
!                                       [ divu ]
!             with the usual reglin formula and C and D restricted to be
!             vertical nflev+1 x nflev matrices for each n :
!                      (T,ps)(n,m) = [C(n)].Pb(n,m) + [D(n)].divu(n,m)
!     Actually STPS is the set of block matrices [C|D], (nflev+1) x (2*nflev)

!     Author : J. Derber ECMWF Oct 96
!      Cleaned by F. Bouttier, Oct 96

!   Input :
!     fact1  - horizontal balance coeffiences (Beta 1)
!     fact2  - horizontal balance coeffiences (Beta 2)
!     sdiv   - vertical coefficient matrix for creating balanced Div
!   Output :
!     stps   - vertical coefficient matrix for creating balanced T,LnPs
!    ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFESTAT, ONLY : MYPROC, NULOUT, RPI, NCASES_INMEM, NSPEC2G, MYSETW, MSETW, &
 & GZINK1, NPROC, MYKSTAR, MASTERW, MASTERK, NKMP, GMF, MYSETC, NCASES, MYCASE, &
 & MYSETK, MPE, NGSETK, NESM0, NCPL4M, NNMAX, MASTERC, RKSTAR, RUBKSTAR, RLBKSTAR, &
 & NCMP, NCMP_INMEM, LMODDIV, RWT, LMODNORM, LBWRFIX, NPRTRK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV,NSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN)  :: NASM0(0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: SDIV(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(OUT) :: STPS(NFLEV+1,2*NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: FACT1(NSPEC2),FACT2(NSPEC2)

INTEGER(KIND=JPIM) :: INFO, JN, JM, JL, JCASE, J2, J1, IRI, INM
REAL(KIND=JPRB) :: SPVOR(NFLEV,NSPEC2),SPT (NFLEV,NSPEC2),SPDIV(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: SPSP(NSPEC2)
REAL(KIND=JPRB) :: SPP(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: COVPD(2*NFLEV,2*NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: RHS(2*NFLEV,NFLEV+1,0:NSMAX)
REAL(KIND=JPRB) :: ZXPD(2*NFLEV)
REAL(KIND=JPRB) :: ZSP,ZSD, ZMF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sufespecg1.h"
#include "abor1.intfb.h"

!    --------------------------------------------------------------

!         1. Compute (Pb|divu,Pb|divu) and (Tps,PB|divu) covariances

IF (LHOOK) CALL DR_HOOK('REGPDT',0,ZHOOK_HANDLE)
PRINT*,' regpdt : computing (P|div,T|ps) covariances'
COVPD(:,:,:)=0._JPRB
RHS(:,:,:)=0._JPRB
!    SS: initialize stps
STPS(:,:,:)=0._JPRB
!    SS
LOOPCASE : DO JCASE=1,NCASES
  PRINT*,'           reading data, case=',jcase
  CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT, &
   & PSPSP=SPSP)
!      Generate balanced mass (only) from vorticity
  CALL SUBALP(NFLEV,NSMAX,NASM0,NSPEC2,SPVOR,FACT1,FACT2,SPP)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JM,IRI,INM,ZMF,ZXPD,J2,J1)
  DO JN=0,NSMAX
    DO JM=0,JN
      DO IRI=0,MIN(1,JM)
        INM=NASM0(JM)+(JN-JM)*2+IRI
        ZMF=GMF(INM)
!       Build vector of (Pb,divu)
        ZXPD(1:NFLEV)=SPP(:,INM)
        ZXPD(NFLEV+1:2*NFLEV)=SPDIV(:,INM)-MATMUL(SDIV(:,:,JN),SPP(:,INM))
!       Covariances of (Pb,divu)
        DO J2=1,2*NFLEV
          DO J1=1,2*NFLEV
            COVPD(J1,J2,JN)=COVPD(J1,J2,JN)+ZMF*ZXPD(J1)*ZXPD(J2)
          ENDDO
        ENDDO
!       Covariances of (Pb|divu,T|ps)
        DO J2=1,NFLEV
          DO J1=1,2*NFLEV
            RHS(J1,J2,JN)=RHS(J1,J2,JN)+ZMF*ZXPD(J1)*SPT(J2,INM)
          ENDDO
        ENDDO
        DO J1=1,2*NFLEV
          RHS(J1,NFLEV+1,JN)=RHS(J1,NFLEV+1,JN)+ZMF*ZXPD(J1)*SPSP(INM)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDDO LOOPCASE

!           2. Empirical correction for ill-defined cov matrices

IF(NCASES<NFLEV)THEN
  PRINT*,' regpdt : correcting ',nflev/ncases+1,' ill-defined matrixes'
  DO JN=1,NFLEV/NCASES+1
    ZSP=0._JPRB
    ZSD=0._JPRB
    DO JL=1,NFLEV
      ZSP=ZSP+COVPD(JL,JL,JN)/REAL(NFLEV,KIND=JPRB)
      ZSD=ZSD+COVPD(NFLEV+JL,NFLEV+JL,JN)/REAL(NFLEV,KIND=JPRB)
    ENDDO
!          this formula goes to zero as ncases approaches nflev
    ZSP=ZSP*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10._JPRB
    ZSD=ZSD*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10._JPRB
    DO JL=1,NFLEV
      COVPD(JL,JL,JN)=COVPD(JL,JL,JN)+ZSP
      COVPD(NFLEV+JL,NFLEV+JL,JN)=COVPD(NFLEV+JL,NFLEV+JL,JN)+ZSD
    ENDDO
  ENDDO
ENDIF

!          3. Solve linear regression problem (T,ps)=f(Pb,divu)

PRINT*,' regpdt: solving n-block (P,div)->T,ps linear regression'
DO JN=1,NSMAX
  CALL DPOSV('U',2*NFLEV,NFLEV+1,COVPD(1,1,JN),2*NFLEV,RHS(1,1,JN),2*NFLEV,INFO)
  IF(INFO/=0)THEN
    PRINT*,' DPOSV solver error :'
    if (info<0) PRINT*,'    illegal value for arg no.',info
    if (info>0) PRINT*,'    non posdef minor matrix no.',info
    PRINT*,'  at jn=',jn
    CALL ABOR1(' REGPDT FAILED ON DPOSV SOLVER')
  ENDIF
  STPS(:,:,JN)=TRANSPOSE(RHS(:,:,JN))
ENDDO
IF (LHOOK) CALL DR_HOOK('REGPDT',1,ZHOOK_HANDLE)

END SUBROUTINE REGPDT
