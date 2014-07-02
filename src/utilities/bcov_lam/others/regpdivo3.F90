SUBROUTINE REGPDIVO3(NFLEV,NSMAX,NSPEC2,NASM0,LDO3,PMAT,FACT1,FACT2)

!     Estimate empirical vertical balance matrix pmat (or so3)
!     by a linear regression between balanced mass Pb and div (or o3)
!       Convert  Pb = [A].vor
!       Calibrate reglin div = [B].Pb    (or o3=[B].Pb )
!             with [B]=[cov(Pb,Pb)]^-1 . [cov(div,Pb)]     (or o3)
!             and [B] restricted to be a vertical nflev x nflev matrix for
!             each n : div(n,m) = [B(n)].Pb(n,m)     ( or o3(n,m)  )

!     Author : J. Derber ECMWF Oct 96
!      Oct 96 F. Bouttier : cleaning
!      May 97 F. Bouttier : added o3

!   Input :
!     fact1  - horizontal balance coeffiences (Beta 1)
!     fact2  - horizontal balance coeffiences (Beta 2)
!     ldo3 : if this is true the regression is on o3 instead of div
!   Output :
!     pmat   - vertical coefficient matrix for creating balanced Div (or o3)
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
LOGICAL,            INTENT(IN)  :: LDO3
REAL(KIND=JPRB),    INTENT(IN)  :: FACT1(NSPEC2),FACT2(NSPEC2)
REAL(KIND=JPRB),    INTENT(OUT) :: PMAT(NFLEV,NFLEV,0:NSMAX)

REAL(KIND=JPRB) :: SPVOR(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: SPP(NFLEV,NSPEC2),SPBUF(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: COVPP(NFLEV,NFLEV,0:NSMAX),RHS(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: ZMFMC, ZS
INTEGER(KIND=JPIM) :: ILEV, INFO, INM, IRI, JCASE, JLEV, JM, JN, JL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sufespecg1.h"
#include "abor1.intfb.h"

!    --------------------------------------------------------------

!         1. Compute (Pb,Pb) and (Pb,div) covariances

IF (LHOOK) CALL DR_HOOK('REGPDIVO3',0,ZHOOK_HANDLE)

IF (LDO3) THEN
  PRINT*,' regpdivo3 : (O3 mode) COMPUTING (PB,PB) AND (PB,O3) COVARIANCES'
ELSE
  PRINT*,' regpdivo3 : (div mode) COMPUTING (PB,PB) AND (PB,DIV) COVARIANCES'
ENDIF

PMAT(:,:,:)=0._JPRB
RHS(:,:,:)=0._JPRB
COVPP(:,:,:)=0._JPRB

LOOPCASE : DO JCASE=1,NCASES
  PRINT*,'            reading data, case=',jcase
  IF (LDO3) THEN
    CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=SPVOR,PSPO3=SPBUF)
  ELSE
    CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=SPVOR,PSPDIV=SPBUF)
  ENDIF
!      Generate balanced mass (only) from vorticity
  CALL SUBALP(NFLEV,NSMAX,NASM0,NSPEC2,SPVOR,FACT1,FACT2,SPP)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JM,IRI,INM,ZMFMC,JLEV,ILEV)
  DO JN=0,NSMAX
    DO JM=0,JN
      DO IRI=0,MIN(1,JM)
        INM=NASM0(JM)+(JN-JM)*2+IRI
        ZMFMC=GMF(INM)
        DO JLEV=1,NFLEV
          DO ILEV=1,NFLEV
            COVPP(ILEV,JLEV,JN)=COVPP(ILEV,JLEV,JN)+ZMFMC*SPP(ILEV,INM)*SPP(JLEV,INM)
            RHS(ILEV,JLEV,JN)=RHS(ILEV,JLEV,JN)+ZMFMC*SPP(ILEV,INM)*SPBUF(JLEV,INM)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDDO LOOPCASE

!         2. Empirical correction for ill-defined cov matrices

IF (NCASES < NFLEV) THEN
  PRINT*,' regpdiv : correcting ',nflev/ncases+1,' ill-defined matrixes'
  DO JN=1,NFLEV/NCASES+1
    ZS=0._JPRB
    DO JL=1,NFLEV
      ZS=ZS+COVPP(JL,JL,JN)/REAL(NFLEV,KIND=JPRB)
    ENDDO
!          this formula goes to zero as ncases approaches nflev
    ZS=ZS*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10._JPRB
    DO JL=1,NFLEV
      COVPP(JL,JL,JN)=COVPP(JL,JL,JN)+ZS
    ENDDO
  ENDDO
ENDIF

!        3. Solve linear regression problem div=f(Pb)  (or o3)

DO JN=1,NSMAX
  CALL DPOSV('U',NFLEV,NFLEV,COVPP(1,1,JN),NFLEV,RHS(1,1,JN),NFLEV,INFO)
  IF (INFO /= 0) THEN
    PRINT*,' DPOSV solver error :'
    IF (INFO < 0) PRINT*,'    illegal value for arg no.',info
    IF (INFO > 0) PRINT*,'    non posdef minor matrix no.',info
    CALL ABOR1(' REGPDIVO3 FAILED ON DPOSV SOLVER')
  ENDIF
  DO ILEV=1,NFLEV
    DO JLEV=1,NFLEV
      PMAT(ILEV,JLEV,JN)=RHS(JLEV,ILEV,JN)
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('REGPDIVO3',1,ZHOOK_HANDLE)

END SUBROUTINE REGPDIVO3
