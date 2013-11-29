SUBROUTINE CALCOV(NFLEV,NSMAX,NSPEC2,NASM0,STPS,SDIV,FACT1,FACT2,LDBAL,LDOZONE, &
 & CDOUTCVT,CDOUTCVU,KSTART,KHOUR,SO3)
!
!     Compute biases
!     Compute covariances as defined by the balance
!     Write them on stat-files
!
!       Author : J. Derber ECMWF Oct 96
!       Cleaned by F. Bouttier, Oct 96
!       E. Holm added ozone, Feb 97
!
!      Input:
!    fact1,fact2  - horizontal balance coeffients (f1,f2)
!    sdiv,stps    - vertical coeff matrix to define balanced div and T,lnPs
!    so3          - ditto for ozone (may not be allocated if not ldozbal)
!    ldbal        - true if a balance is applied
!    ldozone      - to compute Ozone covariances
!    ldozbal      - to process balance on ozone
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE BIASFIELD_MOD, ONLY: BIASVOR, BIASDIV, BIAST, BIASP, BIASQ, BIASO3
USE YOMFESTAT, ONLY : MYPROC, NULOUT, NSPEC2G, MYSETW, MSETW, &
 & GZINK0, NPROC, MYKSTAR, MASTERW, MASTERK, NKMP, RWT, LMODNORM, MYSETC, NCASES, &
 & MYSETK, MPE, NGSETK, NNMAX, MASTERC, GMF, NCMP, NCMP_INMEM, MYCASE, NPRTRK
USE REDUCTION_MOD
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV,NSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN) :: NASM0(0:NSMAX)
INTEGER(KIND=JPIM), INTENT(IN) :: KSTART,KHOUR
!             balance coeffs
REAL(KIND=JPRB),    INTENT(IN) :: STPS(NFLEV+1,2*NFLEV  ,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: SDIV(NFLEV,    NFLEV,  0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN), OPTIONAL :: SO3 (NFLEV,    NFLEV,  0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: FACT1(NSPEC2),FACT2(NSPEC2)
CHARACTER(LEN=*),   INTENT(IN) :: CDOUTCVT, CDOUTCVU
LOGICAL, INTENT(IN) :: LDBAL
LOGICAL, INTENT(IN) :: LDOZONE

!            fields
REAL(KIND=JPRB) :: ZSPVOR(NFLEV,NSPEC2),ZSPQ(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: ZSPP(NFLEV,NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPO3(:,:)
REAL(KIND=JPRB) :: ZSPDIV(NFLEV,NSPEC2),ZSPT(NFLEV,NSPEC2),ZSPSP(NSPEC2)
!            biases
REAL(KIND=JPRB) :: ZBDIVU(NFLEV,NSPEC2),ZBO3U(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: ZBTU(NFLEV,NSPEC2),ZBSPU(NSPEC2)
!             total variances
REAL(KIND=JPRB) :: ZVARV(NFLEV),ZVARQ(NFLEV)
REAL(KIND=JPRB) :: ZVARD(NFLEV),ZVART(NFLEV),ZVARO3(NFLEV)
REAL(KIND=JPRB) :: ZVARDU(NFLEV),ZVARTU(NFLEV),ZVARO3U(NFLEV)
!              balanced/unbalanced internal variables
REAL(KIND=JPRB) :: ZDIVB(NFLEV,NSPEC2),ZO3B(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: ZTB(NFLEV,NSPEC2),ZSPB(NSPEC2)
REAL(KIND=JPRB) :: ZDIVU(NFLEV,NSPEC2),ZO3U(NFLEV,NSPEC2)
REAL(KIND=JPRB) :: ZTU(NFLEV,NSPEC2),ZSPU(NSPEC2)
!             total covariances
REAL(KIND=JPRB) :: ZCV(NFLEV,NFLEV,0:NSMAX),ZCQ(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: ZCD(NFLEV,NFLEV,0:NSMAX),ZCO(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: ZCT(NFLEV+1,NFLEV+1,0:NSMAX)
REAL(KIND=JPRB) :: ZCDU(NFLEV,NFLEV,0:NSMAX),ZCOU(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: ZCTU(NFLEV+1,NFLEV+1,0:NSMAX)
INTEGER(KIND=JPIM) :: IFLP1, INM, JCASE, JIR, JK, JL, JM, JN 
REAL(KIND=JPRB) :: ZMF, ZVARPS, ZVARPSU, ZWT, ZZZ
LOGICAL :: LLOZBAL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sufespecg1.h"
#include "balfestat.h"

#include "abor1.intfb.h"

!    --------------------------------------------------------------

!             1. Compute biases of vor,div,T,sp,q, divu,Tu,spu [o3] [o3u]

IF (LHOOK) CALL DR_HOOK('CALCOV',0,ZHOOK_HANDLE)

LLOZBAL=PRESENT(SO3)
IF (LLOZBAL.AND..NOT.LDOZONE) CALL ABOR1('ERROR CALCOV O3 ARGS')
IF (LDOZONE) ALLOCATE(ZSPO3(NFLEV,NSPEC2))

ZWT=REAL(NCASES,KIND=JPRB)

PRINT*,' calcov : computing biases'
ZBDIVU(:,:)=0._JPRB
ZBO3U(:,:)=0._JPRB
ZBTU(:,:)=0._JPRB
ZBSPU(:)=0._JPRB
LOOPBIAS : DO JCASE=1,NCASES
  PRINT*,'        reading data, case=',jcase
  IF (LDOZONE) THEN
    CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ, &
     & PSPO3=ZSPO3,PSPSP=ZSPSP) 
  ELSE
    CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ, &
     & PSPSP=ZSPSP) 
  ENDIF
  IF (LDBAL) THEN
!         compute biases of unbalanced variables too
    CALL SUBALP(NFLEV,NSMAX,NASM0,NSPEC2,ZSPVOR,FACT1,FACT2,ZSPP)
    IF (LLOZBAL) THEN
      CALL BALFESTAT(NFLEV,NSMAX,NASM0,NSPEC2,ZSPP,ZSPDIV,ZDIVB,ZTB,ZSPB,SDIV,STPS,SO3,ZO3B)
    ELSE
      CALL BALFESTAT(NFLEV,NSMAX,NASM0,NSPEC2,ZSPP,ZSPDIV,ZDIVB,ZTB,ZSPB,SDIV,STPS)
    ENDIF
    ZBDIVU(:,:)=ZBDIVU(:,:)+(ZSPDIV(:,:)-ZDIVB(:,:))/ZWT
    ZBTU  (:,:)=ZBTU  (:,:)+(ZSPT  (:,:)-ZTB  (:,:))/ZWT
    ZBSPU (:)  =ZBSPU (:)  +(ZSPSP (:)  -ZSPB (:))/ZWT
    IF (LLOZBAL) ZBO3U(:,:)=ZBO3U(:,:)+(ZSPO3(:,:)-ZO3B(:,:))/ZWT
  ENDIF
ENDDO LOOPBIAS

!            2. Read unbiased increments of vor,divu,Tu,psu,q [o3] [o3u]
!
PRINT*,' calcov : computing all vertical covariance matrices'
ZCV(:,:,:)=0._JPRB
ZCQ(:,:,:)=0._JPRB
ZCO(:,:,:)=0._JPRB
ZCD(:,:,:)=0._JPRB
ZCT(:,:,:)=0._JPRB
ZCDU(:,:,:)=0._JPRB
ZCTU(:,:,:)=0._JPRB
ZCOU(:,:,:)=0._JPRB

LOOPCOV : DO JCASE=1,NCASES
  PRINT*,'               reading data, case=',jcase
  IF (LDOZONE) THEN
    CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ, &
     & PSPO3=ZSPO3,PSPSP=ZSPSP) 
  ELSE
    CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ, &
     & PSPSP=ZSPSP) 
  ENDIF
  IF (LDBAL) THEN
    CALL SUBALP(NFLEV,NSMAX,NASM0,NSPEC2,ZSPVOR,FACT1,FACT2,ZSPP)
    IF (LLOZBAL) THEN
      CALL BALFESTAT(NFLEV,NSMAX,NASM0,NSPEC2,ZSPP,ZSPDIV,ZDIVB,ZTB,ZSPB,SDIV,STPS,SO3,ZO3B)
    ELSE
      CALL BALFESTAT(NFLEV,NSMAX,NASM0,NSPEC2,ZSPP,ZSPDIV,ZDIVB,ZTB,ZSPB,SDIV,STPS)
    ENDIF
!              Notice how the balance is done on biased vectors
!              (It has been calibrated on biased data to yield unbiased data)
    ZDIVU(:,:)=ZSPDIV(:,:)-ZBDIVU(:,:)-ZDIVB(:,:)
    ZTU(:,:)  =ZSPT(:,:)-ZBTU(:,:)-ZTB(:,:)
    ZSPU(:)   =ZSPSP(:)-ZBSPU(:)-ZSPB(:)
    IF (LLOZBAL) THEN
      ZO3U(:,:)=ZSPO3(:,:)-ZBO3U(:,:)-ZO3B(:,:)
    ENDIF
  ENDIF
  ZSPVOR(:,:)=ZSPVOR(:,:)-BIASVOR(:,:)
  ZSPDIV(:,:)=ZSPDIV(:,:)-BIASDIV(:,:)
  ZSPT(:,:)  =ZSPT(:,:)  -BIAST(:,:)
  ZSPQ(:,:)  =ZSPQ(:,:)  -BIASQ(:,:)
  ZSPSP(:)   =ZSPSP(:)   -BIASP(:)
  IF (LDOZONE) ZSPO3(:,:)=ZSPO3(:,:)-BIASO3(:,:)

!              3. Compute covariances of div,T,Pb,vor,divb,[o3] [o3b]
!
  PRINT*,'               summing covariances'
  LOOPN : DO JN=0,NSMAX

    DO JM=0,JN
      DO JIR=0,MIN(1,JM)
        INM=NASM0(JM)+(JN-JM)*2+JIR
        ZMF=GMF(INM)
!               --- Covariances of total variables ---
        DO JL=1,NFLEV
          DO JK=1,JL
            ZCV(JK,JL,JN)=ZCV(JK,JL,JN)+ZMF*ZSPVOR(JL,INM)*ZSPVOR(JK,INM)
            ZCQ(JK,JL,JN)=ZCQ(JK,JL,JN)+ZMF*ZSPQ(JL,INM)*ZSPQ(JK,INM)
            ZCD(JK,JL,JN)=ZCD(JK,JL,JN)+ZMF*ZSPDIV(JL,INM)*ZSPDIV(JK,INM)
            ZCT(JK,JL,JN)=ZCT(JK,JL,JN)+ZMF*ZSPT(JL,INM)*ZSPT(JK,INM)
            IF (LDOZONE) THEN
              ZCO(JK,JL,JN)=ZCO(JK,JL,JN)+ZMF*ZSPO3(JL,INM)*ZSPO3(JK,INM) 
            ENDIF
          ENDDO
          ZCT(JL,NFLEV+1,JN)=ZCT(JL,NFLEV+1,JN)+ZMF*ZSPSP(INM)*ZSPT(JL,INM) 
        ENDDO
        ZCT(NFLEV+1,NFLEV+1,JN)=ZCT(NFLEV+1,NFLEV+1,JN)+ZMF*ZSPSP(INM)*ZSPSP(INM) 
!       --- Covariances of unbalanced variables ---
        IF (LDBAL) THEN
          DO JL=1,NFLEV
            DO JK=1,JL
              ZCDU(JK,JL,JN)=ZCDU(JK,JL,JN)+ZMF*ZDIVU(JL,INM)*ZDIVU(JK,INM)
              ZCTU(JK,JL,JN)=ZCTU(JK,JL,JN)+ZMF*ZTU(JL,INM)*ZTU(JK,INM)
              IF (LLOZBAL) THEN
                ZCOU(JK,JL,JN)=ZCOU(JK,JL,JN)+ZMF*ZO3U(JL,INM)*ZO3U(JK,INM) 
              ENDIF
            ENDDO
            ZCTU(JL,NFLEV+1,JN)=ZCTU(JL,NFLEV+1,JN)+ZMF*ZSPU(INM)*ZTU(JL,INM) 
          ENDDO
          ZCTU(NFLEV+1,NFLEV+1,JN)=ZCTU(NFLEV+1,NFLEV+1,JN)+ZMF*ZSPU(INM)*ZSPU(INM) 
        ENDIF
      ENDDO
    ENDDO
  ENDDO LOOPN

ENDDO LOOPCOV

!                      3.5 Symmetrize covariances
DO JL=1,NFLEV-1
  DO JK=JL+1,NFLEV
    ZCV(JK,JL,:)=ZCV(JL,JK,:)
    ZCQ(JK,JL,:)=ZCQ(JL,JK,:)
    ZCO(JK,JL,:)=ZCO(JL,JK,:)
    ZCD(JK,JL,:)=ZCD(JL,JK,:)
    ZCT(JK,JL,:)=ZCT(JL,JK,:)
    ZCDU(JK,JL,:)=ZCDU(JL,JK,:)
    ZCTU(JK,JL,:)=ZCTU(JL,JK,:)
    ZCOU(JK,JL,:)=ZCOU(JL,JK,:)
  ENDDO
ENDDO
DO JL=1,NFLEV
  ZCT(NFLEV+1,JL,:)=ZCT(JL,NFLEV+1,:)
  ZCTU(NFLEV+1,JL,:)=ZCTU(JL,NFLEV+1,:)
ENDDO
!
!                     3.6 filter covariances (total and unbalanced)
IFLP1=NFLEV+1
CALL FILCOV(ZCV,NSMAX,NFLEV)
CALL FILCOV(ZCQ,NSMAX,NFLEV)
CALL FILCOV(ZCD,NSMAX,NFLEV)
CALL FILCOV(ZCT,NSMAX,IFLP1)
!
CALL FILCOV(ZCDU,NSMAX,NFLEV)
CALL FILCOV(ZCTU,NSMAX,IFLP1)
!
!           4. Diagnostic of NMC variances and balance performance
!
ZVARO3(:)=0.
ZVARO3U(:)=0.
DO JL=1,NFLEV
  ZVARV(JL)=SUM(ZCV(JL,JL,0:NSMAX))
  ZVARQ(JL)=SUM(ZCQ(JL,JL,0:NSMAX))
  ZVARD(JL)=SUM(ZCD(JL,JL,0:NSMAX))
  ZVART(JL)=SUM(ZCT(JL,JL,0:NSMAX))
  ZVARDU(JL)=SUM(ZCDU(JL,JL,0:NSMAX))
  ZVARTU(JL)=SUM(ZCTU(JL,JL,0:NSMAX))
  IF (LDOZONE) ZVARO3(JL)=SUM(ZCO(JL,JL,0:NSMAX))
  IF (LLOZBAL) ZVARO3U(JL)=SUM(ZCOU(JL,JL,0:NSMAX))
ENDDO
ZVARPS=SUM(ZCT(NFLEV+1,NFLEV+1,0:NSMAX))*1000000.
ZVARPSU=SUM(ZCTU(NFLEV+1,NFLEV+1,0:NSMAX))*1000000.
PRINT*,'total std dev : vor,q=', &
              & SQRT(SUM(ZVARV(:))),SQRT(SUM(ZVARQ(:))) 
PRINT*,'total std dev : O3=',sqrt(sum(zvaro3(:)))
PRINT*,'total std dev : div,T,ps=', &
              & SQRT(SUM(ZVARD(:))),SQRT(SUM(ZVART(:))),SQRT(ZVARPS) 
PRINT*,'global std dev : divu,Tu,psu=', &
              & SQRT(SUM(ZVARDU(:))),SQRT(SUM(ZVARTU(:))),SQRT(ZVARPSU) 
PRINT*,'gloal std dev : O3u=',sqrt(sum(zvaro3u(:)))
PRINT*,'total unexplained var ratio div=', &
              & SUM(ZVARDU(:))/(SUM(ZVARD(:)+TINY(ZZZ))) 
PRINT*,'total unexplained var ratio   T=', &
              & SUM(ZVARTU(:))/(SUM(ZVART(:)+TINY(ZZZ))) 
PRINT*,'total unexplained var ratio  ps=', &
              & ZVARPSU/(ZVARPS+TINY(ZZZ)) 
PRINT*,'total unexplained var ratio  O3=', &
              & SUM(ZVARO3U(:))/(SUM(ZVARO3(:)+TINY(ZZZ))) 
PRINT*,' total variance profiles :'
PRINT*,'       Vor          Q          Div          Divu  '// &
            & '    T          TU         O3       O3U' 
DO JL=1,NFLEV
  PRINT '(i3.3,8(1x,g10.4))',jl,zvarv(jl),zvarq(jl),zvard(jl), &
              & ZVARDU(JL),ZVART(JL),ZVARTU(JL),ZVARO3(JL),ZVARO3U(JL) 
ENDDO
PRINT*,' vertical distribution of unexplained var ratio :'
PRINT*,'   Divu/Div        Tu/T        O3u/O3'
DO JL=1,NFLEV
  PRINT '(i3.3,3(1x,g11.4))',jl,zvardu(jl)/(zvard(jl)+tiny(zzz)), &
                                  & ZVARTU(JL)/(ZVART(JL)+TINY(ZZZ)), &
                                  & ZVARO3U(JL)/(ZVARO3(JL)+TINY(ZZZ)) 
ENDDO
!
!           5. Write out covariance files
!
CALL WGSACOV(ZCV,ZCD,ZCT,ZCQ,ZCO, &
       & NFLEV,NSMAX,CDOUTCVT,'NONSEP93',LDOZONE,KSTART,KHOUR) 
IF (LDBAL) THEN
  IF (LLOZBAL) THEN
    CALL WGSACOV(ZCV,ZCDU,ZCTU,ZCQ,ZCOU, &
           & NFLEV,NSMAX,CDOUTCVU,'STABAL96',LDOZONE,KSTART,KHOUR) 
  ELSE
    CALL WGSACOV(ZCV,ZCDU,ZCTU,ZCQ,ZCO, &
           & NFLEV,NSMAX,CDOUTCVU,'STABAL96',LDOZONE,KSTART,KHOUR) 
  ENDIF
ENDIF
!
IF (LHOOK) CALL DR_HOOK('CALCOV',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE FILCOV(PTAB,NSMAX,KLEV)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NSMAX,KLEV
REAL(KIND=JPRB) :: PTAB(KLEV,KLEV,0:NSMAX)
REAL(KIND=JPRB) :: ZTAB(KLEV,KLEV,0:NSMAX)
INTEGER(KIND=JPIM) :: JL1, JL2, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FILCOV',0,ZHOOK_HANDLE)
PRINT*,'filter noise'
DO JN=0,NSMAX
DO JL2=1,KLEV
DO JL1=1,KLEV
  ZTAB(JL1,JL2,JN)=PTAB(JL1,JL2,MAX(0,JN-3))/64.+ &
                        & PTAB(JL1,JL2,MAX(0,JN-2))*6./64.+ &
                        & PTAB(JL1,JL2,MAX(0,JN-1))*15./64.+ &
                        & PTAB(JL1,JL2,JN)*20./64.+ &
                        & PTAB(JL1,JL2,MIN(NSMAX,JN+1))*15./64.+ &
                        & PTAB(JL1,JL2,MIN(NSMAX,JN+2))*6./64.+ &
                        & PTAB(JL1,JL2,MIN(NSMAX,JN+3))/64. 
ENDDO
ENDDO
ENDDO
!
DO JN=0,NSMAX
DO JL2=1,KLEV
DO JL1=1,KLEV
  PTAB(JL1,JL2,JN)=ZTAB(JL1,JL2,JN)
ENDDO
ENDDO
ENDDO
!
IF (LHOOK) CALL DR_HOOK('FILCOV',1,ZHOOK_HANDLE)

END SUBROUTINE FILCOV

END SUBROUTINE CALCOV
