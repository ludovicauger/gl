SUBROUTINE ECALCOV(NFLEV,NSMAX,NMSMAX,NSPEC2,KMVALUE,KNVALUE,PDJKSTAR, &
 & STPS,SQ,SDIV,FACT1,LDBAL,ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,NDGL,NDLON, &
 & NDGUX,NDLUX,CDOUTCVT,CDOUTCVU,PPL,KLOGMAX,KSTART,KHOUR)

!     #########################################################

!     Compute biases
!     Compute covariances as defined by the balance
!     Write them on stat-files

!       Author : J. Derber ECMWF Oct 96
!       Cleaned by F. Bouttier, Oct 96
!       L. Berre adapted to bi-Fourier ALADIN and added humidity, Mar 98
!       May 11 T. Montmerle and L. Berre: some cleaning, use of pre-computed biaises
!     A. Satouri & R. El Khatib 18-Oct-2016 Support for FA
!     Y. Michel    27-July-2017 : Support for NETCDF output

!      Input:
!    fact1        - horizontal balance coeffient (f1)
!    sq           - vertical coeff matrix to define balanced q
!    sdiv,stps    - vertical coeff matrix to define balanced div and T,l
!    ldbal        - true if a balance is applied
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE BIASFIELD_MOD, ONLY: SPVOR, SPDIV, SPT, SPQ, SPSP

USE YOMFESTAT, ONLY : MYPROC, NULOUT, RPI, NSPEC2G, MYSETW, MSETW, LBIASCOR, &
 & GZINK0, NPROC, MYKSTAR, MASTERW, MASTERK, NKMP, RWT, LMODNORM, MYSETC, NCASES, &
 & MYSETK, MPE, NGSETK, NCPL4M, NNMAX, MASTERC, GMF, RKSTAR, RUBKSTAR, RLBKSTAR, &
 & NCMP, NCMP_INMEM, MYCASE, NPRTRK, LSPNORMS, LNETCDF_IO
USE REDUCTION_MOD
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV, NSMAX, NMSMAX, NSPEC2
INTEGER(KIND=JPIM), INTENT(IN) :: KMVALUE(NSPEC2), KNVALUE(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN) :: PDJKSTAR
!             balance coeffs
REAL(KIND=JPRB),    INTENT(IN) :: STPS(NFLEV+1,2*NFLEV  ,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: SQ(  NFLEV  ,3*NFLEV+1,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: SDIV(NFLEV,    NFLEV,  0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: FACT1(NSPEC2)
LOGICAL,            INTENT(IN) :: LDBAL
REAL(KIND=JPRB),    INTENT(IN) :: ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0
INTEGER(KIND=JPIM), INTENT(IN) :: NDGL,NDLON,NDGUX,NDLUX
CHARACTER(LEN=*),   INTENT(IN) :: CDOUTCVT,CDOUTCVU
REAL(KIND=JPRB),    INTENT(IN) :: PPL
INTEGER(KIND=JPIM), INTENT(IN) :: KLOGMAX
INTEGER(KIND=JPIM), INTENT(IN) :: KSTART,KHOUR

!            fields
REAL(KIND=JPRB), POINTER :: ZSPVOR(:,:)
REAL(KIND=JPRB), POINTER :: ZSPQ  (:,:)
REAL(KIND=JPRB), POINTER :: ZSPDIV(:,:)
REAL(KIND=JPRB), POINTER :: ZSPT  (:,:)
REAL(KIND=JPRB), POINTER :: ZSPSP(:)
!             total variances
REAL(KIND=JPRB) :: ZVARV(NFLEV)
REAL(KIND=JPRB) :: ZVARQ(NFLEV)
REAL(KIND=JPRB) :: ZVARD(NFLEV)
REAL(KIND=JPRB) :: ZVART(NFLEV)
REAL(KIND=JPRB) :: ZVARQU(NFLEV)
REAL(KIND=JPRB) :: ZVARDU(NFLEV)
REAL(KIND=JPRB) :: ZVARTU(NFLEV)
!              balanced/unbalanced internal variables
REAL(KIND=JPRB) :: ZDIVB(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZQB(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZQBPB(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZQBDIVU(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZQBTPSU(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZTB(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZTBPB(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZTBDIVU(NFLEV,0:NNMAX)
REAL(KIND=JPRB) :: ZSPB(0:NNMAX)
REAL(KIND=JPRB) :: ZSPBPB(0:NNMAX)
REAL(KIND=JPRB) :: ZSPBDIVU(0:NNMAX)
REAL(KIND=JPRB) :: ZQU(NFLEV)
REAL(KIND=JPRB) :: ZDIVU(NFLEV)
REAL(KIND=JPRB) :: ZTU(NFLEV)
REAL(KIND=JPRB) :: ZSPU

! per-k* contributions to jkstar-covariances
REAL(KIND=JPRB), ALLOCATABLE :: ZCV(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCQ(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCD(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCQBPB(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCQBDIVU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCQBTPSU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCQU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCDU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCTBPB(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCTBDIVU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCTU(:,:,:)

! total jkstar-covariances that are finally isotropically integrated
REAL(KIND=JPRB), ALLOCATABLE :: SCV(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQ(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCD(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQBPB(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQBDIVU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQBTPSU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCDU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCTBPB(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCTBDIVU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCTU(:,:,:)

! per-file per-k* total jkstar-covariances that are finally isotropically integrated
REAL(KIND=JPRB), ALLOCATABLE :: SCV1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQ1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCD1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQBPB1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQBDIVU1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQBTPSU1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCQU1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCDU1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCT1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCTBPB1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCTBDIVU1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SCTU1(:,:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: RATIOLOGQBPB(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RATIOLOGQBDIVU(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RATIOLOGQBTPSU(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RATIOLOGTBPB(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RATIOLOGTBDIVU(:,:)
! Total wave number
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-pdjkstar,
! multiplied by 4 ; the "representativeness" of each (jm,in) couple of t
! quarter of ellipse relative to the whole ellipse is taken into account
! *1 for (0,0), *2 for (*,0) and (0,*), *4 for (*,*),
! where * is any positive number different from 0.
INTEGER(KIND=JPIM) :: IK,IN,JS,JCASE,JJ,JK,JKSTAR,JL,JLOG,IM,JN,ILEVP1
INTEGER(KIND=JPIM) :: JSETW, JROC, JI, IST, IEND, ICOUNT
INTEGER(KIND=JPIM) :: JKLOC, JSETK, IDEST, ISRC
REAL(KIND=JPRB) :: ZFACT,ZK,ZVARPS,ZVARPSU,ZZZ, ZMFMC, ZKSTAR, ZDUM(2)
INTEGER(KIND=JPIM) :: IREQ(12), IPTRM, JM

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTER
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERK
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERC

#include "sufespec.h"
#include "unbiaspec.h"
#include "gathkspec.h"
#include "ebalfestat.h"
#include "fespnorms.h"

!-----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECALCOV',0,ZHOOK_HANDLE)

IF (MYPROC == 1) WRITE(NULOUT,*) '===> ECALCOV:  dkstar=',PDJKSTAR

IF (MYPROC == 1) WRITE(NULOUT,*) 'ecalcov : computing all vertical covariance matrices'

ILEVP1=NFLEV+1

IF (MYSETW == MASTERW) THEN
  ALLOCATE(SCV1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCQ1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCD1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCQBPB1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCQBDIVU1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCQBTPSU1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCQU1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCDU1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(SCT1(NFLEV+1,NFLEV+1,NKMP,NCMP))
  ALLOCATE(SCTBPB1(NFLEV+1,NFLEV+1,NKMP,NCMP))
  ALLOCATE(SCTBDIVU1(NFLEV+1,NFLEV+1,NKMP,NCMP))
  ALLOCATE(SCTU1(NFLEV+1,NFLEV+1,NKMP,NCMP))
  IF (MYSETC == MASTERC) THEN
    ALLOCATE(SCV(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCQ(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCD(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCQBPB(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCQBDIVU(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCQBTPSU(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCQU(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCDU(NFLEV,NFLEV,NKMP))
    ALLOCATE(SCT(NFLEV+1,NFLEV+1,NKMP))
    ALLOCATE(SCTBPB(NFLEV+1,NFLEV+1,NKMP))
    ALLOCATE(SCTBDIVU(NFLEV+1,NFLEV+1,NKMP))
    ALLOCATE(SCTU(NFLEV+1,NFLEV+1,NKMP))
  ENDIF
ENDIF

LOOPCOV : DO JCASE=1,NCMP

!            2. Read unbiased increments of vor,div,T,ps,q
!            and deduce unbiased increments of vor,qu,divu,Tu,psu

  IF (MYSETW == MASTERW .AND. MYSETK == MASTERK) THEN
    WRITE(NULOUT,*) 'ecalcov: reading data, case=',MYCASE(JCASE), ' by C-task ', MYSETC
  ENDIF

  IF (NPRTRK == 1 .AND. JCASE <= NCMP_INMEM) THEN
    ZSPVOR => SPVOR(:,:,JCASE)
    ZSPDIV => SPDIV(:,:,JCASE)
    ZSPT   => SPT  (:,:,JCASE)
    ZSPQ   => SPQ  (:,:,JCASE)
    ZSPSP  => SPSP (:,JCASE)
  ELSE
    IF ((NPRTRK > 1 .AND. JCASE == 1) .OR. JCASE == NCMP_INMEM+1 ) THEN
      ALLOCATE(ZSPVOR(NFLEV,NSPEC2))
      ALLOCATE(ZSPDIV(NFLEV,NSPEC2))
      ALLOCATE(ZSPT  (NFLEV,NSPEC2))
      ALLOCATE(ZSPQ  (NFLEV,NSPEC2))
      ALLOCATE(ZSPSP (NSPEC2))
    ENDIF
    IF (JCASE <= NCMP_INMEM) THEN
      CALL GATHKSPEC(NFLEV,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT, &
       & PSPQ=ZSPQ,PSPSP=ZSPSP) 
    ELSE
      CALL SUFESPEC(NFLEV,NSMAX,NSPEC2,MYCASE(JCASE),PSPVOR=ZSPVOR, &
       & PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ,PSPSP=ZSPSP) 
      IF (LSPNORMS) THEN
        CALL FESPNORMS(NFLEV,NSPEC2,JCASE,PSPVOR=ZSPVOR, &
         & PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ,PSPSP=ZSPSP,LDSCATTER=.FALSE.)
      ENDIF
      IF (LBIASCOR) THEN
        CALL UNBIASPEC(NFLEV,NSPEC2,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT, &
         & PSPQ=ZSPQ,PSPSP=ZSPSP) 
      ENDIF
    ENDIF
  ENDIF

  IF (MYSETW == MASTERW) THEN
         SCV1(:,:,:,JCASE)=0.0_JPRB
         SCQ1(:,:,:,JCASE)=0.0_JPRB
         SCD1(:,:,:,JCASE)=0.0_JPRB
      SCQBPB1(:,:,:,JCASE)=0.0_JPRB
    SCQBDIVU1(:,:,:,JCASE)=0.0_JPRB
    SCQBTPSU1(:,:,:,JCASE)=0.0_JPRB
        SCQU1(:,:,:,JCASE)=0.0_JPRB
        SCDU1(:,:,:,JCASE)=0.0_JPRB
         SCT1(:,:,:,JCASE)=0.0_JPRB
      SCTBPB1(:,:,:,JCASE)=0.0_JPRB
    SCTBDIVU1(:,:,:,JCASE)=0.0_JPRB
        SCTU1(:,:,:,JCASE)=0.0_JPRB
  ENDIF

!              3. Compute jkstar-covariances of
!                 q,div,T,Pb,vor,divb,qb
! Calculating the mean value of each jkstar-covariance
! in the interval jkstar+/-pdjkstar;
! and the weights to be given to the different couples (in,jm) when
! calculating the global variance ; the zink array must take these
! weights into account too)

  IF (MYPROC == 1) WRITE(NULOUT,*) 'ecalcov: summing covariances'

  IPTRM=1
  DO JM=0,NMSMAX
    IF (MSETW(JM) == MYSETW) THEN

      IF (LDBAL) THEN
        IST=IPTRM
        IEND=IPTRM+NCPL4M(JM)-1
        CALL EBALFESTAT(NFLEV,NSMAX,NMSMAX,NCPL4M(JM),KMVALUE(IST:IEND), &
         & KNVALUE(IST:IEND),ZSPVOR(:,IST:IEND),ZSPDIV(:,IST:IEND), &
         & ZSPT(:,IST:IEND),ZSPSP(IST:IEND),ZSPQ(:,IST:IEND), &
         & ZQB,ZDIVB,ZTB,ZSPB,ZQBPB,ZQBDIVU,ZQBTPSU,ZTBPB,ZTBDIVU,ZSPBPB, &
         & ZSPBDIVU,FACT1(IST:IEND),SQ,SDIV,STPS)
      ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JS)
        DO JN=0,NCPL4M(JM)-1
          ZQBPB(:,JN)=0._JPRB
          ZTBPB(:,JN)=0._JPRB
          ZQBDIVU(:,JN)=0._JPRB
          ZTBDIVU(:,JN)=0._JPRB
          ZQBTPSU(:,JN)=0._JPRB
        ENDDO
!$OMP END PARALLEL DO
        ZSPBDIVU(:)=0._JPRB
        ZSPBPB(:)=0._JPRB
      ENDIF

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKLOC,JN,JS,ZMFMC, &
!$OMP & JL,JK,ZQU,ZDIVU,ZTU,ZSPU,ZKSTAR,JKSTAR)
      DO JKLOC=1,NKMP
        JKSTAR=MYKSTAR(JKLOC)
        DO JN=0,NCPL4M(JM)-1
          JS=IPTRM+JN
          IF ( (KMVALUE(JS) /= 0).OR.(KNVALUE(JS) /= 0).OR.(JKSTAR == 0) ) THEN
            ZKSTAR=RKSTAR(JS)
            IF (ZKSTAR >= RUBKSTAR(JKSTAR).AND. ZKSTAR <= RLBKSTAR(JKSTAR)) THEN 
              ZMFMC=GMF(JS)
!             --- jkstar-covariances of total variables --
              DO JL=1,NFLEV
                DO JK=1,JL
                  SCV1(JK,JL,JKLOC,JCASE)=SCV1(JK,JL,JKLOC,JCASE)+ZMFMC*ZSPVOR(JL,JS)*ZSPVOR(JK,JS)
                  SCQ1(JK,JL,JKLOC,JCASE)=SCQ1(JK,JL,JKLOC,JCASE)+ZMFMC*ZSPQ(JL,JS)*ZSPQ(JK,JS) 
                  SCQBPB1(JK,JL,JKLOC,JCASE)=SCQBPB1(JK,JL,JKLOC,JCASE)+ZMFMC*ZQBPB(JL,JN)*ZQBPB(JK,JN) 
                  SCQBDIVU1(JK,JL,JKLOC,JCASE)=SCQBDIVU1(JK,JL,JKLOC,JCASE)+ZMFMC*ZQBDIVU(JL,JN)*ZQBDIVU(JK,JN) 
                  SCQBTPSU1(JK,JL,JKLOC,JCASE)=SCQBTPSU1(JK,JL,JKLOC,JCASE)+ZMFMC*ZQBTPSU(JL,JN)*ZQBTPSU(JK,JN) 
                  SCD1(JK,JL,JKLOC,JCASE)=SCD1(JK,JL,JKLOC,JCASE)+ZMFMC*ZSPDIV(JL,JS)*ZSPDIV(JK,JS) 
                  SCT1(JK,JL,JKLOC,JCASE)=SCT1(JK,JL,JKLOC,JCASE)+ZMFMC*ZSPT(JL,JS)*ZSPT(JK,JS) 
                  SCTBPB1(JK,JL,JKLOC,JCASE)=SCTBPB1(JK,JL,JKLOC,JCASE)+ZMFMC*ZTBPB(JL,JN)*ZTBPB(JK,JN) 
                  SCTBDIVU1(JK,JL,JKLOC,JCASE)=SCTBDIVU1(JK,JL,JKLOC,JCASE)+ZMFMC*ZTBDIVU(JL,JN)*ZTBDIVU(JK,JN) 
                ENDDO
              ENDDO
              DO JL=1,NFLEV
                SCT1(JL,ILEVP1,JKLOC,JCASE)=SCT1(JL,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPSP(JS)*ZSPT(JL,JS) 
                SCTBPB1(JL,ILEVP1,JKLOC,JCASE)=SCTBPB1(JL,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPBPB(JN)*ZTBPB(JL,JN) 
                SCTBDIVU1(JL,ILEVP1,JKLOC,JCASE)=SCTBDIVU1(JL,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPBDIVU(JN)*ZTBDIVU(JL,JN) 
              ENDDO
              SCT1(ILEVP1,ILEVP1,JKLOC,JCASE)=SCT1(ILEVP1,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPSP(JS)*ZSPSP(JS) 
              SCTBPB1(ILEVP1,ILEVP1,JKLOC,JCASE)=SCTBPB1(ILEVP1,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPBPB(JN)*ZSPBPB(JN) 
              SCTBDIVU1(ILEVP1,ILEVP1,JKLOC,JCASE)=SCTBDIVU1(ILEVP1,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPBDIVU(JN)*ZSPBDIVU(JN) 
!                 --- Covariances of unbalanced variables ---
              IF (LDBAL) THEN
                ZQU  (:)=  ZSPQ(:,JS)-  ZQB(:,JN)
                ZDIVU(:)=ZSPDIV(:,JS)-ZDIVB(:,JN)
                ZTU  (:)=  ZSPT(:,JS)-  ZTB(:,JN)
                ZSPU    =   ZSPSP(JS)-   ZSPB(JN)
                DO JL=1,NFLEV
                  DO JK=1,JL
                    SCQU1(JK,JL,JKLOC,JCASE)=SCQU1(JK,JL,JKLOC,JCASE)+ZMFMC*ZQU(JL)*ZQU(JK) 
                    SCDU1(JK,JL,JKLOC,JCASE)=SCDU1(JK,JL,JKLOC,JCASE)+ZMFMC*ZDIVU(JL)*ZDIVU(JK) 
                    SCTU1(JK,JL,JKLOC,JCASE)=SCTU1(JK,JL,JKLOC,JCASE)+ZMFMC*ZTU(JL)*ZTU(JK) 
                  ENDDO
                ENDDO
                DO JL=1,NFLEV
                  SCTU1(JL,ILEVP1,JKLOC,JCASE)=SCTU1(JL,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPU*ZTU(JL) 
                ENDDO
                SCTU1(ILEVP1,ILEVP1,JKLOC,JCASE)=SCTU1(ILEVP1,ILEVP1,JKLOC,JCASE)+ZMFMC*ZSPU*ZSPU
              ENDIF
            ENDIF
          ENDIF

        ENDDO

      ENDDO
!$OMP END PARALLEL DO

      IPTRM=IPTRM+NCPL4M(JM)

    ENDIF

  ENDDO ! JM

ENDDO LOOPCOV

IF (.NOT.(NPRTRK == 1 .AND. NCMP == NCMP_INMEM)) THEN
  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)
  DEALLOCATE(ZSPT  )
  DEALLOCATE(ZSPQ  )
  DEALLOCATE(ZSPSP )
ENDIF

IF (MYSETW == MASTERW) THEN
  IF (MYSETC==MASTERC) THEN
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCV1,KNUM=NCASES,POUT=SCV)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQ1,KNUM=NCASES,POUT=SCQ)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCD1,KNUM=NCASES,POUT=SCD)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQBPB1,KNUM=NCASES,POUT=SCQBPB)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQBDIVU1,KNUM=NCASES,POUT=SCQBDIVU)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQBTPSU1,KNUM=NCASES,POUT=SCQBTPSU)
    CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCT1,KNUM=NCASES,POUT=SCT)
    CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCTBPB1,KNUM=NCASES,POUT=SCTBPB)
    CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCTBDIVU1,KNUM=NCASES,POUT=SCTBDIVU)
    IF (LDBAL) THEN
      CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQU1,KNUM=NCASES,POUT=SCQU)
      CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCDU1,KNUM=NCASES,POUT=SCDU)
      CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCTU1,KNUM=NCASES,POUT=SCTU)
    ENDIF
  ELSE
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCV1)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQ1)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCD1)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQBPB1)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQBDIVU1)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQBTPSU1)
    CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCT1)
    CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCTBPB1)
    CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCTBDIVU1)
    IF (LDBAL) THEN
      CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCQU1)
      CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,SCDU1)
      CALL REDUCE(NFLEV+1,NFLEV+1,NKMP,NCMP,SCTU1)
    ENDIF
  ENDIF
  DEALLOCATE(SCV1)
  DEALLOCATE(SCQ1)
  DEALLOCATE(SCD1)
  DEALLOCATE(SCQBPB1)
  DEALLOCATE(SCQBDIVU1)
  DEALLOCATE(SCQBTPSU1)
  DEALLOCATE(SCQU1)
  DEALLOCATE(SCDU1)
  DEALLOCATE(SCT1)
  DEALLOCATE(SCTBPB1)
  DEALLOCATE(SCTBDIVU1)
  DEALLOCATE(SCTU1)
ENDIF

IF (MYSETW == MASTERW .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('ECALCOV>MASTERC',0,ZHOOK_HANDLE_MASTERC)

  ALLOCATE(ZCV(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCQ(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCD(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCQBPB(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCQBDIVU(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCQBTPSU(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCQU(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCDU(NFLEV,NFLEV,NKMP))
  ALLOCATE(ZCT(NFLEV+1,NFLEV+1,NKMP))
  ALLOCATE(ZCTBPB(NFLEV+1,NFLEV+1,NKMP))
  ALLOCATE(ZCTBDIVU(NFLEV+1,NFLEV+1,NKMP))
  ALLOCATE(ZCTU(NFLEV+1,NFLEV+1,NKMP))

! 3.bis Contribution of each kstar to the total variance or covariance

  DO JKLOC=1,NKMP
    JKSTAR=MYKSTAR(JKLOC)

!   Integrating along jkstar-"elementary disks"
!   NB:2*pi*jkstar/(zink(jkstar)/4.)=8*jkstar*pi/zink(jkstar)
!   (be careful with the calculation of zink(jkstar))
    IF (JKSTAR==0) THEN
!     Case jkstar=0: dS=pi/4.
      ZFACT=(REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*RPI/GZINK0(JKLOC)
    ELSEIF (JKSTAR==NSMAX) THEN
!     Case jkstar=nsmax: dS=pi*(nsmax-1./4.).
      ZFACT=(REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*                  &
           & 4.0_JPRB*(REAL(NSMAX,KIND=JPRB)-1.0_JPRB/4.0_JPRB)*RPI/GZINK0(JKLOC) 
    ELSE
!     Case jkstar between 1 and nsmax-1: dS=2*pi*jkstar.
      ZFACT=(REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*               &
              & 8.0_JPRB*REAL(JKSTAR,KIND=JPRB)*RPI/GZINK0(JKLOC) 
    ENDIF

    IF (LMODNORM) ZFACT=ZFACT*RWT

         ZCV(:,:,JKLOC)=     SCV(:,:,JKLOC)*ZFACT
         ZCQ(:,:,JKLOC)=     SCQ(:,:,JKLOC)*ZFACT
      ZCQBPB(:,:,JKLOC)=  SCQBPB(:,:,JKLOC)*ZFACT
    ZCQBDIVU(:,:,JKLOC)=SCQBDIVU(:,:,JKLOC)*ZFACT
    ZCQBTPSU(:,:,JKLOC)=SCQBTPSU(:,:,JKLOC)*ZFACT
         ZCD(:,:,JKLOC)=     SCD(:,:,JKLOC)*ZFACT
         ZCT(:,:,JKLOC)=     SCT(:,:,JKLOC)*ZFACT
      ZCTBPB(:,:,JKLOC)=  SCTBPB(:,:,JKLOC)*ZFACT
    ZCTBDIVU(:,:,JKLOC)=SCTBDIVU(:,:,JKLOC)*ZFACT
        ZCQU(:,:,JKLOC)=    SCQU(:,:,JKLOC)*ZFACT
        ZCDU(:,:,JKLOC)=    SCDU(:,:,JKLOC)*ZFACT
        ZCTU(:,:,JKLOC)=    SCTU(:,:,JKLOC)*ZFACT
  ENDDO ! JKLOC
  
  DEALLOCATE(SCV)
  DEALLOCATE(SCQ)
  DEALLOCATE(SCD)
  DEALLOCATE(SCQBPB)
  DEALLOCATE(SCQBDIVU)
  DEALLOCATE(SCQBTPSU)
  DEALLOCATE(SCQU)
  DEALLOCATE(SCDU)
  DEALLOCATE(SCT)
  DEALLOCATE(SCTBPB)
  DEALLOCATE(SCTBDIVU)
  DEALLOCATE(SCTU)

  IF (MYSETK == MASTERK) THEN
    ALLOCATE(SCV(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCQ(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCD(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCQBPB(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCQBDIVU(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCQBTPSU(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCQU(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCDU(NFLEV,NFLEV,0:NSMAX))
    ALLOCATE(SCT(NFLEV+1,NFLEV+1,0:NSMAX))
    ALLOCATE(SCTBPB(NFLEV+1,NFLEV+1,0:NSMAX))
    ALLOCATE(SCTBDIVU(NFLEV+1,NFLEV+1,0:NSMAX))
    ALLOCATE(SCTU(NFLEV+1,NFLEV+1,0:NSMAX))
  ENDIF

  DO JKLOC=1,NKMP
    JKSTAR=MYKSTAR(JKLOC)
!   3.5 Symmetrize covariances
    DO JL=1,NFLEV-1
      DO JK=JL+1,NFLEV
             ZCV(JK,JL,JKLOC)=     ZCV(JL,JK,JKLOC)
             ZCQ(JK,JL,JKLOC)=     ZCQ(JL,JK,JKLOC)
          ZCQBPB(JK,JL,JKLOC)=  ZCQBPB(JL,JK,JKLOC)
        ZCQBDIVU(JK,JL,JKLOC)=ZCQBDIVU(JL,JK,JKLOC)
        ZCQBTPSU(JK,JL,JKLOC)=ZCQBTPSU(JL,JK,JKLOC)
             ZCD(JK,JL,JKLOC)=     ZCD(JL,JK,JKLOC)
             ZCT(JK,JL,JKLOC)=     ZCT(JL,JK,JKLOC)
          ZCTBPB(JK,JL,JKLOC)=  ZCTBPB(JL,JK,JKLOC)
        ZCTBDIVU(JK,JL,JKLOC)=ZCTBDIVU(JL,JK,JKLOC)
            ZCQU(JK,JL,JKLOC)=    ZCQU(JL,JK,JKLOC)
            ZCDU(JK,JL,JKLOC)=    ZCDU(JL,JK,JKLOC)
            ZCTU(JK,JL,JKLOC)=    ZCTU(JL,JK,JKLOC)
      ENDDO
    ENDDO
    DO JL=1,NFLEV
      ZCT(ILEVP1,JL,JKLOC)=     ZCT(JL,ILEVP1,JKLOC)
      ZCTBPB(ILEVP1,JL,JKLOC)=  ZCTBPB(JL,ILEVP1,JKLOC)
      ZCTBDIVU(ILEVP1,JL,JKLOC)=ZCTBDIVU(JL,ILEVP1,JKLOC)
      ZCTU(ILEVP1,JL,JKLOC)=    ZCTU(JL,ILEVP1,JKLOC)
    ENDDO

    IF (MYSETK /= MASTERK) THEN
      IDEST=MPE(MYSETW,MASTERK,MASTERC)
      CALL MPL_SEND(ZCV(:,:,JKLOC),KDEST=IDEST,KTAG=JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCQ(:,:,JKLOC),KDEST=IDEST,KTAG=(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCQBPB(:,:,JKLOC),KDEST=IDEST,KTAG=2*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCQBDIVU(:,:,JKLOC),KDEST=IDEST,KTAG=3*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCQBTPSU(:,:,JKLOC),KDEST=IDEST,KTAG=4*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCD(:,:,JKLOC),KDEST=IDEST,KTAG=5*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCT(:,:,JKLOC),KDEST=IDEST,KTAG=6*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCTBPB(:,:,JKLOC),KDEST=IDEST,KTAG=7*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCTBDIVU(:,:,JKLOC),KDEST=IDEST,KTAG=8*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCQU(:,:,JKLOC),KDEST=IDEST,KTAG=9*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCDU(:,:,JKLOC),KDEST=IDEST,KTAG=10*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
      CALL MPL_SEND(ZCTU(:,:,JKLOC),KDEST=IDEST,KTAG=11*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:') 
    ELSE
      SCV(:,:,JKSTAR)=ZCV(:,:,JKLOC)
      SCQ(:,:,JKSTAR)=ZCQ(:,:,JKLOC)
      SCQBPB(:,:,JKSTAR)=ZCQBPB(:,:,JKLOC)
      SCQBDIVU(:,:,JKSTAR)=ZCQBDIVU(:,:,JKLOC)
      SCQBTPSU(:,:,JKSTAR)=ZCQBTPSU(:,:,JKLOC)
      SCD(:,:,JKSTAR)=ZCD(:,:,JKLOC)
      SCT(:,:,JKSTAR)=ZCT(:,:,JKLOC)
      SCTBPB(:,:,JKSTAR)=ZCTBPB(:,:,JKLOC)
      SCTBDIVU(:,:,JKSTAR)=ZCTBDIVU(:,:,JKLOC)
      SCQU(:,:,JKSTAR)=ZCQU(:,:,JKLOC)
      SCDU(:,:,JKSTAR)=ZCDU(:,:,JKLOC)
      SCTU(:,:,JKSTAR)=ZCTU(:,:,JKLOC)
    ENDIF

  ENDDO ! JKLOC

  IF (MYSETK == MASTERK) THEN

    IF (LHOOK) CALL DR_HOOK('ECALCOV>MASTERK',0,ZHOOK_HANDLE_MASTERK)

    DO JKSTAR=0,NSMAX
      IF (NGSETK(JKSTAR) /= MYSETK) THEN
        ISRC=MPE(MYSETW,NGSETK(JKSTAR),MASTERC)
        CALL MPL_RECV(SCV(:,:,JKSTAR),KSOURCE=ISRC,KTAG=JKSTAR, CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCQ(:,:,JKSTAR),KSOURCE=ISRC,KTAG=(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCQBPB(:,:,JKSTAR),KSOURCE=ISRC,KTAG=2*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCQBDIVU(:,:,JKSTAR),KSOURCE=ISRC,KTAG=3*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCQBTPSU(:,:,JKSTAR),KSOURCE=ISRC,KTAG=4*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCD(:,:,JKSTAR),KSOURCE=ISRC,KTAG=5*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCT(:,:,JKSTAR),KSOURCE=ISRC,KTAG=6*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCTBPB(:,:,JKSTAR),KSOURCE=ISRC,KTAG=7*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCTBDIVU(:,:,JKSTAR),KSOURCE=ISRC,KTAG=8*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCQU(:,:,JKSTAR),KSOURCE=ISRC,KTAG=9*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCDU(:,:,JKSTAR),KSOURCE=ISRC,KTAG=10*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
        CALL MPL_RECV(SCTU(:,:,JKSTAR),KSOURCE=ISRC,KTAG=11*(NSMAX+1)+JKSTAR,CDSTRING='ECALCOV:')
      ENDIF
    ENDDO

    IF (LHOOK) CALL DR_HOOK('ECALCOV>MASTERK',1,ZHOOK_HANDLE_MASTERK)

  ENDIF

  IF (LHOOK) CALL DR_HOOK('ECALCOV>MASTERC',1,ZHOOK_HANDLE_MASTERC)

ENDIF ! MYSETW==MASTERW & MYSETC==MASTERC

IF (MYSETW==MASTERW .AND. MYSETK==MASTERK .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('ECALCOV>MASTER',0,ZHOOK_HANDLE_MASTER)

!           4. Diagnostic of NMC variances and balance performance

WRITE(NULOUT,*) 'ecalcov: diagnostics:'
DO JL=1,NFLEV
  ZVARV(JL)=SUM(SCV(JL,JL,0:NSMAX))
  ZVARQ(JL)=SUM(SCQ(JL,JL,0:NSMAX))
  ZVARD(JL)=SUM(SCD(JL,JL,0:NSMAX))
  ZVART(JL)=SUM(SCT(JL,JL,0:NSMAX))
  ZVARQU(JL)=SUM(SCQU(JL,JL,0:NSMAX))
  ZVARDU(JL)=SUM(SCDU(JL,JL,0:NSMAX))
  ZVARTU(JL)=SUM(SCTU(JL,JL,0:NSMAX))
ENDDO
ZVARPS=SUM(SCT(ILEVP1,ILEVP1,0:NSMAX))*1000000.0_JPRB
ZVARPSU=SUM(SCTU(ILEVP1,ILEVP1,0:NSMAX))*1000000.0_JPRB
WRITE(NULOUT,*) 'total std dev : vor,q=',                                  &
          & SQRT(SUM(ZVARV(:))),SQRT(SUM(ZVARQ(:))) 
WRITE(NULOUT,*) 'total std dev : div,T,ps=',                               &
          & SQRT(SUM(ZVARD(:))),SQRT(SUM(ZVART(:))),SQRT(ZVARPS) 
WRITE(NULOUT,*) 'global std dev : qu=',                                    &
          & SQRT(SUM(ZVARQU(:))) 
WRITE(NULOUT,*) 'global std dev : divu,Tu,psu=',                           &
          & SQRT(SUM(ZVARDU(:))),SQRT(SUM(ZVARTU(:))),SQRT(ZVARPSU) 
WRITE(NULOUT,*) 'total unexplained var ratio q=',                          &
          & SUM(ZVARQU(:))/(SUM(ZVARQ(:)+TINY(ZZZ))) 
WRITE(NULOUT,*) 'total unexplained var ratio div=',                        &
          & SUM(ZVARDU(:))/(SUM(ZVARD(:)+TINY(ZZZ))) 
WRITE(NULOUT,*) 'total unexplained var ratio   T=',                        &
          & SUM(ZVARTU(:))/(SUM(ZVART(:)+TINY(ZZZ))) 
WRITE(NULOUT,*) 'total unexplained var ratio  ps=',                        &
          & ZVARPSU/(ZVARPS+TINY(ZZZ)) 
WRITE(NULOUT,*) ' total variance profiles :'
WRITE(NULOUT,*) '       Vor          Q          Qu  '//                    &
        & '    Div          Divu  '//                                &
        & '    T          Tu  ' 
DO JL=1,NFLEV
  WRITE(NULOUT,'(I3.3,7(1X,G10.4))') JL,ZVARV(JL),ZVARQ(JL),           &
          & ZVARQU(JL),ZVARD(JL),                                    &
          & ZVARDU(JL),ZVART(JL),ZVARTU(JL) 
ENDDO
WRITE(NULOUT,*) ' vertical distribution of unexplained var ratio :'
WRITE(NULOUT,*) '   Qu/Q           Divu/Div        Tu/T   '
DO JL=1,NFLEV
  WRITE(NULOUT,'(I3.3,3(1X,G11.4))') JL,                               &
                              & ZVARQU(JL)/(ZVARQ(JL)+TINY(ZZZ)),    &
                              & ZVARDU(JL)/(ZVARD(JL)+TINY(ZZZ)),    &
                              & ZVARTU(JL)/(ZVART(JL)+TINY(ZZZ)) 
ENDDO



!           4.5 Print ratio of explained variance
!               that can be superposed to the corresponding
!               profile of the learning file

WRITE(NULOUT,*) ' vertical distribution of t explained var ratio :'
OPEN(27,FILE='expltlev.y')
DO JL=1,NFLEV
  WRITE(27,*) JL,1-ZVARTU(JL)/(ZVART(JL)+TINY(ZZZ))
ENDDO
CLOSE(27)

WRITE(NULOUT,*) ' vertical distribution of div explained var ratio :'
OPEN(27,FILE='expldlev.y')
DO JL=1,NFLEV
  WRITE(27,*) JL,1-ZVARDU(JL)/(ZVARD(JL)+TINY(ZZZ))
ENDDO
CLOSE(27)

WRITE(NULOUT,*) ' vertical distribution of q explained var ratio :'
OPEN(27,FILE='explqlev.y')
DO JL=1,NFLEV
  WRITE(27,*) JL,1-ZVARQU(JL)/(ZVARQ(JL)+TINY(ZZZ))
ENDDO
CLOSE(27)


!           4.75 Calculate and print ratio of explained variance
!                by different predictors as a function of logarithmic
!                total wave number

ALLOCATE(RATIOLOGQBPB(NFLEV  ,0:KLOGMAX))
ALLOCATE(RATIOLOGQBDIVU(NFLEV  ,0:KLOGMAX))
ALLOCATE(RATIOLOGQBTPSU(NFLEV  ,0:KLOGMAX))
ALLOCATE(RATIOLOGTBPB(NFLEV+1,0:KLOGMAX))
ALLOCATE(RATIOLOGTBDIVU(NFLEV+1,0:KLOGMAX))

DO JLOG=0,KLOGMAX
  ZK=EXP(JLOG/10.0_JPRB)
  IK=INT(ZK)
  IF (IK < NSMAX) THEN
    DO JJ=1,NFLEV
      RATIOLOGQBPB(JJ,JLOG)=                                      &
    & (IK+1-ZK) * SCQBPB(JJ,JJ,IK  )/(SCQ(JJ,JJ,IK  )+TINY(ZZZ)) +   &
      & (ZK-IK) * SCQBPB(JJ,JJ,IK+1)/(SCQ(JJ,JJ,IK+1)+TINY(ZZZ)) 
      RATIOLOGQBDIVU(JJ,JLOG)=                                    &
    & (IK+1-ZK) * SCQBDIVU(JJ,JJ,IK  )/(SCQ(JJ,JJ,IK  )+TINY(ZZZ)) + &
      & (ZK-IK) * SCQBDIVU(JJ,JJ,IK+1)/(SCQ(JJ,JJ,IK+1)+TINY(ZZZ)) 
      RATIOLOGQBTPSU(JJ,JLOG)=                                    &
    & (IK+1-ZK) * SCQBTPSU(JJ,JJ,IK  )/(SCQ(JJ,JJ,IK  )+TINY(ZZZ)) + &
      & (ZK-IK) * SCQBTPSU(JJ,JJ,IK+1)/(SCQ(JJ,JJ,IK+1)+TINY(ZZZ)) 
    ENDDO
    DO JJ=1,ILEVP1
      RATIOLOGTBPB(JJ,JLOG)=                                      &
    & (IK+1-ZK) * SCTBPB(JJ,JJ,IK  )/(SCT(JJ,JJ,IK  )+TINY(ZZZ)) +   &
      & (ZK-IK) * SCTBPB(JJ,JJ,IK+1)/(SCT(JJ,JJ,IK+1)+TINY(ZZZ)) 
      RATIOLOGTBDIVU(JJ,JLOG)=                                    &
    & (IK+1-ZK) * SCTBDIVU(JJ,JJ,IK  )/(SCT(JJ,JJ,IK  )+TINY(ZZZ)) + &
      & (ZK-IK) * SCTBDIVU(JJ,JJ,IK+1)/(SCT(JJ,JJ,IK+1)+TINY(ZZZ)) 
    ENDDO
  ELSE
    DO JJ=1,NFLEV
      RATIOLOGQBPB(JJ,JLOG)=                                      &
                    & SCQBPB(JJ,JJ,IK  )/(SCQ(JJ,JJ,IK  )+TINY(ZZZ)) 
      RATIOLOGQBDIVU(JJ,JLOG)=                                    &
                  & SCQBDIVU(JJ,JJ,IK  )/(SCQ(JJ,JJ,IK  )+TINY(ZZZ)) 
      RATIOLOGQBTPSU(JJ,JLOG)=                                    &
                  & SCQBTPSU(JJ,JJ,IK  )/(SCQ(JJ,JJ,IK  )+TINY(ZZZ)) 
    ENDDO
    DO JJ=1,ILEVP1
      RATIOLOGTBPB(JJ,JLOG)=                                      &
                    & SCTBPB(JJ,JJ,IK  )/(SCT(JJ,JJ,IK  )+TINY(ZZZ)) 
      RATIOLOGTBDIVU(JJ,JLOG)=                                    &
                  & SCTBDIVU(JJ,JJ,IK  )/(SCT(JJ,JJ,IK  )+TINY(ZZZ)) 
    ENDDO
  ENDIF
ENDDO


WRITE(NULOUT,*) 'ecalcov:   write ratio of q variance explained by Pb'
OPEN(27,FILE='explq_pb.xy')
WRITE(27,*) KLOGMAX+1,NFLEV,PPL/4.0_JPRB,1,                          &
            & PPL/(4.*EXP(KLOGMAX/10.0_JPRB)),NFLEV 
WRITE(27,*) ' ''log wavenumber n'',''model level'', ',            &
                & ' ''Ratio of q var explained by Pb'' ' 
DO JJ=1,NFLEV
  WRITE(27,*) (RATIOLOGQBPB(JJ,JLOG)                              &
                   & ,JLOG=0,KLOGMAX) 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write ratio of q variance explained by divu'
OPEN(27,FILE='explq_divu.xy')
WRITE(27,*) KLOGMAX+1,NFLEV,PPL/4.0_JPRB,1,                          &
            & PPL/(4.0_JPRB*EXP(KLOGMAX/10.0_JPRB)),NFLEV 
WRITE(27,*) ' ''wavenumber n'',''model level'', ',                &
                & ' ''Ratio of q var explained by divu'' ' 
DO JJ=1,NFLEV
  WRITE(27,*) (RATIOLOGQBDIVU(JJ,JLOG)                            &
                   & ,JLOG=0,KLOGMAX) 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write ratio of q variance explained by tpsu'
OPEN(27,FILE='explq_tpsu.xy')
WRITE(27,*) KLOGMAX+1,NFLEV,PPL/4.0_JPRB,1,                          &
            & PPL/(4.0_JPRB*EXP(KLOGMAX/10.0_JPRB)),NFLEV 
WRITE(27,*) ' ''wavenumber n'',''model level'', ',                &
                & ' ''Ratio of q var explained by Tu'' ' 
DO JJ=1,NFLEV
  WRITE(27,*) (RATIOLOGQBTPSU(JJ,JLOG)                            &
                   & ,JLOG=0,KLOGMAX) 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write mean spectral pofiles of ratios of',      &
        & ' q variance explained by different predictors' 
OPEN(27,FILE='explq_wave.y')
WRITE(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
WRITE(27,*) ' '' '' '
DO JLOG=0,KLOGMAX
  WRITE(27,*) PPL/(4.0_JPRB*EXP(JLOG/10.0_JPRB)),                       &
                    & (SUM(RATIOLOGQBPB  (:,JLOG))+                  &
                     & SUM(RATIOLOGQBDIVU(:,JLOG))+                  &
                     & SUM(RATIOLOGQBTPSU(:,JLOG)))/NFLEV,           &
                     & SUM(RATIOLOGQBPB  (:,JLOG)) /NFLEV,           &
                     & SUM(RATIOLOGQBDIVU(:,JLOG)) /NFLEV,           &
                     & SUM(RATIOLOGQBTPSU(:,JLOG)) /NFLEV 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write mean vertical pofiles of ratios of',      &
        & ' q variance explained by different predictors' 
OPEN(27,FILE='explq_lev.y')
WRITE(27,*) ' ''q - Model level'',''Ratios'' '
WRITE(27,*) ' '' '' '
DO JJ=1,NFLEV
  WRITE(27,*)   JJ,(SUM(SCQBPB  (JJ,JJ,:))+                       &
                     & SUM(SCQBDIVU(JJ,JJ,:))+                       &
                     & SUM(SCQBTPSU(JJ,JJ,:)))/SUM(SCQ(JJ,JJ,:)),    &
                     & SUM(SCQBPB  (JJ,JJ,:)) /SUM(SCQ(JJ,JJ,:)),    &
                     & SUM(SCQBDIVU(JJ,JJ,:)) /SUM(SCQ(JJ,JJ,:)),    &
                     & SUM(SCQBTPSU(JJ,JJ,:)) /SUM(SCQ(JJ,JJ,:)) 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write ratio of tps variance explained by Pb'
OPEN(27,FILE='expltps_pb.xy')
WRITE(27,*) KLOGMAX+1,NFLEV+1,PPL/4.0_JPRB,1,                        &
            & PPL/(4.0_JPRB*EXP(KLOGMAX/10.0_JPRB)),NFLEV+1 
WRITE(27,*) ' ''wavenumber n'',''model level'', ',                &
                & ' ''Ratio of T var explained by Pb'' ' 
DO JJ=1,NFLEV+1
  WRITE(27,*) (RATIOLOGTBPB(JJ,JLOG)                              &
                   & ,JLOG=0,KLOGMAX) 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write ratio of tps variance explained by divu'
OPEN(27,FILE='expltps_divu.xy')
WRITE(27,*) KLOGMAX+1,NFLEV+1,PPL/4.0_JPRB,1,                        &
            & PPL/(4.0_JPRB*EXP(KLOGMAX/10.0_JPRB)),NFLEV+1 
WRITE(27,*) ' ''wavenumber n'',''model level'', ',                &
                & ' ''Ratio of T var explained by divu'' ' 
DO JJ=1,NFLEV+1
  WRITE(27,*) (RATIOLOGTBDIVU(JJ,JLOG)                            &
                   & ,JLOG=0,KLOGMAX) 
ENDDO
CLOSE(27)


WRITE(NULOUT,*) 'ecalcov:   write mean spectral pofiles of ratios of',      &
        & ' t variance explained by different predictors' 
OPEN(27,FILE='explt_wave.y')
WRITE(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
WRITE(27,*) ' '' '' '
DO JLOG=0,KLOGMAX
  WRITE(27,*) PPL/(4.0_JPRB*EXP(JLOG/10.0_JPRB)),                       &
                    & (SUM(RATIOLOGTBPB  (1:NFLEV,JLOG))+            &
                     & SUM(RATIOLOGTBDIVU(1:NFLEV,JLOG)))/NFLEV,     &
                     & SUM(RATIOLOGTBPB  (1:NFLEV,JLOG)) /NFLEV,     &
                     & SUM(RATIOLOGTBDIVU(1:NFLEV,JLOG)) /NFLEV 
ENDDO
CLOSE(27)

WRITE(NULOUT,*) 'ecalcov:   write mean spectral pofiles of ratios of',      &
        & ' ps variance explained by different predictors' 
OPEN(27,FILE='explps_wave.y')
WRITE(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
WRITE(27,*) ' '' '' '
DO JLOG=0,KLOGMAX
  WRITE(27,*) PPL/(4.0_JPRB*EXP(JLOG/10.0_JPRB)),                       &
                     & RATIOLOGTBPB(NFLEV+1,JLOG),                   &
                     & RATIOLOGTBDIVU(NFLEV+1,JLOG) 
ENDDO
CLOSE(27)
WRITE(NULOUT,*) 'ecalcov:   write mean vertical pofiles of ratios of',      &
        & ' T variance explained by different predictors' 
OPEN(27,FILE='explt_lev.y')
WRITE(27,*) ' ''T - Model level'',''Ratios'' '
WRITE(27,*) ' '' '' '
DO JJ=1,NFLEV
  WRITE(27,*)   JJ,(SUM(SCTBPB  (JJ,JJ,:))+                       &
                     & SUM(SCTBDIVU(JJ,JJ,:)))/SUM(SCT(JJ,JJ,:)),    &
                     & SUM(SCTBPB  (JJ,JJ,:)) /SUM(SCT(JJ,JJ,:)),    &
                     & SUM(SCTBDIVU(JJ,JJ,:)) /SUM(SCT(JJ,JJ,:)) 
ENDDO
CLOSE(27)


!           5. Write out covariance files


  CALL EWGSACOV(SCV,SCD,SCT,SCQ,NFLEV,NSMAX,NMSMAX,                &
                    & CDOUTCVT,'NONSEP93',                             &
                    & ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,           &
                    & NDGL,NDLON,NDGUX,NDLUX,NCASES,KSTART,KHOUR)

IF (LDBAL) THEN
  IF (LNETCDF_IO) THEN
      CALL EWGSACOV_NC(SCV,SCDU,SCTU,SCQU,NFLEV,NSMAX,NMSMAX,             &
                    & CDOUTCVU,'ALADIN98',                             &
                    & ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,           &
                    & NDGL,NDLON,NDGUX,NDLUX,NCASES,KSTART,KHOUR)

  ELSE
      CALL EWGSACOV(SCV,SCDU,SCTU,SCQU,NFLEV,NSMAX,NMSMAX,             &
                    & CDOUTCVU,'ALADIN98',                             &
                    & ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,           &
                    & NDGL,NDLON,NDGUX,NDLUX,NCASES,KSTART,KHOUR)
  ENDIF
ENDIF

WRITE(NULOUT,*) 'ecalcov: end'

  IF (LHOOK) CALL DR_HOOK('ECALCOV>MASTER',1,ZHOOK_HANDLE_MASTER)

ENDIF ! MYSETW==MASTERW & MYSETK==MASTERK & MYSETC==MASTERC

IF (LHOOK) CALL DR_HOOK('ECALCOV',1,ZHOOK_HANDLE)

END SUBROUTINE ECALCOV


