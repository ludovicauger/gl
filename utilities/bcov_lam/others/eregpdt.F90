SUBROUTINE EREGPDT(NFLEV,NSMAX,NMSMAX,NSPEC2,KMVALUE,KNVALUE,PDJKSTAR, &
 & STPS,SDIV,FACT1) 

!     #########################################################
!
!        Estimate empirical vertical balance matrix stps by a linear
!      regression between (balanced mass, unbalanced div) and (T,ps):
!        Convert  divu = div - [B].Pb
!        Calibrate reglin (T,ps) = [C|D] [ Pb   ]
!                                        [ divu ]
!              with the usual reglin formula and C and D restricted to b
!              vertical nflev+1 x nflev matrices for each jkstar :
!                 (T,ps)(n,m) = [C(jkstar)].Pb(n,m) + [D(jkstar)].divu(n
!      Actually STPS is the set of block matrices [C|D], (nflev+1) x (2*
!
!      Author : J. Derber ECMWF Oct 96
!       Cleaned by F. Bouttier, Oct 96
!       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
!       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!     A. Satouri & R. El Khatib 18-Oct-2016 Support for FA
!
!    Input :
!      fact1  - horizontal balance coeffient (Beta 1)
!      sdiv   - vertical coefficient matrix for creating balanced Div
!    Output :
!      stps   - vertical coefficient matrix for creating balanced T,LnPs
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE BIASFIELD_MOD, ONLY: SPVOR, SPDIV, SPT, SPSP
USE YOMFESTAT, ONLY : MYPROC, NULOUT, RPI, NCASES_INMEM, NSPEC2G, MYSETW, MSETW, &
 & GZINK0, NPROC, MYKSTAR, MASTERW, MASTERK, NKMP, GMF, MYSETC, NCASES, MYCASE, &
 & MYSETK, MPE, NGSETK, NCPL4M, NNMAX, MASTERC, RKSTAR, RUBKSTAR, RLBKSTAR, &
 & NCMP, NCMP_INMEM, LMODDT, RWT, LMODNORM, NPRTRK, LBIASCOR, LSPNORMS
USE REDUCTION_MOD
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV,NSMAX,NMSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN)  :: KMVALUE(NSPEC2), KNVALUE(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: PDJKSTAR
REAL(KIND=JPRB),    INTENT(OUT) :: STPS(NFLEV+1,2*NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: SDIV(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: FACT1(NSPEC2)

!            fields
REAL(KIND=JPRB),POINTER :: ZSPVOR(:,:)
REAL(KIND=JPRB),POINTER :: ZSPDIV(:,:)
REAL(KIND=JPRB),POINTER :: ZSPT  (:,:)
REAL(KIND=JPRB),POINTER :: ZSPSP (:)
REAL(KIND=JPRB) :: ZSPP  (NFLEV,0:NNMAX)

!            statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPD(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: COVTPS(:,:,:)

!            per-file per-k* statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPD1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: COVTPS1(:,:,:,:)

!            isotropically integrated statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPD_INT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: COVPDTPS_INT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: COVTPS_INT(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZSTPS(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCOVPD_INT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCOVPDTPS_INT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCOVTPS_INT(:,:)

REAL(KIND=JPRB) :: ZXPD1(2*NFLEV)
! new variables used for the bi-Fourier isotropy
! Total wave number
REAL(KIND=JPRB) :: ZKSTAR
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4
REAL(KIND=JPRB) :: ZVECT0(NFLEV), ZVECT1(NFLEV)
INTEGER(KIND=JPIM) :: IKSTAR,IN,JS,J1,J2,JCASE,JJ,JK,JL,IM,JN,JKSTAR, JLEV
INTEGER(KIND=JPIM) :: INFO, JSETW, JROC, IREQ(3), IPTRM, JM, ISRC,IDEST
INTEGER(KIND=JPIM) :: JKLOC, JSETK, ICOUNT, IBCAST(NPROC-1)
REAL(KIND=JPRB) :: ZSD, ZSP, ZMFMC, ZDUM(2)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTER
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERK
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERC
REAL(KIND=JPRB) :: ZHOOK_HANDLE_BCAST

#include "sufespec.h"
#include "unbiaspec.h"
#include "gathkspec.h"
#include "fespnorms.h"

#include "abor1.intfb.h"

!     --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EREGPDT',0,ZHOOK_HANDLE)

IF (MYPROC == 1) WRITE(NULOUT,*) '====> EREGPDT : computing (P|div,T|ps) covariances'

IF (MYSETW == MASTERW) THEN
  ALLOCATE(COVPD1 (2*NFLEV  ,2*NFLEV  ,NKMP,NCMP))
  ALLOCATE(RHS1   (2*NFLEV  ,  NFLEV+1,NKMP,NCMP))
  ALLOCATE(COVTPS1(  NFLEV+1,  NFLEV+1,NKMP,NCMP))
  IF (MYSETC == MASTERC) THEN
    ALLOCATE(COVPD (2*NFLEV  ,2*NFLEV  ,NKMP))
    ALLOCATE(RHS   (2*NFLEV  ,  NFLEV+1,NKMP))
    ALLOCATE(COVTPS(  NFLEV+1,  NFLEV+1,NKMP))
  ENDIF
ENDIF

LOOPCASE : DO JCASE=1,NCMP

!            1.0 Read unbiased increments of vor,div,T,sp

  IF (MYSETW == MASTERW .AND. MYSETK == MASTERK) THEN
    WRITE(NULOUT,*) 'eregpdt: reading data, case=',MYCASE(JCASE), ' by C-task ', MYSETC
  ENDIF

  IF (NPRTRK == 1 .AND. JCASE <= NCMP_INMEM) THEN
    ZSPVOR => SPVOR(:,:,JCASE)
    ZSPDIV => SPDIV(:,:,JCASE)
    ZSPT   => SPT  (:,:,JCASE)
    ZSPSP  => SPSP (:,JCASE)
  ELSE
    IF ((NPRTRK > 1 .AND. JCASE == 1) .OR. JCASE == NCMP_INMEM+1 ) THEN
      ALLOCATE(ZSPVOR(NFLEV,NSPEC2))
      ALLOCATE(ZSPDIV(NFLEV,NSPEC2))
      ALLOCATE(ZSPT  (NFLEV,NSPEC2))
      ALLOCATE(ZSPSP (NSPEC2))
    ENDIF
    IF (JCASE <= NCMP_INMEM) THEN
      CALL GATHKSPEC(NFLEV,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT, &
       & PSPSP=ZSPSP)
    ELSE
      CALL SUFESPEC(NFLEV,NSMAX,NSPEC2,MYCASE(JCASE),PSPVOR=ZSPVOR, &
       & PSPDIV=ZSPDIV,PSPT=ZSPT,PSPSP=ZSPSP) 
      IF (LSPNORMS) THEN
        CALL FESPNORMS(NFLEV,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT,PSPSP=ZSPSP,LDSCATTER=.FALSE.)
      ENDIF
      IF (LBIASCOR) THEN
        CALL UNBIASPEC(NFLEV,NSPEC2,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT,PSPSP=ZSPSP) 
      ENDIF
    ENDIF
  ENDIF

  IF (MYSETW == MASTERW) THEN
    COVPD1 (:,:,:,JCASE)=0.0_JPRB
    RHS1   (:,:,:,JCASE)=0.0_JPRB
    COVTPS1(:,:,:,JCASE)=0.0_JPRB
  ENDIF
!          1.5 Compute (Pb|divu,Pb|divu) and (Tps,Pb|divu) covariances

  IPTRM=1
  DO JM=0,NMSMAX

    IF (MSETW(JM) == MYSETW) THEN

!     Generate balanced mass (only) from vorticity
      DO JN=0,NCPL4M(JM)-1
        JS=IPTRM+JN
        DO JLEV=1,NFLEV
          ZSPP(JLEV,JN)=FACT1(JS)*ZSPVOR(JLEV,JS)
        ENDDO
      ENDDO

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKLOC,JN,JS,ZMFMC,J1,J2, &
!$OMP & ZXPD1,IKSTAR,ZVECT0,ZVECT1,ZKSTAR,JKSTAR)
      DO JKLOC=1,NKMP
        JKSTAR=MYKSTAR(JKLOC)
        DO JN=0,NCPL4M(JM)-1
          JS=IPTRM+JN
!         the case nsmax is treated differently because nsmax+1 does not exist,
!         the case 0     is treated differently because pmat(:,:,0)=0.
          IF ( (KMVALUE(JS) /= 0).OR.(KNVALUE(JS) /= 0).OR.(JKSTAR == 0) ) THEN
            ZKSTAR=RKSTAR(JS)
            IF (ZKSTAR >= RUBKSTAR(JKSTAR).AND. ZKSTAR <= RLBKSTAR(JKSTAR)) THEN 
              IKSTAR=INT(ZKSTAR)
!             Build 1 vectors of (Pb,divu)
              ZXPD1(1:NFLEV)=ZSPP(:,JN)
              IF (( IKSTAR < NSMAX ).AND.( IKSTAR /= 0 )) THEN
                ZVECT0(:)=MATMUL(SDIV(:,:,IKSTAR),ZSPP(:,JN))
                ZVECT1(:)=MATMUL(SDIV(:,:,IKSTAR+1),ZSPP(:,JN))
                ZXPD1(NFLEV+1:2*NFLEV)=ZSPDIV(:,JS)                    &
                 & -(REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) &
                 & -   (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*      ZVECT1(:)
              ELSE
                ZVECT0(:)=MATMUL(SDIV(:,:,IKSTAR),ZSPP(:,JN))
                ZXPD1(NFLEV+1:2*NFLEV)=ZSPDIV(:,JS) - ZVECT0(:)
              ENDIF
              ZMFMC=GMF(JS)
!             Covariances of (Pb,divu)
              DO J2=1,2*NFLEV
                DO J1=1,2*NFLEV
                  COVPD1(J1,J2,JKLOC,JCASE)=COVPD1(J1,J2,JKLOC,JCASE)+ZMFMC*ZXPD1(J1)*ZXPD1(J2)
                ENDDO
              ENDDO
!             Covariances of (Pb|divu,T|ps)
              DO J2=1,NFLEV
                DO J1=1,2*NFLEV
                  RHS1(J1,J2,JKLOC,JCASE)=RHS1(J1,J2,JKLOC,JCASE)+ZMFMC*ZXPD1(J1)*ZSPT(J2,JS)
                ENDDO
              ENDDO
              DO J1=1,2*NFLEV
                RHS1(J1,NFLEV+1,JKLOC,JCASE)=RHS1(J1,NFLEV+1,JKLOC,JCASE)+ZMFMC*ZXPD1(J1)*ZSPSP(JS)
              ENDDO
!             Covariances of (T,ps) and cross-covariances of (Pt,TPs)
              DO J2=1,NFLEV
                DO J1=1,NFLEV
                  COVTPS1(J1,J2,JKLOC,JCASE)=COVTPS1(J1,J2,JKLOC,JCASE)+ZMFMC*ZSPT(J1,JS)*ZSPT(J2,JS)
                ENDDO
              ENDDO
              DO J1=1,NFLEV
                COVTPS1(J1,NFLEV+1,JKLOC,JCASE)=COVTPS1(J1,NFLEV+1,JKLOC,JCASE)+ZMFMC*ZSPT(J1,JS)*ZSPSP(JS)
              ENDDO
              DO J2=1,NFLEV
                COVTPS1(NFLEV+1,J2,JKLOC,JCASE)=COVTPS1(NFLEV+1,J2,JKLOC,JCASE)+ZMFMC*ZSPSP(JS)*ZSPT(J2,JS)
              ENDDO
              COVTPS1(NFLEV+1,NFLEV+1,JKLOC,JCASE)=COVTPS1(NFLEV+1,NFLEV+1,JKLOC,JCASE)+ZMFMC*ZSPSP(JS)*ZSPSP(JS)
            ENDIF
          ENDIF
        ENDDO
      ENDDO
!$OMP END PARALLEL DO

      IPTRM=IPTRM+NCPL4M(JM)

    ENDIF

  ENDDO ! JM

ENDDO LOOPCASE

IF (.NOT.(NPRTRK == 1 .AND. NCMP == NCMP_INMEM)) THEN
  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)
  DEALLOCATE(ZSPT  )
  DEALLOCATE(ZSPSP )
ENDIF

IF (MYSETW == MASTERW) THEN
  IF (MYSETC==MASTERC) THEN
    CALL REDUCE(2*NFLEV  ,2*NFLEV  ,NKMP,NCMP,COVPD1,KNUM=NCASES,POUT=COVPD)
    CALL REDUCE(2*NFLEV  ,  NFLEV+1,NKMP,NCMP,RHS1,KNUM=NCASES,POUT=RHS)
    CALL REDUCE(  NFLEV+1,  NFLEV+1,NKMP,NCMP,COVTPS1,KNUM=NCASES,POUT=COVTPS)
  ELSE
    CALL REDUCE(2*NFLEV  ,2*NFLEV  ,NKMP,NCMP,COVPD1)
    CALL REDUCE(2*NFLEV  ,  NFLEV+1,NKMP,NCMP,RHS1)
    CALL REDUCE(  NFLEV+1,  NFLEV+1,NKMP,NCMP,COVTPS1)
  ENDIF
  DEALLOCATE(COVPD1)
  DEALLOCATE(RHS1)
  DEALLOCATE(COVTPS1)
ENDIF

IF (MYSETW == MASTERW .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('EREGPDT>MASTERC',0,ZHOOK_HANDLE_MASTERC)

  ALLOCATE(ZSTPS(NFLEV+1,2*NFLEV))
  ALLOCATE(ZCOVPD_INT   (2*NFLEV  ,2*NFLEV  ))
  ALLOCATE(ZCOVPDTPS_INT(2*NFLEV  ,  NFLEV+1))
  ALLOCATE(ZCOVTPS_INT  (  NFLEV+1,  NFLEV+1))
  IF (MYSETK == MASTERK) THEN
    ALLOCATE(COVPD_INT   (2*NFLEV  ,2*NFLEV  ,0:NSMAX))
    ALLOCATE(COVPDTPS_INT(2*NFLEV  ,  NFLEV+1,0:NSMAX))
    ALLOCATE(COVTPS_INT  (  NFLEV+1,  NFLEV+1,0:NSMAX))
  ENDIF

  IF (NCASES < NFLEV) THEN
    IF (MYSETK == MASTERK) THEN
      WRITE(NULOUT,*) 'eregpdt : correcting ',nflev/ncases+1, ' ill-defined matrices' 
    ENDIF
  ENDIF

  IF (MYPROC == 1) WRITE(NULOUT,*) 'eregpdt: solving n-block (P,div)->T,ps linear regression'

  DO JKLOC=1,NKMP
    JN=MYKSTAR(JKLOC)

    IF (LMODNORM) THEN
      COVTPS(:,:,JKLOC)=COVTPS(:,:,JKLOC)*RWT
      COVPD(:,:,JKLOC)=COVPD(:,:,JKLOC)*RWT
      RHS  (:,:,JKLOC)=RHS  (:,:,JKLOC)*RWT
    ENDIF

    IF (.NOT.LMODDT) THEN

!   normalization of spectral covariances by zink ;
!   this is important only when one is interested
!   by the physical order of magnitude of the covariances ;
!   note that this normalization factor disappears
!   in the balance operator itself.

      COVTPS(:,:,JKLOC)=COVTPS(:,:,JKLOC)/GZINK0(JKLOC)
       COVPD(:,:,JKLOC)= COVPD(:,:,JKLOC)/GZINK0(JKLOC)
         RHS(:,:,JKLOC)=   RHS(:,:,JKLOC)/GZINK0(JKLOC)

    ENDIF

!            1.5 Write cross-cov matrices between (T,Ps) and Pb

    IF (JN == 0) THEN
         ZCOVPD_INT(:,:)=0._JPRB
      ZCOVPDTPS_INT(:,:)=0._JPRB
        ZCOVTPS_INT(:,:)=0._JPRB
    ELSE
         ZCOVPD_INT(:,:)= COVPD(:,:,JKLOC)*                    &
          & (REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*8.0_JPRB*RPI*JN 
      ZCOVPDTPS_INT(:,:)=   RHS(:,:,JKLOC)*                    &
          & (REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*8.0_JPRB*RPI*JN 
        ZCOVTPS_INT(:,:)=COVTPS(:,:,JKLOC)*                    &
          & (REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*8.0_JPRB*RPI*JN 
    ENDIF

    IF (LMODDT) THEN
         ZCOVPD_INT(:,:)=ZCOVPD_INT(:,:)/GZINK0(JKLOC)
      ZCOVPDTPS_INT(:,:)=ZCOVPDTPS_INT(:,:)/GZINK0(JKLOC)
        ZCOVTPS_INT(:,:)=ZCOVTPS_INT(:,:)/GZINK0(JKLOC)
    ENDIF

!            2. Empirical correction for ill-defined cov matrices

    IF (NCASES < NFLEV) THEN
      IF (JN > 0 .AND. JN <= NFLEV/NCASES+1) THEN
        ZSP=0.0_JPRB
        ZSD=0.0_JPRB
        DO JL=1,NFLEV
          ZSP=ZSP+COVPD(JL,JL,JKLOC)/REAL(NFLEV,KIND=JPRB)
          ZSD=ZSD+COVPD(NFLEV+JL,NFLEV+JL,JKLOC)/REAL(NFLEV,KIND=JPRB)
        ENDDO
!       this formula goes to zero as ncases approaches nflev
        ZSP=ZSP*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10.0_JPRB 
        ZSD=ZSD*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10.0_JPRB 
        DO JL=1,NFLEV
          COVPD(JL,JL,JKLOC)=COVPD(JL,JL,JKLOC)+ZSP
          COVPD(NFLEV+JL,NFLEV+JL,JKLOC)=COVPD(NFLEV+JL,NFLEV+JL,JKLOC)+ZSD
        ENDDO
      ENDIF
    ENDIF

!           3. Solve linear regression problem (T,ps)=f(Pb,divu)


    IF (JN==0) THEN
      ZSTPS(:,:)=0._JPRB
    ELSE
      CALL DPOSV('U',2*NFLEV,NFLEV+1,COVPD(1,1,JKLOC),2*NFLEV,RHS(1,1,JKLOC),2*NFLEV,INFO) 
      IF(INFO /= 0)THEN
        WRITE(NULOUT,*) ' DPOSV solver error :'
        IF (INFO < 0) WRITE(NULOUT,*) '    illegal value for arg no.',info
        IF (INFO > 0) WRITE(NULOUT,*) '    non posdef minor matrix no.',info
        WRITE(NULOUT,*) '  at jn=',JN
        CALL ABOR1(' EREGPDT FAILED ON DPOSV SOLVER')
      ENDIF
      ZSTPS(:,:)=TRANSPOSE(RHS(:,:,JKLOC))
    ENDIF

    IF (MYSETK /= MASTERK) THEN
      IDEST=MPE(MYSETW,MASTERK,MASTERC)
      CALL MPL_SEND(ZSTPS,KDEST=IDEST,KTAG=JN,CDSTRING='EREGPDT:') 
      CALL MPL_SEND(ZCOVPD_INT,KDEST=IDEST,KTAG=(NSMAX+1)+JN,CDSTRING='EREGPDT:') 
      CALL MPL_SEND(ZCOVPDTPS_INT,KDEST=IDEST,KTAG=2*(NSMAX+1)+JN,CDSTRING='EREGPDT:') 
      CALL MPL_SEND(ZCOVTPS_INT,KDEST=IDEST,KTAG=3*(NSMAX+1)+JN,CDSTRING='EREGPDT:') 
    ELSE
      STPS(:,:,JN)=ZSTPS(:,:)
      COVPD_INT(:,:,JN)=ZCOVPD_INT(:,:)
      COVPDTPS_INT(:,:,JN)=ZCOVPDTPS_INT(:,:)
      COVTPS_INT(:,:,JN)=ZCOVTPS_INT(:,:)
    ENDIF

  ENDDO ! JKLOC

  IF (MYSETK == MASTERK) THEN
    IF (LHOOK) CALL DR_HOOK('EREGPDT>MASTERK',0,ZHOOK_HANDLE_MASTERK)
    DO JN=0,NSMAX
      IF (NGSETK(JN) /= MYSETK) THEN
        ISRC=MPE(MYSETW,NGSETK(JN),MASTERC)
        CALL MPL_RECV(STPS(:,:,JN),KSOURCE=ISRC,KTAG=JN,CDSTRING='EREGPDT:')
        CALL MPL_RECV(COVPD_INT(:,:,JN),KSOURCE=ISRC,KTAG=(NSMAX+1)+JN,CDSTRING='EREGPDT:')
        CALL MPL_RECV(COVPDTPS_INT(:,:,JN),KSOURCE=ISRC,KTAG=2*(NSMAX+1)+JN,CDSTRING='EREGPDT:')
        CALL MPL_RECV(COVTPS_INT(:,:,JN),KSOURCE=ISRC,KTAG=3*(NSMAX+1)+JN,CDSTRING='EREGPDT:')
      ENDIF
    ENDDO
    IF (LHOOK) CALL DR_HOOK('EREGPDT>MASTERK',1,ZHOOK_HANDLE_MASTERK)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('EREGPDT>MASTERC',1,ZHOOK_HANDLE_MASTERC)

ENDIF ! MYSETW == MASTERW & MYSETC==MASTERC

! Broadcast
IF (LHOOK) CALL DR_HOOK('EREGPDT>BROADCAST',0,ZHOOK_HANDLE_BCAST)
CALL MPL_BROADCAST(STPS,KTAG=0,KROOT=MPE(MASTERW,MASTERK,MASTERC),CDSTRING='EREGPDT:')
IF (LHOOK) CALL DR_HOOK('EREGPDT>BROADCAST',1,ZHOOK_HANDLE_BCAST)

IF (MYSETW==MASTERW .AND. MYSETK==MASTERK .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('EREGPDT>MASTER',0,ZHOOK_HANDLE_MASTER)

  WRITE(NULOUT,*) 'eregpdt: writing covariances'
  OPEN(unit=27,FILE='covtp.xy')
  WRITE(NULOUT,*) '   write average T-Pb covars '
  WRITE(27,*) NFLEV,NFLEV,1,NFLEV,NFLEV,1
  WRITE(27,*) ' ''Pb model level'', ''T model level'',',            &
                  & ' ''average T-Pb covs''' 
  DO JK=1,NFLEV
    WRITE(27,*) (SUM(COVPDTPS_INT(JJ,JK,:)),JJ=NFLEV,1,-1)
  ENDDO
  CLOSE(27)

  OPEN(unit=27,FILE='cortp.xy')
  WRITE(NULOUT,*) '   write average T-Pb correls '
  WRITE(27,*) NFLEV,NFLEV,1,NFLEV,NFLEV,1
  WRITE(27,*) ' ''Pb model level'', ''T model level'',',            &
                  & ' ''average T-Pb cors''' 

  DO JK=1,NFLEV
    WRITE(27,*) (SUM(COVPDTPS_INT(JJ,JK,:))/                        &
             & SQRT(SUM(   COVPD_INT(JJ,JJ,:))*                        &
                  & SUM(  COVTPS_INT(JK,JK,:))),JJ=NFLEV,1,-1) 
  ENDDO
  CLOSE(27)

  OPEN(unit=27,FILE='covpsp.y')
  DO JJ=1,NFLEV
    WRITE(27,*)    JJ ,                                             &
                    & SUM(COVPDTPS_INT(JJ,NFLEV+1,:)) 
  ENDDO
  CLOSE(27)

!            1.75 Write cross-cov matrices between (T,Ps) and divu

  OPEN(unit=27,FILE='covtd.xy')
  WRITE(NULOUT,*) '   write average T-du covars '
  WRITE(27,*) NFLEV,NFLEV,NFLEV,1,1,NFLEV
  WRITE(27,*) ' ''du model level'', ''T model level'',',            &
                  & ' ''average T-du covs''' 
  DO JK=1,NFLEV
    WRITE(27,*) (SUM(COVPDTPS_INT(JJ,JK,:)),                        &
                    & JJ=2*NFLEV,NFLEV+1,-1) 
  ENDDO
  CLOSE(27)

  OPEN(unit=27,FILE='covpsd.y')
        WRITE(27,*) ' ''L27 model level of divu'',                        &
             &              '' covariance (Pa.s-1) '' '
  WRITE(27,*) ' '' covariance Ps/divu '' '
  DO JJ=NFLEV+1,2*NFLEV
    WRITE(27,*)    JJ-NFLEV ,                                       &
     &                           SUM(COVPDTPS_INT(JJ,NFLEV+1,:)) 
  ENDDO
  CLOSE(27)

  IF (LHOOK) CALL DR_HOOK('EREGPDT>MASTER',1,ZHOOK_HANDLE_MASTER)

ENDIF ! MYSETW==MASTERW & MYSETK==MASTERK & MYSETC=MASTERC

IF (LHOOK) CALL DR_HOOK('EREGPDT',1,ZHOOK_HANDLE)

END SUBROUTINE EREGPDT
