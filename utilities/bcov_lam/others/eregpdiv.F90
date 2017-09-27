SUBROUTINE EREGPDIV(NFLEV,NSMAX,NMSMAX,NSPEC2,KMVALUE,KNVALUE,PDJKSTAR,PMAT, &
 & FACT1) 

!     ##########################################################
!
!      Estimate empirical vertical balance matrix pmat
!      by a linear regression between balanced mass Pb and div
!        Convert  Pb = [A].vor
!        Calibrate reglin div = [B].Pb
!              with [B]=[cov(Pb,Pb)]^-1 . [cov(div,Pb)]
!              and [B] restricted to be a vertical nflev x nflev matrix
!              each jkstar : div(n,m) = [B(jkstar)].Pb(n,m)
!
!      Author : J. Derber ECMWF Oct 96
!       Oct 96 F. Bouttier : cleaning
!       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
!       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!
!    Input :
!      fact1  - horizontal balance coeffient (Beta 1)
!    Output :
!      PMAT   - vertical coefficient matrix for creating balanced Div
!     A. Satouri & R. El Khatib 18-Oct-2016 Support for FA
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE BIASFIELD_MOD, ONLY: SPVOR, SPDIV
USE YOMFESTAT, ONLY : MYPROC, NULOUT, RPI, NCASES_INMEM, NSPEC2G, MYSETW, MSETW, &
 & GZINK1, NPROC, MYKSTAR, MASTERW, MASTERK, NKMP, GMF, MYSETC, NCASES, MYCASE, &
 & MYSETK, MPE, NGSETK, NCPL4M, NNMAX, MASTERC, RKSTAR, RUBKSTAR, RLBKSTAR, &
 & NCMP, NCMP_INMEM, LMODDIV, RWT, LMODNORM, LBWRFIX, NPRTRK, LBIASCOR, LSPNORMS
USE REDUCTION_MOD
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV,NSMAX,NMSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN)  :: KMVALUE(NSPEC2), KNVALUE(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: PDJKSTAR
REAL(KIND=JPRB),    INTENT(OUT) :: PMAT(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: FACT1(NSPEC2)

!            fields
REAL(KIND=JPRB), POINTER :: ZSPVOR(:,:)
REAL(KIND=JPRB), POINTER :: ZSPDIV(:,:)
REAL(KIND=JPRB) :: ZSPP(NFLEV,0:NNMAX)
!            statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS(:,:,:)

!            per-file per-k* statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPP1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS1(:,:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZMAT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZHS_INT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS_INT(:,:,:)

! Blas bitwise reporducibility work arrays
REAL(KIND=JPRB), ALLOCATABLE :: ZA(:,:), ZB(:,:)

! new variables used for the bi-Fourier isotropy
! Total wave number
REAL(KIND=JPRB) :: ZKSTAR
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4

INTEGER(KIND=JPIM) :: ILEV,IN,JS,JCASE,JJ,JK,JL,JLEV,IM,JN,JKSTAR
INTEGER(KIND=JPIM) :: INFO, JSETW, JROC, IREQ(2), IPTRM, JM, ISRC, IDEST, ILE
INTEGER(KIND=JPIM) :: JKLOC, JSETK, ICOUNT, IBCAST(NPROC-1)
REAL(KIND=JPRB) :: ZS, ZMFMC, ZDUM(2)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTER
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERK
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERC
REAL(KIND=JPRB) :: ZHOOK_HANDLE_BCAST

#include "abor1.intfb.h"

#include "sufespec.h"
#include "unbiaspec.h"
#include "gathkspec.h"
#include "fespnorms.h"

!     --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EREGPDIV',0,ZHOOK_HANDLE)

IF (MYPROC == 1) WRITE(NULOUT,*) '====> EREGPDIV'

IF (MYSETW == MASTERW) THEN
  ALLOCATE(COVPP1(NFLEV,NFLEV,NKMP,NCMP))
  ALLOCATE(RHS1(NFLEV,NFLEV,NKMP,NCMP))
  IF (MYSETC == MASTERC) THEN
    ALLOCATE(COVPP(NFLEV,NFLEV,NKMP))
    ALLOCATE(RHS(NFLEV,NFLEV,NKMP))
  ENDIF
ENDIF

LOOPCASE : DO JCASE=1,NCMP

!            1.0 Read unbiased increments of vor,div

  IF (MYSETW == MASTERW .AND. MYSETK == MASTERK) THEN
    WRITE(NULOUT,*) 'eregpdiv: reading data, case=',MYCASE(JCASE), ' by C-task ', MYSETC
  ENDIF

  IF (NPRTRK == 1 .AND. JCASE <= NCMP_INMEM) THEN
    ZSPVOR => SPVOR(:,:,JCASE)
    ZSPDIV => SPDIV(:,:,JCASE)
  ELSE
    IF ((NPRTRK > 1 .AND. JCASE == 1) .OR. JCASE == NCMP_INMEM+1 ) THEN
      ALLOCATE(ZSPVOR(NFLEV,NSPEC2))
      ALLOCATE(ZSPDIV(NFLEV,NSPEC2))
    ENDIF
    IF (JCASE <= NCMP_INMEM) THEN
      CALL GATHKSPEC(NFLEV,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV)
    ELSE
      CALL SUFESPEC(NFLEV,NSMAX,NSPEC2,MYCASE(JCASE),PSPVOR=ZSPVOR,PSPDIV=ZSPDIV)
      IF (LSPNORMS) THEN
        CALL FESPNORMS(NFLEV,NSPEC2,JCASE,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,LDSCATTER=.FALSE.)
      ENDIF
      IF (LBIASCOR) THEN
        CALL UNBIASPEC(NFLEV,NSPEC2,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV)
      ENDIF
    ENDIF
  ENDIF

  IF (MYSETW == MASTERW) THEN
    RHS1  (:,:,:,JCASE)=0.0_JPRB
    COVPP1(:,:,:,JCASE)=0.0_JPRB
  ENDIF

!          1.5 Compute (Pb,Pb) and (Pb,div) covariances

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

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKLOC,JN,JS,ZMFMC,JLEV,ILEV,JKSTAR,ZKSTAR)
      DO JKLOC=1,NKMP
        DO JN=0,NCPL4M(JM)-1
          JS=IPTRM+JN
!       --- Summing the jkstar-covariances ---
          JKSTAR=MYKSTAR(JKLOC)
          ZKSTAR=RKSTAR(JS)
          IF (ZKSTAR >= RUBKSTAR(JKSTAR) .AND. ZKSTAR <= RLBKSTAR(JKSTAR)) THEN
            ZMFMC=GMF(JS)
            DO JLEV=1,NFLEV
              DO ILEV=1,NFLEV
                COVPP1(ILEV,JLEV,JKLOC,JCASE)=COVPP1(ILEV,JLEV,JKLOC,JCASE)+ZMFMC*ZSPP(ILEV,JN)*ZSPP(JLEV,JN) 
                RHS1(ILEV,JLEV,JKLOC,JCASE)=RHS1(ILEV,JLEV,JKLOC,JCASE)+ZMFMC*ZSPP(ILEV,JN)*ZSPDIV(JLEV,JS) 
              ENDDO
            ENDDO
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
ENDIF

IF (MYSETW == MASTERW) THEN
  IF (MYSETC == MASTERC) THEN
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,COVPP1,KNUM=NCASES,POUT=COVPP)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,RHS1,KNUM=NCASES,POUT=RHS)
  ELSE
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,COVPP1)
    CALL REDUCE(NFLEV,NFLEV,NKMP,NCMP,RHS1)
  ENDIF
  DEALLOCATE(COVPP1)
  DEALLOCATE(RHS1)
ENDIF

IF (MYSETW == MASTERW .AND. MYSETC == MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('EREGPDIV>MASTERC',0,ZHOOK_HANDLE_MASTERC)

  ALLOCATE(ZMAT(NFLEV,NFLEV))
  ALLOCATE(ZHS_INT(NFLEV,NFLEV))
  IF (MYSETK == MASTERK) ALLOCATE(RHS_INT(NFLEV,NFLEV,0:NSMAX))

  IF (NCASES < NFLEV) THEN
    IF (MYSETK == MASTERK) THEN
      WRITE(NULOUT,*) 'eregpdiv : correcting ',nflev/ncases+1, ' ill-defined matrices' 
    ENDIF
  ENDIF

  IF (LBWRFIX .AND. MOD(NFLEV,2) == 1) THEN
    IF (MYPROC == 1) WRITE(NULOUT,*) 'eregpdiv: BLAS bitwise reproducibility workaround is active' 
    ILE=NFLEV+1
    ALLOCATE(ZA(ILE,ILE),ZB(ILE,ILE))
    ZA(:,:)=0._JPRB
    ZA(ILE,ILE)=1._JPRB
    ZB(:,:)=0._JPRB
  ENDIF

  DO JKLOC=1,NKMP
    JN=MYKSTAR(JKLOC)

    IF (LMODNORM) THEN
      COVPP(:,:,JKLOC)=COVPP(:,:,JKLOC)*RWT
      RHS  (:,:,JKLOC)=RHS  (:,:,JKLOC)*RWT
    ENDIF

    IF (.NOT.LMODDIV) THEN

!   normalization of spectral covariances by zink ;
!   this is important only when one is interested
!   by the physical order of magnitude of the covariances ;
!   note that this normalization factor disappears
!   in the balance operator itself.
!   calculating integrated spectral cross-covariances

      COVPP(:,:,JKLOC)=COVPP(:,:,JKLOC)/GZINK1(JKLOC)
        RHS(:,:,JKLOC)=  RHS(:,:,JKLOC)/GZINK1(JKLOC)
    ENDIF

    ZHS_INT(:,:) = RHS(:,:,JKLOC)* &
     & (REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*8.0_JPRB*RPI*JN 

    IF (LMODDIV) ZHS_INT(:,:)=ZHS_INT(:,:)/GZINK1(JKLOC)

!          2. Empirical correction for ill-defined cov matrices

    IF (NCASES < NFLEV) THEN
      IF (JN > 0 .AND. JN <= NFLEV/NCASES+1) THEN
        ZS=0.0_JPRB
        DO JL=1,NFLEV
          ZS=ZS+COVPP(JL,JL,JKLOC)/REAL(NFLEV,KIND=JPRB)
        ENDDO
!       this formula goes to zero as ncases approaches nflev
        ZS=ZS*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10.0_JPRB
        DO JL=1,NFLEV
          COVPP(JL,JL,JKLOC)=COVPP(JL,JL,JKLOC)+ZS
        ENDDO
      ENDIF
    ENDIF

!         3. Solve linear regression problem div=f(Pb)

    IF (JN==0) THEN
      ZMAT(:,:)=0._JPRB
    ELSE
      IF (LBWRFIX .AND. MOD(NFLEV,2) == 1) THEN
        ZA(1:NFLEV,1:NFLEV)=COVPP(:,:,JKLOC)
        ZB(1:NFLEV,1:NFLEV)=RHS(:,:,JKLOC)
        CALL DPOSV('U',ILE,ILE,ZA,ILE,ZB,ILE,INFO)
        RHS(:,:,JKLOC)=ZB(1:NFLEV,1:NFLEV)
      ELSE
        CALL DPOSV('U',NFLEV,NFLEV,COVPP(1,1,JKLOC),NFLEV,RHS(1,1,JKLOC),NFLEV,INFO) 
      ENDIF
      IF (INFO /= 0) THEN
        WRITE(NULOUT,*) ' DPOSV solver error :'
        IF (INFO < 0) WRITE(NULOUT,*) '    illegal value for arg no.',info
        IF (INFO > 0) WRITE(NULOUT,*) '    non posdef minor matrix no.',info
        CALL ABOR1(' EREGPDIV FAILED ON DPOSV SOLVER')
      ENDIF
      ZMAT(:,:)=TRANSPOSE(RHS(:,:,JKLOC)) 
    ENDIF

    IF (MYSETK /= MASTERK) THEN
      IDEST=MPE(MYSETW,MASTERK,MASTERC)
      CALL MPL_SEND(ZMAT,KDEST=IDEST,KTAG=JN,CDSTRING='EREGPDIV:') 
      CALL MPL_SEND(ZHS_INT,KDEST=IDEST,KTAG=(NSMAX+1)+JN,CDSTRING='EREGPDIV:') 
    ELSE
      PMAT(:,:,JN)=ZMAT(:,:)
      RHS_INT(:,:,JN)=ZHS_INT(:,:)
    ENDIF

  ENDDO ! JKLOC

  IF (MYSETK == MASTERK) THEN
    IF (LHOOK) CALL DR_HOOK('EREGPDIV>MASTERK',0,ZHOOK_HANDLE_MASTERK)
    DO JN=0,NSMAX
      IF (NGSETK(JN) /= MYSETK) THEN
        ISRC=MPE(MYSETW,NGSETK(JN),MASTERC)
        CALL MPL_RECV(PMAT(:,:,JN),KSOURCE=ISRC,KTAG=JN,CDSTRING='EREGPDIV:')
        CALL MPL_RECV(RHS_INT(:,:,JN),KSOURCE=ISRC,KTAG=(NSMAX+1)+JN,CDSTRING='EREGPDIV:')
      ENDIF
    ENDDO
    IF (LHOOK) CALL DR_HOOK('EREGPDIV>MASTERK',1,ZHOOK_HANDLE_MASTERK)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('EREGPDIV>MASTERC',1,ZHOOK_HANDLE_MASTERC)

ENDIF ! MYSETW==MASTERW .AND. MYSETC==MASTERC

! Broadcast 
IF (LHOOK) CALL DR_HOOK('EREGPDIV>BROADCAST',0,ZHOOK_HANDLE_BCAST)
CALL MPL_BROADCAST(PMAT,KTAG=0,KROOT=MPE(MASTERW,MASTERK,MASTERC),CDSTRING='EREGPDIV:')
IF (LHOOK) CALL DR_HOOK('EREGPDIV>BROADCAST',1,ZHOOK_HANDLE_BCAST)

IF (MYSETW==MASTERW .AND. MYSETK==MASTERK .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('EREGPDIV>MASTER',0,ZHOOK_HANDLE_MASTER)

! writing the total cross-covariance matrix
  OPEN(UNIT=27,FILE='covdp.xy')
  WRITE(27,*) NFLEV,NFLEV,1,NFLEV,NFLEV,1
  WRITE(27,*) ' ''Pb model level'',''Div model level'', ',          &
                  & ' ''Div - Pb total covs''' 
  DO JK=1,NFLEV
    WRITE(27,*) (  SUM(  RHS_INT(JJ,JK,:)) ,                        &
                    & JJ=NFLEV,1,-1) 
  ENDDO
  CLOSE(27)

  WRITE(NULOUT,*) 'eregpdiv: end'

  IF (LHOOK) CALL DR_HOOK('EREGPDIV>MASTER',1,ZHOOK_HANDLE_MASTER)

ENDIF ! MYSETW==MASTERW & MYSETK==MASTERK & MYSETC==MASTERC

IF (LHOOK) CALL DR_HOOK('EREGPDIV',1,ZHOOK_HANDLE)

END SUBROUTINE EREGPDIV
