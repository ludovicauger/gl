SUBROUTINE EREGPDTQ(NFLEV,NSMAX,NMSMAX,NSPEC2,KMVALUE,KNVALUE,PDJKSTAR, &
 & SQ,STPS,SDIV,FACT1) 

!     #############################################################
!
!      Estimate empirical vertical balance matrix pmat
!      by a linear regression between (Pb, divu, Tpsu) and q
!        Convert  Pb = [A].vor
!        Convert  divu = div - [B].Pb
!        Convert (T,ps)u = (T,Ps) - [C|D] [ Pb   ]
!                                         [ divu ]
!        Calibrate reglin q = [E|F|G] [ Pb   ]
!                                     [ divu ]
!                                     [ Tpsu ]
!              with the usual reglin formula and E,F,G restricted to be
!              vertical nflev x nflev(+1) matrices for each jkstar :
!      q(n,m) = [E(jkstar)].Pb(n,m) + [F(jkstar)].divu(n,m)+ [G(jkstar)]
!      Actually sq is the set of block matrices [E|F|G], (nflev) x (3*nf
!
!      Author : J. Derber ECMWF Oct 96
!      January 98 L.Berre : adaptation of regpdt for humidity
!      May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!
!    Input :
!      fact1    - horizontal balance coeffient (Beta 1)
!      sdiv,stps- vertical coeff matrix to define balanced div and T,lnP
!    Output :
!      sq     - vertical coefficient matrix for creating balanced q
!     --------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE BIASFIELD_MOD, ONLY: SPVOR, SPDIV, SPT, SPQ, SPSP
USE YOMFESTAT, ONLY : MYPROC, NULOUT, RPI, NCASES_INMEM, NSPEC2G, MYSETW, MSETW, &
 & GZINK0, NPROC, MYKSTAR, MASTERW, MASTERK, NKMP, GMF, MYSETC, NCASES, MYCASE, &
 & MYSETK, MPE, NGSETK, NESM0, NCPL4M, NNMAX, MASTERC, RKSTAR, RUBKSTAR, RLBKSTAR, &
 & NCMP, NCMP_INMEM, LMODDTQ, RWT, LMODNORM, LBWRFIX, NPRTRK
USE REDUCTION_MOD
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV,NSMAX,NMSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN)  :: KMVALUE(NSPEC2), KNVALUE(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: PDJKSTAR
REAL(KIND=JPRB),    INTENT(OUT) :: SQ(  NFLEV  ,3*NFLEV+1,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: STPS(NFLEV+1,2*NFLEV  ,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: SDIV(NFLEV,    NFLEV,  0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: FACT1(NSPEC2)

!            fields
REAL(KIND=JPRB), POINTER :: ZSPVOR(:,:)
REAL(KIND=JPRB), POINTER :: ZSPT  (:,:)
REAL(KIND=JPRB), POINTER :: ZSPDIV(:,:)
REAL(KIND=JPRB), POINTER :: ZSPQ  (:,:)
REAL(KIND=JPRB), POINTER :: ZSPSP(:)
REAL(KIND=JPRB) :: ZSPP(NFLEV,0:NNMAX)
!            statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPDT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS(:,:,:)

!            per-file per-k* statistics
REAL(KIND=JPRB), ALLOCATABLE :: COVPDT1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RHS1(:,:,:,:)

!            isotropically integrated statistics
REAL(KIND=JPRB), ALLOCATABLE :: RHS_INT(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZSQ(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZRHS_INT(:,:)
! Blas bitwise reporducibility work arrays
REAL(KIND=JPRB), ALLOCATABLE :: ZA(:,:), ZB(:,:)

REAL(KIND=JPRB) :: ZXPD1(3*NFLEV+1)
! new variables used for the bi-Fourier isotropy
! Total wave number
REAL(KIND=JPRB) :: ZKSTAR
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4
REAL(KIND=JPRB) :: ZVECT0(NFLEV), ZVECT1(NFLEV), ZVECT2(NFLEV), ZVECT3(NFLEV)
INTEGER(KIND=JPIM) :: IKSTAR,IN,JS,J1,J2,JCASE,JJ,JK,JKSTAR,JL,IM,JN, JLEV
INTEGER(KIND=JPIM) :: INFO, IKSTARP1, IFLEVP1, IFLEVX2, IFLEVX3, IFLEVX3P1
INTEGER(KIND=JPIM) :: JSETW, JROC, IREQ(2), IPTRM, JM, ISRC, IDEST, ILE
INTEGER(KIND=JPIM) :: JKLOC, JSETK, ICOUNT, IBCAST(NPROC-1)
REAL(KIND=JPRB) :: ZSD, ZSP, ZST, ZALFA, Z1MALFA, ZMFMC
REAL(KIND=JPRB) :: ZDUM(2)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MATMUL
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTER
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERK
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MASTERC
REAL(KIND=JPRB) :: ZHOOK_HANDLE_BCAST

#include "abor1.intfb.h"

#include "sufespecg1.h"
#include "unbiaspec.h"
#include "gathkspec.h"

!     --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EREGPDTQ',0,ZHOOK_HANDLE)

IF (MYPROC == 1) WRITE(NULOUT,*) '====> EREGPDTQ: computing (P|div|Tps,q) covariances'

IFLEVP1=NFLEV+1
IFLEVX2=2*NFLEV
IFLEVX3=3*NFLEV
IFLEVX3P1=3*NFLEV+1

IF (MYSETW == MASTERW) THEN
  ALLOCATE(COVPDT1(3*NFLEV+1,3*NFLEV+1,NKMP,NCMP))
  ALLOCATE(RHS1   (3*NFLEV+1,  NFLEV  ,NKMP,NCMP))
  IF (MYSETC == MASTERC) THEN
    ALLOCATE(COVPDT(3*NFLEV+1,3*NFLEV+1,NKMP))
    ALLOCATE(RHS   (3*NFLEV+1,  NFLEV  ,NKMP))
  ENDIF
ENDIF

LOOPCASE : DO JCASE=1,NCMP


!            1.0 Read unbiased increments of vor,div,T,sp

  IF (MYSETW == MASTERW .AND. MYSETK == MASTERK) THEN
    WRITE(NULOUT,*) 'regpdtq: reading data, case=',MYCASE(JCASE), ' by C-task ', MYSETC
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
      CALL SUFESPECG1(NFLEV,NSMAX,NSPEC2,MYCASE(JCASE),PSPVOR=ZSPVOR, &
       & PSPDIV=ZSPDIV,PSPT=ZSPT,PSPQ=ZSPQ,PSPSP=ZSPSP) 
      CALL UNBIASPEC(NFLEV,NSPEC2,PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PSPT=ZSPT, &
       & PSPQ=ZSPQ,PSPSP=ZSPSP) 
    ENDIF
  ENDIF

  IF (MYSETW == MASTERW) THEN
    COVPDT1(:,:,:,JCASE)=0.0_JPRB
    RHS1   (:,:,:,JCASE)=0.0_JPRB
  ENDIF
!          1.5 Compute (Pb|divu|Tpsu,Pb|divu|Tpsu) and (q,PB|divu|Tpsu)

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

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKLOC,JN,JS,ZMFMC,J1, &
!$OMP & J2,IKSTAR,IKSTARP1,ZVECT0,ZVECT1,ZVECT2,ZVECT3,ZXPD1,ZALFA,Z1MALFA, &
!$OMP & ZKSTAR,JKSTAR,ZHOOK_HANDLE_MATMUL)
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
!             Build 2 vectors of (Pb,divu,Tps)
              ZXPD1(1:NFLEV)=ZSPP(:,JN)
              IF (( IKSTAR < NSMAX ).AND.( IKSTAR /= 0 )) THEN

                ZALFA=(ZKSTAR-REAL(IKSTAR,KIND=JPRB))
                Z1MALFA=1.0_JPRB-ZALFA
                IKSTARP1=IKSTAR+1

                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',0,ZHOOK_HANDLE_MATMUL)
                ZVECT0(:)=MATMUL(SDIV(:,:,IKSTAR),ZSPP(:,JN))
                ZVECT1(:)=MATMUL(SDIV(:,:,IKSTARP1),ZSPP(:,JN))
                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',1,ZHOOK_HANDLE_MATMUL)

                ZXPD1(IFLEVP1:IFLEVX2)=ZSPDIV(:,JS)-Z1MALFA*ZVECT0(:)-ZALFA*ZVECT1(:)

                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',0,ZHOOK_HANDLE_MATMUL)
                ZVECT0(:)=MATMUL(STPS(1:NFLEV,1:NFLEV,IKSTAR),ZSPP(:,JN))
                ZVECT1(:)=MATMUL(STPS(1:NFLEV,1:NFLEV,IKSTARP1),ZSPP(:,JN))
                ZVECT2(:)=MATMUL(STPS(1:NFLEV,IFLEVP1:IFLEVX2,IKSTAR),ZXPD1(IFLEVP1:IFLEVX2))
                ZVECT3(:)=MATMUL(STPS(1:NFLEV,IFLEVP1:IFLEVX2,IKSTARP1),ZXPD1(IFLEVP1:IFLEVX2))
                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',1,ZHOOK_HANDLE_MATMUL)

                ZXPD1(IFLEVX2+1:IFLEVX3)=ZSPT(:,JS)                    &
                 & -Z1MALFA*ZVECT0(:)-ZALFA*ZVECT1(:)-Z1MALFA*ZVECT2(:)-ZALFA*ZVECT3(:)

                ZXPD1(IFLEVX3P1)=ZSPSP(JS)                                             &
                 & -Z1MALFA*SUM( STPS(IFLEVP1,1:NFLEV,IKSTAR  )*ZSPP(:,JN) )            &
                 & -  ZALFA*SUM( STPS(IFLEVP1,1:NFLEV,IKSTARP1)*ZSPP(:,JN) )            &
                 & -Z1MALFA*SUM( STPS(IFLEVP1,IFLEVP1:IFLEVX2,IKSTAR  )*ZXPD1(IFLEVP1:IFLEVX2) )  &
                 & -  ZALFA*SUM( STPS(IFLEVP1,IFLEVP1:IFLEVX2,IKSTARP1)*ZXPD1(IFLEVP1:IFLEVX2) ) 

              ELSE

                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',0,ZHOOK_HANDLE_MATMUL)
                ZVECT0(:)=MATMUL(SDIV(:,:,IKSTAR),ZSPP(:,JN))
                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',1,ZHOOK_HANDLE_MATMUL)

                ZXPD1(IFLEVP1:IFLEVX2)=ZSPDIV(:,JS)-ZVECT0(:)

                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',0,ZHOOK_HANDLE_MATMUL)
                ZVECT0(:)=MATMUL(STPS(1:NFLEV,1:NFLEV        ,IKSTAR),ZSPP(:,JN))
                ZVECT1(:)=MATMUL(STPS(1:NFLEV,IFLEVP1:IFLEVX2,IKSTAR),ZXPD1(IFLEVP1:IFLEVX2))
                IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MATMUL',1,ZHOOK_HANDLE_MATMUL)

                ZXPD1(IFLEVX2+1:IFLEVX3)=ZSPT(:,JS)-ZVECT0(:)-ZVECT1(:)                  

                ZXPD1(IFLEVX3P1)=ZSPSP(JS)                                          &
                 & -SUM(STPS(IFLEVP1,1:NFLEV        ,IKSTAR)*ZSPP(:,JN))            &
                 & -SUM(STPS(IFLEVP1,IFLEVP1:IFLEVX2,IKSTAR)*ZXPD1(IFLEVP1:IFLEVX2)) 
  
              ENDIF
!         --- Summing the jkstar-covariances ---
              ZMFMC=GMF(JS)
              DO J2=1,IFLEVX3P1
                DO J1=1,IFLEVX3P1
                  COVPDT1(J1,J2,JKLOC,JCASE)=COVPDT1(J1,J2,JKLOC,JCASE)+ZMFMC*ZXPD1(J1)*ZXPD1(J2)
                ENDDO
              ENDDO
              DO J2=1,NFLEV
                DO J1=1,IFLEVX3P1
                  RHS1(J1,J2,JKLOC,JCASE)=RHS1(J1,J2,JKLOC,JCASE)+ZMFMC*ZXPD1(J1)*ZSPQ(J2,JS) 
                ENDDO
              ENDDO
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
  DEALLOCATE(ZSPQ  )
  DEALLOCATE(ZSPSP )
ENDIF

IF (MYSETW == MASTERW) THEN
  IF ( MYSETC==MASTERC) THEN
    CALL REDUCE(COVPDT1,KNUM=NCASES,POUT=COVPDT)
    CALL REDUCE(RHS1,KNUM=NCASES,POUT=RHS)
  ELSE
    CALL REDUCE(COVPDT1)
    CALL REDUCE(RHS1)
  ENDIF
  DEALLOCATE(COVPDT1)
  DEALLOCATE(RHS1)
ENDIF

IF (MYSETW == MASTERW .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MASTERC',0,ZHOOK_HANDLE_MASTERC)

  ALLOCATE(ZSQ(NFLEV,3*NFLEV+1))
  ALLOCATE(ZRHS_INT(3*NFLEV+1,NFLEV))
  IF (MYSETK == MASTERK) THEN
    ALLOCATE(RHS_INT(3*NFLEV+1,NFLEV,0:NSMAX))
  ENDIF

  IF (NCASES < NFLEV) THEN
    IF (MYPROC == 1) THEN
      WRITE(NULOUT,*) 'regpdtq : correcting ',nflev/ncases+1, ' ill-defined matrices' 
    ENDIF
  ENDIF

  IF (MYPROC == 1) WRITE(NULOUT,*) 'regpdtq: solving n-block (P,div,Tps)->q linear regression' 

  IF (LBWRFIX .AND. MOD(IFLEVX3P1,2) == 1) THEN
    IF (MYPROC == 1) WRITE(NULOUT,*) 'regpdtq: BLAS bitwise reproducibility workaround is active' 
    ILE=IFLEVX3P1+1
    ALLOCATE(ZA(ILE,ILE),ZB(ILE,NFLEV))
    ZA(:,:)=0._JPRB
    ZA(ILE,ILE)=1._JPRB
    ZB(:,:)=0._JPRB
  ENDIF

  DO JKLOC=1,NKMP
    JN=MYKSTAR(JKLOC)

    IF (LMODNORM) THEN
      COVPDT(:,:,JKLOC)=COVPDT(:,:,JKLOC)*RWT
      RHS  (:,:,JKLOC)=RHS  (:,:,JKLOC)*RWT
    ENDIF

    IF (.NOT.LMODDTQ) THEN

!   normalization of spectral covariances by zink ;
!   this is important only when one is interested
!   by the physical order of magnitude of the covariances ;
!   note that this normalization factor disappears
!   in the balance operator itself.
!   calculating integrated spectral cross-covariances

      COVPDT(:,:,JKLOC)= COVPDT(:,:,JKLOC)/GZINK0(JKLOC)
         RHS(:,:,JKLOC)=    RHS(:,:,JKLOC)/GZINK0(JKLOC)
    ENDIF

!          1.5 Writing total cross-covariance matrices

    ZRHS_INT(:,:) = RHS(:,:,JKLOC)* &
     & (REAL(NMSMAX,KIND=JPRB)/REAL(NSMAX,KIND=JPRB))*8.0_JPRB*RPI*JN 

    IF (LMODDTQ) ZRHS_INT(:,:)=ZRHS_INT(:,:)/GZINK0(JKLOC)

!            2. Empirical correction for ill-defined cov matrices

    IF (NCASES < NFLEV) THEN
      IF (JN > 0 .AND. JN <= NFLEV/NCASES+1) THEN
        ZSP=0.0_JPRB
        ZSD=0.0_JPRB
        ZST=0.0_JPRB
        DO JL=1,NFLEV
          ZSP=ZSP+COVPDT(JL,JL,JKLOC)/REAL(NFLEV,KIND=JPRB)
          ZSD=ZSD+COVPDT(NFLEV+JL,NFLEV+JL,JKLOC)/REAL(NFLEV,KIND=JPRB)
          ZST=ZST+COVPDT(IFLEVX2+JL,IFLEVX2+JL,JKLOC)/REAL(NFLEV+1,KIND=JPRB) 
        ENDDO
        ZST=ZST+COVPDT(IFLEVX3P1 ,IFLEVX3P1 ,JKLOC)/REAL(NFLEV+1,KIND=JPRB) 
!       this formula goes to zero as ncases approaches nflev
        ZSP=ZSP*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10.0_JPRB 
        ZSD=ZSD*REAL(NFLEV-NCASES,KIND=JPRB)/REAL(NFLEV*NCASES,KIND=JPRB)/10.0_JPRB 
        ZST=ZST*REAL(NFLEV+1-NCASES,KIND=JPRB)/REAL((NFLEV+1)*NCASES,KIND=JPRB)/10.0_JPRB 
        DO JL=1,NFLEV
          COVPDT(JL,JL,JKLOC)=COVPDT(JL,JL,JKLOC)+ZSP
          COVPDT(NFLEV+JL,NFLEV+JL,JKLOC)=COVPDT(NFLEV+JL,NFLEV+JL,JKLOC)+ZSD 
          COVPDT(IFLEVX2+JL,IFLEVX2+JL,JKLOC)=COVPDT(IFLEVX2+JL,IFLEVX2+JL,JKLOC)+ZST 
        ENDDO
        COVPDT(IFLEVX3P1,IFLEVX3P1,JKLOC)=COVPDT(IFLEVX3P1,IFLEVX3P1,JKLOC)+ZST 
      ENDIF
    ENDIF

!           3. Solve linear regression problem (q)=f(Pb,divu,Tpsu)

    IF (JN==0) THEN
      ZSQ(:,:)=0._JPRB
    ELSE
      IF (LBWRFIX .AND. MOD(IFLEVX3P1,2) == 1) THEN
        ZA(1:IFLEVX3P1,1:IFLEVX3P1)=COVPDT(:,:,JKLOC)
        ZB(1:IFLEVX3P1,:)=RHS(:,:,JKLOC)
        CALL DPOSV('U',ILE,NFLEV,ZA,ILE,ZB,ILE,INFO)
        RHS(:,:,JKLOC)=ZB(1:IFLEVX3P1,:)
      ELSE
        CALL DPOSV('U',IFLEVX3P1,NFLEV,COVPDT(1,1,JKLOC),IFLEVX3P1,RHS(1,1,JKLOC),IFLEVX3P1,INFO)
      ENDIF
      IF (INFO /= 0) THEN
        WRITE(NULOUT,*) ' DPOSV solver error :'
        IF (INFO < 0) WRITE(NULOUT,*) '    illegal value for arg no.',INFO
        IF (INFO > 0) WRITE(NULOUT,*) '    non posdef minor matrix no.',INFO
        WRITE(NULOUT,*) '  at jn=',JN
        CALL ABOR1(' EREGPDTQ FAILED ON DPOSV SOLVER')
      ENDIF
      ZSQ(:,:)=TRANSPOSE(RHS(:,:,JKLOC))
    ENDIF

    IF (MYSETK /= MASTERK) THEN
      IDEST=MPE(MYSETW,MASTERK,MASTERC)
      CALL MPL_SEND(ZSQ,KDEST=IDEST,KTAG=JN,CDSTRING='EREGPDTQ:') 
      CALL MPL_SEND(ZRHS_INT,KDEST=IDEST,KTAG=(NSMAX+1)+JN,CDSTRING='EREGPDTQ:') 
    ELSE
      SQ(:,:,JN)=ZSQ(:,:)
      RHS_INT(:,:,JN)=ZRHS_INT(:,:)
    ENDIF

  ENDDO ! JKLOC

  IF (MYSETK == MASTERK) THEN
    IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MASTERK',0,ZHOOK_HANDLE_MASTERK)
    DO JN=0,NSMAX
      IF (NGSETK(JN) /= MYSETK) THEN
        ISRC=MPE(MYSETW,NGSETK(JN),MASTERC)
        CALL MPL_RECV(SQ(:,:,JN),KSOURCE=ISRC,KTAG=JN,CDSTRING='EREGPDTQ:')
        CALL MPL_RECV(RHS_INT(:,:,JN),KSOURCE=ISRC,KTAG=(NSMAX+1)+JN,CDSTRING='EREGPDTQ:')
      ENDIF
    ENDDO
    IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MASTERK',1,ZHOOK_HANDLE_MASTERK)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MASTERC',1,ZHOOK_HANDLE_MASTERC)

ENDIF ! MYSETW == MASTERW & MYSETC==MASTERC

! Broadcast
IF (LHOOK) CALL DR_HOOK('EREGPDTQ>BROADCAST',0,ZHOOK_HANDLE_BCAST)
CALL MPL_BROADCAST(SQ,KTAG=0,KROOT=MPE(MASTERW,MASTERK,MASTERC),CDSTRING='EREGPDTQ:')
IF (LHOOK) CALL DR_HOOK('EREGPDTQ>BROADCAST',1,ZHOOK_HANDLE_BCAST)

IF (MYSETW==MASTERW .AND. MYSETK==MASTERK .AND. MYSETC==MASTERC) THEN

  IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MASTER',0,ZHOOK_HANDLE_MASTER)

! writing the total cross-covariance matrix
  WRITE(NULOUT,*) 'regpdtq: writing covariances'
  OPEN(unit=27,FILE='covqp.xy')
  WRITE(27,*) NFLEV,NFLEV,1,NFLEV,NFLEV,1
  WRITE(27,*) ' ''Pb model level'',''q model level'', ',            &
                    & ' ''q - Pb total covs''' 
  DO JK=1,NFLEV
    WRITE(27,*) (  SUM(  RHS_INT(JJ,JK,:)) ,                        &
                    & JJ=NFLEV,1,-1) 
  ENDDO
  CLOSE(27)

! writing the total cross-covariance matrix
  OPEN(unit=27,FILE='covqd.xy')
  WRITE(27,*) NFLEV,NFLEV,1,NFLEV,NFLEV,1
  WRITE(27,*) ' ''divu model level'',''q model level'', ',          &
                    & ' ''q - divu total covs''' 
  DO JK=1,NFLEV
    WRITE(27,*) (  SUM(  RHS_INT(JJ,JK,:)) ,                        &
                    & JJ=IFLEVX2,NFLEV+1,-1) 
  ENDDO
  CLOSE(27)

! writing the total cross-covariance matrix
  OPEN(unit=27,FILE='covqt.xy')
  WRITE(27,*) NFLEV,NFLEV,1,NFLEV,NFLEV,1
  WRITE(27,*) ' ''Tu model level'',''q model level'', ',            &
                    & ' ''q - Tu total covs''' 
  DO JK=1,NFLEV
    WRITE(27,*) (  SUM(  RHS_INT(JJ,JK,:)) ,                        &
                    & JJ=IFLEVX3,IFLEVX2+1,-1) 
  ENDDO
  CLOSE(27)

  IF (LHOOK) CALL DR_HOOK('EREGPDTQ>MASTER',1,ZHOOK_HANDLE_MASTER)

ENDIF ! MYSETW==MASTERW & MYSETK==MASTERK & MYSETC==MASTERC

IF (LHOOK) CALL DR_HOOK('EREGPDTQ',1,ZHOOK_HANDLE)

END SUBROUTINE EREGPDTQ
