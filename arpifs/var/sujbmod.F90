SUBROUTINE SUJBMOD(CDJBTYPE,KPRT,PCOVTPS,PCOVP,KLEV,KNUMB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMJG    , ONLY : LMOCV    ,NBMOCV   ,FP2TPS   ,FMOCVV   ,&
            &FMOCVD   ,FMOCVP   ,FMOCVQ   ,MAPMOCV
USE YOMLUN   , ONLY : NULOUT   ,NULTMP
USE YOMGEM   , ONLY : VBH      ,VAH      ,NBDYSZ   ,VP00
USE YOMDYN   , ONLY : NLOSP
USE YOMLAP   , ONLY : RLAPDI
USE YOMCST   , ONLY : RPI
USE YOMGC    , ONLY : GELAT

#ifdef DOC
!**** *SUJBMOD* - Prepare correlation modification for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUJBMOD
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level
!                          In : PCOVx   = covariances for parameter x

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-02-07 F.Bouttier : write original
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KNUMB


!        Arguments
CHARACTER*10, INTENT(IN) :: CDJBTYPE
INTEGER_M, INTENT(IN) :: KPRT
REAL_B :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),PCOVP(KLEV,KLEV,0:KNUMB-1)
!        Temporary local variables
REAL_B, ALLOCATABLE :: ZMAT(:,:),ZCORD(:)   ! GSA matrix,coordinates
CHARACTER CLID*10,CLCOM*70                ! ID and comment of file
REAL_B, ALLOCATABLE :: ZVAR(:)              ! matrix variances
REAL_B, ALLOCATABLE :: ZVE(:,:),ZVA(:)   ! general-purpose eigvecs and vals
REAL_B :: ZCV(KLEV,KLEV),ZVARCV(KLEV)    ! target Cv matrix on model levels
REAL_B :: ZPRESF(KLEV),ZPRESH(0:KLEV) ! pressures to interpolate to
REAL_B :: ZMOCTPS(KLEV+1,KLEV+1)          ! new (T,ps) correlations
REAL_B :: ZMOCP(KLEV,KLEV),ZSTDPN(KLEV)  ! new mass correlations and stdev
REAL_B :: ZMOCV(KLEV,KLEV)                ! new vor/div correlations
REAL_B :: ZCORP(KLEV,KLEV),ZSTDP(KLEV)   ! old P correlations and stdev
REAL_B :: ZCORV(KLEV,KLEV),ZSTDV(KLEV)   ! old V/D correlations and stdev
REAL_B :: ZPP(KLEV,KLEV),ZDP(KLEV)       ! eigvect and vals of old P cors
REAL_B :: ZPV(KLEV,KLEV),ZDV(KLEV)       ! eigvect and vals of old V cors
REAL_B :: ZQP(KLEV,KLEV),ZEP(KLEV)       ! eigvect and vals of new P cors
REAL_B :: ZQV(KLEV,KLEV),ZEV(KLEV)       ! eigvect and vals of new V cors
REAL_B :: ZXX(KLEV,KLEV),ZWK(2*KLEV)     ! work arrays
REAL_B :: ZCORTPS(KLEV+1,KLEV+1),ZSTPS(KLEV+1)  ! old T,ps corr and stdev
!       Specific data for (T,Ps)->(P) conversion
REAL_B :: ZSIG(KLEV,KLEV+1),ZTM(KLEV+1,KLEV),Z2LNPS
!       Specific data for covariance interpolation
REAL_B :: ZLAMBDA(NBDYSZ),ZLAMB(100),ZDIST(100)
INTEGER_M :: IBUF(1)
REAL_B :: ZTARGP(KLEV,KLEV),ZTARGV(KLEV,KLEV)   ! Interpolated cors
!       Data for diagnostics
REAL_B :: ZBUFPP(KLEV,KLEV),ZBUFTP(KLEV+1,KLEV)
REAL_B :: ZBUFTT(KLEV+1,KLEV+1)
CHARACTER CLAMB*6,CLTAG*2

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICHKWD, IDATE, IDIM1, IDIM2, IDUMMY, IFLEV,&
             &ILENDEF, INBMAT, INBSET, IORIG, IPAR1, IPAR2, &
             &ITIME, ITYPDI1, ITYPDI2, ITYPDIST, ITYPMAT, &
             &IWEIGHT, J1, J2, JI, JJ, JK, JMAT

!     LOCAL REAL SCALARS
REAL_B :: ZCMAX, ZDET, ZDIFF, ZDIS, ZDMX, ZDUMMY1,&
          &ZDUMMY2, ZEPS, ZL, ZLAEXT, ZLAINT, ZLAT, &
          &ZMAX, ZREDUC, ZVMI, ZZ, ZZZ

!     -----------------------------------------------------------------

!        0. Preliminary processing

WRITE(NULOUT,*) 'SUJBMOD: Initializing Jb Cv modification, ',&
                &'config=',CDJBTYPE
IF (.NOT.LMOCV) THEN
  WRITE(NULOUT,*) ' (No Jb modification is currently active)'
! at least allocate mapmocv to avoid later subscript violations
  ALLOCATE(MAPMOCV(NBDYSZ))
  WRITE(NULOUT,9990) 'MAPMOCV  ',SIZE(MAPMOCV),SHAPE(MAPMOCV)
  RETURN
ELSEIF ((CDJBTYPE == 'NONSEP93').AND.LMOCV) THEN
  WRITE(NULOUT,*) ' Jb modification : vertical correlations',&
   &' in the tropics'
  IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
   &CALL ABOR1('BAD INTERFACE TO SUJBMOD')
ELSE
  CALL ABOR1('Unknown Jb modification config')
ENDIF
!    ------------------------------------------------------------------

!    1. Read, check and interpolate correction data (should be done in SUJBDAT)

!        1.1 Read data from ad hoc files (should be standard format)

!     Is there such a thing as a Lars-proof code ?
!     Let us try this...
IFLEV=NFLEVG
IF(CDJBTYPE == 'NONSEP93') THEN

!         GSA file header
  WRITE(NULOUT,*) ' Read tropical covariances GSA matrix:'
  OPEN(NULTMP,FILE='tmntrop.cv',FORM='unformatted')
  READ(NULTMP) CLID
  WRITE(NULOUT,*) 'GSA ID=',CLID
  IF((CLID /= 'tmntrop').and.(CLID /= 'tmntropav'))&
   &CALL ABOR1('Bad ID in GSA file')
  READ(NULTMP) CLCOM
  WRITE(NULOUT,*) ' Description : ',CLCOM
  READ(NULTMP) IORIG,IDATE,ITIME,INBSET

!         GSA set header : vertical level definition
  READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ITYPDIST,ILENDEF
!       We expect a single vertical covariance matrix
  IF (ILENDEF /= 0) CALL ABOR1('Bad def list length in GSA file')
  READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF ((IDIM1 /= IDIM2).OR.(IPAR1 /= IPAR2)&
   &.OR.(ITYPDI1 /= ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')
  IF (((IPAR1 == 1).OR.(IPAR1 == 2)).AND.(ITYPMAT /= 1))&
   &CALL ABOR1('For T we need covariances not correls')
  WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
  IF(IDIM1 <= 0) CALL ABOR1(' Bad matrix dimensions')
  ALLOCATE(ZCORD(IDIM1),ZMAT(IDIM1,IDIM1))
!      Both distributions are supposedly equal
  READ(NULTMP) (ZCORD(JJ),JJ=1,IDIM1)
  READ(NULTMP) (ZCORD(JJ),JJ=1,IDIM1)
  IF(ITYPDI1 == 1)THEN
    WRITE(NULOUT,*) ' Matrix is on pressure levels'
    IF(KPRT >= 1) WRITE(NULOUT,*) ' Matrix input p-levs=',ZCORD(:)
  ELSEIF(ITYPDI1 == 2)THEN
    WRITE(NULOUT,*) ' Matrix is on ECMWF L31 model levels'
    IF(KPRT >= 1) WRITE(NULOUT,*) ' Matrix levs=',ZCORD(:)
    IF(ABS(ZCORD(IDIM1)) > 1.E-5_JPRB)&
     &CALL ABOR1('ERROR last level should be surface for lnps')
    IF(IDIM1 /= NFLEVG+1)&
     &CALL ABOR1('ERROR L31 covs only implemented for L31 model')
  ENDIF

!          GSA covariance matrix
  READ(NULTMP) ((ZMAT(JJ,JK),JJ=1,IDIM1),JK=1,IDIM1),ICHKWD
  IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word')
  CLOSE(NULTMP)


!       1.2 Check validity of input data

  ALLOCATE(ZVAR(IDIM1))
  ZDMX=0._JPRB
  DO JJ=1,IDIM1
    ZVAR(JJ)=ZMAT(JJ,JJ)
    DO JK=1,JJ-1
      ZDIFF=ABS(ZMAT(JJ,JK)-ZMAT(JK,JJ))
      IF (ZDIFF > ZDMX) ZDMX=ZDIFF
    ENDDO
  ENDDO
  ZVMI=MINVAL(ZVAR(:))
  ZMAX=MAXVAL(ABS(ZMAT(:,:)))

!        Basic sanity checks
  WRITE(NULOUT,*) ' Input matrix check : biggest coeff=',ZMAX,&
   &' biggest asymmetry=',ZDMX,' lowest variance=',ZVMI
  IF (ZMAX < TINY(ZMAT)) CALL ABOR1('Matrix coeffs too small')
  IF (ZDIFF/ZMAX > 0.001_JPRB) CALL ABOR1('Nonsymmetric cov matrix')
  IF (ZVMI < TINY(ZMAT)) CALL ABOR1('Nonpositive variances')
  IF (ZVMI < 1.E-5_JPRB*ZMAX) CALL ABOR1('Too small variances')

!       Check Schwartz inequality (necessary but not sufficient !)
  ZCMAX=0._JPRB
  DO JJ=1,IDIM1
    DO JK=1,JJ-1
      ZCMAX=MAX( ZCMAX,ABS( ZMAT(JJ,JK)/SQRT(ZVAR(JJ)*ZVAR(JK)) ) )
      ZCMAX=MAX( ZCMAX,ABS( ZMAT(JK,JJ)/SQRT(ZVAR(JJ)*ZVAR(JK)) ) )
    ENDDO
  ENDDO
  WRITE(NULOUT,*) ' Largest abs input crosscorrelation=',ZCMAX
  IF (ZCMAX > _ONE_+EPSILON(ZMAT))&
   &CALL ABOR1('Nonpositive covariance matrix')

!       Option to check the eigenvalues themselves (sufficient)
  IF(KPRT >= 2)THEN
    WRITE(NULOUT,*) ' Sqrt of eigenvalues of raw input matrix:'
    IF(ALLOCATED(ZVE)) DEALLOCATE(ZVE)
    IF(ALLOCATED(ZVA)) DEALLOCATE(ZVA)
    ALLOCATE(ZVE(IDIM1,IDIM1),ZVA(IDIM1))
    CALL EIGENMD(ZMAT,ZVE,ZVA,IDIM1)
    ZVA(1:IDIM1) = SQRT(ZVA(1:IDIM1))
    WRITE(NULOUT,FMT='(7F11.4)') (ZVA(JJ),JJ=1,IDIM1)
  ENDIF

!         1.3 Vertical interpolation to model levels

  IF(ITYPDI1 == 1)THEN
    WRITE(NULOUT,*) ' Vertical interpolation onto ',IFLEV,&
     &' p-levels in standard atmosphere'
    ZPRESH(IFLEV)=VP00
    CALL GPPRE(1,1,1,IFLEV,VAH,VBH,ZPRESH,ZPRESF)
    CALL COVINTP(NULOUT,ZMAT,IDIM1,ZCORD,&
     &ZCV,IFLEV,ZPRESF,1.E-4_JPRB,50._JPRB)
  ENDIF


!         1.4 Convert into mass correlations

  IF(IPAR1 == 1)THEN
!           Dirty fix if Ps missing: put old (T,ps) covs in new matrix
    ZMOCTPS(1:IFLEV,1:IFLEV)=ZMAT(:,:)

    ZREDUC=0.9_JPRB       ! This should be in common with SUJBSTD
    ZMOCTPS(IFLEV+1,IFLEV+1)=SUM(PCOVTPS(IFLEV+1,IFLEV+1,:))*ZREDUC*ZREDUC
    DO J1=1,IFLEV
      ZZ = SUM(PCOVTPS(J1,IFLEV+1,:))*ZREDUC*ZREDUC
      IF(ZZ>SQRT( ZMOCTPS(IFLEV+1,IFLEV+1)&
       &*ZMOCTPS(J1,J1) ) ) CALL ABOR1('Illegal Tps covs')
      ZMOCTPS(J1,IFLEV+1)=ZZ
      ZMOCTPS(IFLEV+1,J1)=ZZ
    ENDDO
  ELSE
!         Direct copy of raw (T,lnps) cov data if available from GSA file
!         And convert from LnPs to Ps if necessary
    ZMOCTPS(:,:)=ZMAT(:,:)
    IF(NLOSP == 1)THEN
      ZMOCTPS(IFLEV+1,:)=ZMOCTPS(IFLEV+1,:)*VP00
      ZMOCTPS(:,IFLEV+1)=ZMOCTPS(:,IFLEV+1)*VP00
    ENDIF
  ENDIF

  CALL SUPRECOV(KPRT,.TRUE.,ZSIG,.FALSE.,ZDUMMY1,ZDUMMY2,0,IDUMMY)
  CALL MXMAOP(ZMOCTPS,1,IFLEV+1,ZSIG,IFLEV,1,&
   &ZTM,1,IFLEV+1,IFLEV+1,IFLEV+1,IFLEV)
  CALL MXMAOP(ZSIG,1,IFLEV,ZTM,1,IFLEV+1,ZMOCP,1,IFLEV,IFLEV,IFLEV+1,IFLEV)

!     -------------------------------------------------------------------------

!      2. Compute modification operator w.r.t. average correlations

!         2.0 Setup operator mapping and allocate matrices

!            2.0.1 Define the mapping of modifications on grid

!       tropical correction between 20N-20S smoothed on a 10-deg interval
!       should even work on stretched grid (not tested)
  ZLAEXT=30._JPRB*RPI/180._JPRB
  ZLAINT=10._JPRB*RPI/180._JPRB
  WRITE(NULOUT,*) ' Smoothing latitude interval :',&
   &ZLAINT*180._JPRB/RPI, ZLAEXT*180._JPRB/RPI
  DO JJ=1,NBDYSZ
!         lambda=0 -> no correction, =1 -> full correction
    ZLAT=ABS(GELAT(JJ))
    ZLAMBDA(JJ)=MAX(_ZERO_,MIN(_ONE_, (ZLAEXT-ZLAT)/(ZLAEXT-ZLAINT) ))
!         reduce lambda resolution to 0.01 i.e. never more than 100 matrices
    ZLAMBDA(JJ)=NINT(100._JPRB*ZLAMBDA(JJ))/100._JPRB
  ENDDO

!            2.0.2 Determine the number of distinct matrices required

  ZLAMB(:)=9999999._JPRB
  ZEPS=0.00001_JPRB
!       the full correction is always in the list even if lambda=1
!       is not actually used.
  NBMOCV=1
  ZLAMB(1)=1._JPRB
  DO JJ=1,NBDYSZ
    IF((ZLAMBDA(JJ)>ZEPS).AND.&
     &(MINVAL(ABS(ZLAMB(1:NBMOCV)-ZLAMBDA(JJ)) )>ZEPS)) THEN
!               add a new lambda
      NBMOCV=NBMOCV+1
      ZLAMB(NBMOCV)=ZLAMBDA(JJ)
    ENDIF
  ENDDO
  WRITE(NULOUT,*) '  There are NBMOCV=',NBMOCV,' different ',&
   &' Cv modification matrices : lambda='
  IF((NBMOCV<1).OR.(NBMOCV>100)) CALL ABOR1('ERROR 201/SUJBMOD')
  IF(KPRT >= 1)WRITE(NULOUT,'(8(1X,F9.4))') (ZLAMB(JJ),JJ=1,NBMOCV)

!            2.0.3 Allocate modification matrices

  ALLOCATE(FMOCVV(IFLEV,IFLEV,2,NBMOCV))
  WRITE(NULOUT,9990) 'FMOCVV   ',SIZE(FMOCVV),SHAPE(FMOCVV)
  ALLOCATE(FMOCVD(IFLEV,IFLEV,2,NBMOCV))
  WRITE(NULOUT,9990) 'FMOCVD   ',SIZE(FMOCVD),SHAPE(FMOCVD)
  ALLOCATE(FMOCVP(IFLEV,IFLEV,2,NBMOCV))
  WRITE(NULOUT,9990) 'FMOCVP   ',SIZE(FMOCVP),SHAPE(FMOCVP)
  ALLOCATE(FMOCVQ(IFLEV,IFLEV,2,NBMOCV))
  WRITE(NULOUT,9990) 'FMOCVQ   ',SIZE(FMOCVQ),SHAPE(FMOCVQ)
  ALLOCATE(MAPMOCV(NBDYSZ))
  WRITE(NULOUT,9990) 'MAPMOCV  ',SIZE(MAPMOCV),SHAPE(MAPMOCV)
  9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!                2.0.4 Generate operator mapping array (0=no mod)

  DO JJ=1,NBDYSZ
    IF(ZLAMBDA(JJ)>ZEPS)THEN
      ZDIST=ABS(ZLAMB(:)-ZLAMBDA(JJ))
      IBUF(:)=MINLOC(ZDIST(:))
      MAPMOCV(JJ)=IBUF(1)
    ELSE
      MAPMOCV(JJ)=0
    ENDIF
  ENDDO
  IF (MAXVAL(MAPMOCV(:))>NBMOCV) CALL ABOR1('ERROR 204/SUJBMOD')


!         2.1 Compute and diagonalize average of 'old' correlations

  DO J1=1,IFLEV
    DO J2=1,IFLEV
      ZCORP(J1,J2) = SUM( PCOVP(J1,J2,:) )
      ZCORV(J1,J2) = SUM( PCOVP(J1,J2,:)*RLAPDI(0:NSMAX)**2 )
    ENDDO
    ZSTDP(J1)=SQRT(ZCORP(J1,J1))
    ZSTDV(J1)=SQRT(ZCORV(J1,J1))
  ENDDO
  DO J1=1,IFLEV
    DO J2=1,IFLEV
      ZCORP(J1,J2)=ZCORP(J1,J2)/(ZSTDP(J1)*ZSTDP(J2))
      ZCORV(J1,J2)=ZCORV(J1,J2)/(ZSTDV(J1)*ZSTDV(J2))
    ENDDO
  ENDDO

  CALL EIGENMD(ZCORP,ZPP,ZDP,IFLEV)
  ZDP(1:IFLEV)=SQRT(ZDP(1:IFLEV))
  CALL EIGENMD(ZCORV,ZPV,ZDV,IFLEV)
  ZDV(1:IFLEV)=SQRT(ZDV(1:IFLEV))
  IF(KPRT >= 1)THEN
    WRITE(NULOUT,*) 'SQUARE ROOTS OF OLD MASS EIGENVALUES :'
    WRITE(NULOUT,FMT='(F11.4,'' ... '',F11.4)') ZDP(1),ZDP(IFLEV)
    WRITE(NULOUT,*) 'SQUARE ROOTS OF OLD VOR/DIV EIGENVALUES :'
    WRITE(NULOUT,FMT='(F11.4,'' ... '',F11.4)') ZDV(1),ZDV(IFLEV)
  ENDIF


!           2.2 Interpolate and diagonalize 'new' correlations

!         Setup uninterpolated new correls
  DO J1=1,IFLEV
    ZSTDPN(J1)=SQRT(ZMOCP(J1,J1))
  ENDDO
  IF(KPRT >= 2)THEN
    WRITE(NULOUT,*) '(  Equivalent new P NMC stderrs :'
    WRITE(NULOUT,'(''('',7F11.1,'')'')')(ZSTDPN(JJ),JJ=1,IFLEV)
  ENDIF
  DO J1=1,IFLEV
    DO J2=1,IFLEV
      ZMOCP(J1,J2)=ZMOCP(J1,J2)/(ZSTDPN(J1)*ZSTDPN(J2))
    ENDDO
  ENDDO
  WRITE(NULOUT,*) 'New mass correls are also used for vor/div'
  ZMOCV(:,:)=ZMOCP(:,:)

!             ** Loop for interpolation of correl matrices **

  MATLOOP : DO JMAT=1,NBMOCV
    ZL=ZLAMB(JMAT)
    IF (KPRT >= 1) WRITE(UNIT=NULOUT,FMT='(''   Interpolating '',&
     &''correl matrix, lambda='',F9.4)') ZL
    ZTARGP(:,:)= ZL*ZMOCP(:,:) + (_ONE_-ZL)*ZCORP(:,:)
    ZTARGV(:,:)= ZL*ZMOCV(:,:) + (_ONE_-ZL)*ZCORV(:,:)

!           Security check : are they correl matrices ?
    ZDIS=0._JPRB
    DO JJ=1,IFLEV
      ZDIS=MAX( ZDIS, ABS(ZTARGP(JJ,JJ)-_ONE_) )
      ZDIS=MAX( ZDIS, ABS(ZTARGV(JJ,JJ)-_ONE_) )
    ENDDO
    IF(ZDIS > 0.0001_JPRB) CALL ABOR1('ERROR 222/SUJBMOD')

    CALL EIGENMD(ZTARGP,ZQP,ZEP,IFLEV)
    ZEP(1:IFLEV)=SQRT(ZEP(1:IFLEV))
    CALL EIGENMD(ZTARGV,ZQV,ZEV,IFLEV)
    ZEV(1:IFLEV)=SQRT(ZEV(1:IFLEV))
    IF(KPRT >= 1)THEN
      WRITE(NULOUT,*) 'SQUARE ROOTS OF NEW MASS EIGENVALUES :'
      WRITE(NULOUT,FMT='(F11.4,'' ... '',F11.4)') ZEP(1),ZEP(IFLEV)
      WRITE(NULOUT,*) 'SQUARE ROOTS OF NEW VORDIV EIGENVALUES :'
      WRITE(NULOUT,FMT='(F11.4,'' ... '',F11.4)') ZEV(1),ZEV(IFLEV)
    ENDIF
!                 Now we have PPt=PtP=QQt=QtQ=Id
!                             PtAP=D2 and QtBQ=E2
!                             PD2Pt=A and QE2Qt=B

!         2.3 Compute correction operators and inverses for inverse correls
!             N   = P.D.E-1.Qt so that NtA-1N=B-1 = new inverse correls
!             N-1 = Q.E.D-1.Pt

!           2.3.1  Vor-correction

    DO JJ=1,IFLEV
      ZBUFPP(JJ,:)=ZQV(:,JJ)*ZDV(JJ)/ZEV(JJ)
    ENDDO
    FMOCVV(:,:,1,JMAT)=MATMUL(ZPV(:,:),ZBUFPP(:,:))
    DO JJ=1,IFLEV
      ZBUFPP(JJ,:)=ZPV(:,JJ)*ZEV(JJ)/ZDV(JJ)
    ENDDO
    FMOCVV(:,:,2,JMAT)=MATMUL(ZQV(:,:),ZBUFPP(:,:))

!           2.3.2  Div-correction (is like Vor-correction)

    FMOCVD(:,:,:,JMAT)=FMOCVV(:,:,:,JMAT)

!           2.3.3  P-correction

    DO JJ=1,IFLEV
      ZBUFPP(JJ,:)=ZQP(:,JJ)*ZDP(JJ)/ZEP(JJ)
    ENDDO
    FMOCVP(:,:,1,JMAT)=MATMUL(ZPP(:,:),ZBUFPP(:,:))
    DO JJ=1,IFLEV
      ZBUFPP(JJ,:)=ZPP(:,JJ)*ZEP(JJ)/ZDP(JJ)
    ENDDO
    FMOCVP(:,:,2,JMAT)=MATMUL(ZQP(:,:),ZBUFPP(:,:))

!            2.3.4 Q-correction (currently identity)

    FMOCVQ(:,:,:,JMAT)=_ZERO_
    DO JJ=1,IFLEV
      FMOCVQ(JJ,JJ,:,JMAT)=_ONE_
    ENDDO
!         -------------------------------------------------------


!             3. Extended diagnostics of the correction

    IF(KPRT >= 2)THEN
      IF(NINT(ZLAMB(JMAT)*100._JPRB)<100)THEN
        WRITE(CLAMB,'(F6.2)') ZLAMB(JMAT)
        WRITE(CLTAG, '(I2.2)') NINT(ZLAMB(JMAT)*100._JPRB)
      ELSE
        CLAMB='1.0000'
        CLTAG='zz'
      ENDIF

!                3.1  plot modified T-correls

      WRITE(NULOUT,*) 'Diagnosing modified T-cors'
!             Reconstruct effective P correls
      ZBUFPP(:,:)=ZCORP(:,:)
      ZDET=0._JPRB
      ZEPS=100._JPRB*TINY(ZZZ)
      CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
      ZBUFPP(:,:)=MATMUL(ZBUFPP(:,:),FMOCVP(:,:,1,1))
      ZBUFPP(:,:)=MATMUL(TRANSPOSE(FMOCVP(:,:,1,1)),ZBUFPP(:,:))
      ZDET=0._JPRB
      ZEPS=100._JPRB*TINY(ZZZ)
      CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
!             Put them into T space using old P stdev profile
      DO JJ=1,IFLEV
        DO JK=1,IFLEV
          ZBUFPP(JJ,JK)=ZTARGP(JJ,JK)*ZSTDP(JJ)*ZSTDP(JK)
        ENDDO
      ENDDO
!             Approximate P->T,Ps conversion
      ZBUFTP(:,:)=MATMUL(FP2TPS(:,:,25),ZBUFPP(:,:))
      ZBUFTT(:,:)=MATMUL(ZBUFTP(:,:),TRANSPOSE(FP2TPS(:,:,25)))
!             Write effective T-cors
      WRITE(NULOUT,*) 'writing effective T-cors on file ',' cort',CLTAG,'.xy'
      OPEN(NULTMP,FILE='cort'//CLTAG//'.xy')
      WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
      WRITE(NULTMP,*) '''model levels'',''model levels'',',&
       &'''modified T correl matrix, lambda=',CLAMB,''''
      DO JI=1,IFLEV
        WRITE(NULTMP,*) (ZBUFTT(JI,JJ)&
         &/SQRT(ZBUFTT(JI,JI)*ZBUFTT(JJ,JJ)),JJ=1,IFLEV)
      ENDDO
      CLOSE(NULTMP)

!                3.2  plot modified Vor-correls

      WRITE(NULOUT,*) 'Diagnosing modified Vor-cors'
!             Reconstruct effective Vor correls
      ZBUFPP(:,:)=ZCORV(:,:)
      ZDET=0._JPRB
      ZEPS=100._JPRB*TINY(ZZZ)
      CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
      ZBUFPP(:,:)=MATMUL(ZBUFPP(:,:),FMOCVV(:,:,1,1))
      ZBUFPP(:,:)=MATMUL(TRANSPOSE(FMOCVV(:,:,1,1)),ZBUFPP(:,:))
      ZDET=0._JPRB
      ZEPS=100._JPRB*TINY(ZZZ)
      CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
!             write effective Vor-cors
      WRITE(NULOUT,*) 'writing effective Vor-cors on file ',&
       &' corv',CLTAG,'.xy'
      OPEN(NULTMP,FILE='corv'//CLTAG//'.xy')
      WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
      WRITE(NULTMP,*) '''model levels'',''model levels'',',&
       &'''effective V correl matrix, lambda=',CLAMB,''''
      DO JI=1,IFLEV
        WRITE(NULTMP,*) (ZBUFPP(JI,JJ)&
         &/SQRT(ZBUFPP(JI,JI)*ZBUFPP(JJ,JJ)),JJ=1,IFLEV)
!CC              WRITE(NULTMP,*) (ztargv(ji,jj)
!CC     1           /sqrt(ztargv(ji,ji)*ztargv(jj,jj)),jj=1,nflev)
      ENDDO
      CLOSE(NULTMP)
    ENDIF

!       ------------------------
  ENDDO MATLOOP
!       ------------------------

!                3.3  plot initial T-cors

  IF(KPRT >= 2)THEN
    DO JJ=1,IFLEV
      DO JK=1,IFLEV
        ZBUFPP(JJ,JK)=ZCORP(JJ,JK)*ZSTDP(JJ)*ZSTDP(JK)
      ENDDO
    ENDDO
!           Approximate P->T,Ps conversion
    ZBUFTP(:,:)=MATMUL(FP2TPS(:,:,25),ZBUFPP(:,:))
    ZBUFTT(:,:)=MATMUL(ZBUFTP(:,:),TRANSPOSE(FP2TPS(:,:,25)))
    WRITE(NULOUT,*) 'writing initial T-cors on file cort00.xy'
    OPEN(NULTMP,FILE='cort00.xy')
    WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
    WRITE(NULTMP,*) '''model levels'',''model levels'',',&
     &'''initial T correl matrix'''
    DO JI=1,IFLEV
      WRITE(NULTMP,*) (ZBUFTT(JI,JJ)&
       &/SQRT(ZBUFTT(JI,JI)*ZBUFTT(JJ,JJ)),JJ=1,IFLEV)
    ENDDO

!                3.4  plot initial Vor-cors

    WRITE(NULOUT,*) 'writing initial V-cors on file corv00.xy'
    OPEN(NULTMP,FILE='corv00.xy')
    WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
    WRITE(NULTMP,*) '''model levels'',''model levels'',',&
     &'''initial V correl matrix'''
    DO JI=1,IFLEV
      WRITE(NULTMP,*) (ZCORV(JI,JJ)&
       &/SQRT(ZCORV(JI,JI)*ZCORV(JJ,JJ)),JJ=1,IFLEV)
    ENDDO
    CLOSE(NULTMP)
  ENDIF


ENDIF

RETURN
END SUBROUTINE SUJBMOD
