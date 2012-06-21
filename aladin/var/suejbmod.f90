      SUBROUTINE SUEJBMOD(CDJBTYPE,KPRT,PCOVTPS,PCOVP,KLEV,KNUMB)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMJG    , ONLY : LMOCV    ,NBMOCV   ,FP2TPS   ,FMOCVV   ,
     &            FMOCVD   ,FMOCVP   ,FMOCVQ   ,MAPMOCV
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,NBDYSZ   ,VP00
      USE YOMDYN   , ONLY : NLOSP
      USE YOMLAP   , ONLY : RLAPDI
      USE YOMCST   , ONLY : RPI
      USE YOMGC    , ONLY : GELAT

#ifdef DOC
!**** *SUEJBMOD* - Prepare correlation modification for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBMOD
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

!     Author : Andras Horanyi *CNRM/GMAP/EXT*   (based on SUJBMOD)
!     --------

!     Modifications :
!     ---------------
!     97-11-21 ORIGINAL
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVP(KLEV,KLEV,0:KNUMB-1)
!        Temporary local variables
      REAL, ALLOCATABLE :: ZMAT(:,:),ZCORD(:)   ! GSA matrix,coordinates
      CHARACTER CLID*10,CLCOM*70                ! ID and comment of file
      REAL, ALLOCATABLE :: ZVAR(:)              ! matrix variances
      REAL, ALLOCATABLE :: ZVE(:,:),ZVA(:)   ! general-purpose eigvecs and vals
      REAL ZCV(KLEV,KLEV),ZVARCV(KLEV)    ! target Cv matrix on model levels
      REAL ZPRESF(KLEV),ZPRESH(0:KLEV) ! pressures to interpolate to
      REAL ZMOCTPS(KLEV+1,KLEV+1)          ! new (T,ps) correlations
      REAL ZMOCP(KLEV,KLEV),ZSTDPN(KLEV)  ! new mass correlations and stdev
      REAL ZMOCV(KLEV,KLEV)                ! new vor/div correlations
      REAL ZCORP(KLEV,KLEV),ZSTDP(KLEV)   ! old P correlations and stdev
      REAL ZCORV(KLEV,KLEV),ZSTDV(KLEV)   ! old V/D correlations and stdev
      REAL ZPP(KLEV,KLEV),ZDP(KLEV)       ! eigvect and vals of old P cors
      REAL ZPV(KLEV,KLEV),ZDV(KLEV)       ! eigvect and vals of old V cors
      REAL ZQP(KLEV,KLEV),ZEP(KLEV)       ! eigvect and vals of new P cors
      REAL ZQV(KLEV,KLEV),ZEV(KLEV)       ! eigvect and vals of new V cors
      REAL ZXX(KLEV,KLEV),ZWK(2*KLEV)     ! work arrays
      REAL ZCORTPS(KLEV+1,KLEV+1),ZSTPS(KLEV+1)  ! old T,ps corr and stdev
!       Specific data for (T,Ps)->(P) conversion
      REAL ZSIG(KLEV,KLEV+1),ZTM(KLEV+1,KLEV),Z2LNPS
!       Specific data for covariance interpolation
      REAL ZLAMBDA(NBDYSZ),ZLAMB(100),ZDIST(100)
      INTEGER IBUF(1)
      REAL ZTARGP(KLEV,KLEV),ZTARGV(KLEV,KLEV)   ! Interpolated cors
!       Data for diagnostics
      REAL ZBUFPP(KLEV,KLEV),ZBUFTP(KLEV+1,KLEV)
      REAL ZBUFTT(KLEV+1,KLEV+1)
      CHARACTER CLAMB*6,CLTAG*2
!     -----------------------------------------------------------------

!        0. Preliminary processing

      WRITE(NULOUT,*) 'SUEJBMOD: Initializing Jb Cv modification, ',
     &                'config=',CDJBTYPE
      IF (.NOT.LMOCV) THEN
        WRITE(NULOUT,*) ' (No Jb modification is currently active)'
        RETURN
      ELSEIF ((CDJBTYPE.EQ.'NONSEP93').AND.LMOCV) THEN
        WRITE(NULOUT,*) ' Jb modification : vertical correlations',
     &   ' in the tropics'
        IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     &       CALL ABOR1('BAD INTERFACE TO SUEJBMOD')
      ELSE
        CALL ABOR1('Unknown Jb modification config')
      ENDIF
!    ------------------------------------------------------------------

!    1. Read, check and interpolate correction data (should be done in SUJBDAT)

!        1.1 Read data from ad hoc files (should be standard format)

!     Is there such a thing as a Lars-proof code ?
!     Let us try this...
      IFLEV=NFLEVG
      IF(CDJBTYPE.EQ.'NONSEP93') THEN

!         GSA file header
        WRITE(NULOUT,*) ' Read tropical covariances GSA matrix:'
        OPEN(NULTMP,FILE='tmntrop.cv',FORM='unformatted')
        READ(NULTMP) CLID
        WRITE(NULOUT,*) 'GSA ID=',CLID
        IF((CLID.NE.'tmntrop').and.(CLID.NE.'tmntropav')) 
     &      CALL ABOR1('Bad ID in GSA file')
        READ(NULTMP) CLCOM
        WRITE(NULOUT,*) ' Description : ',CLCOM
        READ(NULTMP) IORIG,IDATE,ITIME,INBSET

!         GSA set header : vertical level definition
        READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ITYPDIST,ILENDEF
!       We expect a single vertical covariance matrix
        IF (ILENDEF.NE.0) CALL ABOR1('Bad def list length in GSA file')
        READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
        IF ((IDIM1.NE.IDIM2).OR.(IPAR1.NE.IPAR2)
     &      .OR.(ITYPDI1.NE.ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')
        IF (((IPAR1.EQ.1).OR.(IPAR1.EQ.2)).AND.(ITYPMAT.NE.1)) 
     &    CALL ABOR1('For T we need covariances not correls')
        WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
        IF(IDIM1.LE.0) CALL ABOR1(' Bad matrix dimensions')
        ALLOCATE(ZCORD(IDIM1),ZMAT(IDIM1,IDIM1))
!      Both distributions are supposedly equal
        READ(NULTMP) (ZCORD(JJ),JJ=1,IDIM1)
        READ(NULTMP) (ZCORD(JJ),JJ=1,IDIM1)
        IF(ITYPDI1.EQ.1)THEN
          WRITE(NULOUT,*) ' Matrix is on pressure levels'
          IF(KPRT.GE.1) WRITE(NULOUT,*) ' Matrix input p-levs=',ZCORD(:)
        ELSEIF(ITYPDI1.EQ.2)THEN
          WRITE(NULOUT,*) ' Matrix is on ECMWF L31 model levels'
          IF(KPRT.GE.1) WRITE(NULOUT,*) ' Matrix levs=',ZCORD(:)
          IF(ABS(ZCORD(IDIM1)).GT.1.E-5) 
     &      CALL ABOR1('ERROR last level should be surface for lnps')
          IF(IDIM1.NE.NFLEVG+1)
     &      CALL ABOR1('ERROR L31 covs only implemented for L31 model')
        ENDIF

!          GSA covariance matrix
        READ(NULTMP) ((ZMAT(JJ,JK),JJ=1,IDIM1),JK=1,IDIM1),ICHKWD
        IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
        CLOSE(NULTMP)


!       1.2 Check validity of input data

        ALLOCATE(ZVAR(IDIM1))
        ZDMX=0.
        DO JJ=1,IDIM1
          ZVAR(JJ)=ZMAT(JJ,JJ)
          DO JK=1,JJ-1
            ZDIFF=ABS(ZMAT(JJ,JK)-ZMAT(JK,JJ))
            IF (ZDIFF.GT.ZDMX) ZDMX=ZDIFF
          ENDDO
        ENDDO
        ZVMI=MINVAL(ZVAR(:))
        ZMAX=MAXVAL(ABS(ZMAT(:,:)))

!        Basic sanity checks
        WRITE(NULOUT,*) ' Input matrix check : biggest coeff=',ZMAX,
     &    ' biggest asymmetry=',ZDMX,' lowest variance=',ZVMI
        IF (ZMAX.LT.TINY(ZMAT)) CALL ABOR1('Matrix coeffs too small')
        IF (ZDIFF/ZMAX.GT.0.001) CALL ABOR1('Nonsymmetric cov matrix')
        IF (ZVMI.LT.TINY(ZMAT)) CALL ABOR1('Nonpositive variances')
        IF (ZVMI.LT.1.E-5*ZMAX) CALL ABOR1('Too small variances')

!       Check Schwartz inequality (necessary but not sufficient !)
        ZCMAX=0.
        DO JJ=1,IDIM1
          DO JK=1,JJ-1
            ZCMAX=MAX( ZCMAX,
     &                 ABS( ZMAT(JJ,JK)/SQRT(ZVAR(JJ)*ZVAR(JK)) ) )
            ZCMAX=MAX( ZCMAX,
     &                 ABS( ZMAT(JK,JJ)/SQRT(ZVAR(JJ)*ZVAR(JK)) ) )
          ENDDO
        ENDDO
        WRITE(NULOUT,*) ' Largest abs input crosscorrelation=',ZCMAX
        IF (ZCMAX.GT.1.+EPSILON(ZMAT)) 
     &         CALL ABOR1('Nonpositive covariance matrix')

!       Option to check the eigenvalues themselves (sufficient)
        IF(KPRT.GE.2)THEN
          WRITE(NULOUT,*) ' Sqrt of eigenvalues of raw input matrix:'
          IF(ALLOCATED(ZVE)) DEALLOCATE(ZVE)
          IF(ALLOCATED(ZVA)) DEALLOCATE(ZVA)
          ALLOCATE(ZVE(IDIM1,IDIM1),ZVA(IDIM1))
          CALL EIGENMD(ZMAT,ZVE,ZVA,IDIM1)
          WRITE(NULOUT,FMT='(7F11.4)') (ZVA(JJ),JJ=1,IDIM1)
        ENDIF

!         1.3 Vertical interpolation to model levels

        IF(ITYPDI1.EQ.1)THEN
          WRITE(NULOUT,*) ' Vertical interpolation onto ',IFLEV,
     &      ' p-levels in standard atmosphere'
          ZPRESH(IFLEV)=VP00
          CALL GPPRE(1,1,1,IFLEV,VAH,VBH,ZPRESH,ZPRESF)
          CALL COVINTP(NULOUT,ZMAT,IDIM1,ZCORD,
     &     ZCV,IFLEV,ZPRESF,1.E-4,50.)
        ENDIF


!         1.4 Convert into mass correlations

        IF(IPAR1.EQ.1)THEN
!           Dirty fix if Ps missing: put old (T,ps) covs in new matrix
          ZMOCTPS(1:IFLEV,1:IFLEV)=ZMAT(:,:)

          ZREDUC=0.9       ! This should be in common with SUJBSTD
          ZMOCTPS(IFLEV+1,IFLEV+1)=
     &               SUM(PCOVTPS(IFLEV+1,IFLEV+1,:))*ZREDUC*ZREDUC
          DO J1=1,IFLEV
            ZZ = SUM(PCOVTPS(J1,IFLEV+1,:))*ZREDUC*ZREDUC
            IF(ZZ>SQRT( ZMOCTPS(IFLEV+1,IFLEV+1)
     &               *ZMOCTPS(J1,J1) ) ) CALL ABOR1('Illegal Tps covs')
            ZMOCTPS(J1,IFLEV+1)=ZZ
            ZMOCTPS(IFLEV+1,J1)=ZZ
          ENDDO
        ELSE
!         Direct copy of raw (T,lnps) cov data if available from GSA file
!         And convert from LnPs to Ps if necessary
          ZMOCTPS(:,:)=ZMAT(:,:)
          IF(NLOSP.EQ.1)THEN
            ZMOCTPS(IFLEV+1,:)=ZMOCTPS(IFLEV+1,:)*VP00
            ZMOCTPS(:,IFLEV+1)=ZMOCTPS(:,IFLEV+1)*VP00
          ENDIF
        ENDIF

        CALL SUPRECOV(KPRT,.TRUE.,ZSIG,.FALSE.,ZDUMMY1,ZDUMMY2,0,IDUMMY)
        CALL MXMAOP(ZMOCTPS,1,IFLEV+1,ZSIG,IFLEV,1,
     &              ZTM,1,IFLEV+1,IFLEV+1,IFLEV+1,IFLEV)
        CALL MXMAOP(ZSIG,1,IFLEV,ZTM,1,IFLEV+1,
     &              ZMOCP,1,IFLEV,IFLEV,IFLEV+1,IFLEV)

!     -------------------------------------------------------------------------

!      2. Compute modification operator w.r.t. average correlations

!         2.0 Setup operator mapping and allocate matrices

!            2.0.1 Define the mapping of modifications on grid

!       tropical correction between 20N-20S smoothed on a 10-deg interval
!       should even work on stretched grid (not tested)
        ZLAEXT=30.*RPI/180.
        ZLAINT=10.*RPI/180.
        WRITE(NULOUT,*) ' Smoothing latitude interval :',
     &    ZLAINT*180./RPI, ZLAEXT*180./RPI
        DO JJ=1,NBDYSZ
!         lambda=0 -> no correction, =1 -> full correction
          ZLAT=ABS(GELAT(JJ))
          ZLAMBDA(JJ)=MAX(0.,MIN(1., (ZLAEXT-ZLAT)/(ZLAEXT-ZLAINT) ))
!         reduce lambda resolution to 0.01 i.e. never more than 100 matrices
          ZLAMBDA(JJ)=NINT(100.*ZLAMBDA(JJ))/100.
        ENDDO

!            2.0.2 Determine the number of distinct matrices required

        ZLAMB(:)=9999999.
        ZEPS=0.00001
!       the full correction is always in the list even if lambda=1
!       is not actually used.
        NBMOCV=1
        ZLAMB(1)=1.
        DO JJ=1,NBDYSZ
          IF((ZLAMBDA(JJ)>ZEPS).AND.
     &       (MINVAL(ABS(ZLAMB(1:NBMOCV)-ZLAMBDA(JJ)) )>ZEPS)) THEN
!               add a new lambda
            NBMOCV=NBMOCV+1
            ZLAMB(NBMOCV)=ZLAMBDA(JJ)
          ENDIF
        ENDDO
        WRITE(NULOUT,*) '  There are NBMOCV=',NBMOCV,' different ',
     &                  ' Cv modification matrices : lambda='
        IF((NBMOCV<1).OR.(NBMOCV>100)) CALL ABOR1('ERROR 201/SUJBMOD')
        IF(KPRT.GE.1)
     &       WRITE(NULOUT,'(8(1X,F9.4))') (ZLAMB(JJ),JJ=1,NBMOCV)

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
 9990   FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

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
        CALL EIGENMD(ZCORV,ZPV,ZDV,IFLEV)
        IF(KPRT.GE.1)THEN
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
        IF(KPRT.GE.2)THEN
          WRITE(NULOUT,*) '(  Equivalent new P NMC stderrs :'
          WRITE(NULOUT,'(''('',7F11.1,'')'')')
     &     (ZSTDPN(JJ),JJ=1,IFLEV)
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
          IF (KPRT.GE.1) WRITE(UNIT=NULOUT,FMT='(''   Interpolating '',
     &         ''correl matrix, lambda='',F9.4)') ZL
          ZTARGP(:,:)= ZL*ZMOCP(:,:) + (1.-ZL)*ZCORP(:,:)
          ZTARGV(:,:)= ZL*ZMOCV(:,:) + (1.-ZL)*ZCORV(:,:)

!           Security check : are they correl matrices ?
          ZDIS=0.
          DO JJ=1,IFLEV
            ZDIS=MAX( ZDIS, ABS(ZTARGP(JJ,JJ)-1.) )
            ZDIS=MAX( ZDIS, ABS(ZTARGV(JJ,JJ)-1.) )
          ENDDO
          IF(ZDIS.GT.0.0001) CALL ABOR1('ERROR 222/SUJBMOD')

          CALL EIGENMD(ZTARGP,ZQP,ZEP,IFLEV)
          CALL EIGENMD(ZTARGV,ZQV,ZEV,IFLEV)
          IF(KPRT.GE.1)THEN
            WRITE(NULOUT,*) 'SQUARE ROOTS OF NEW MASS EIGENVALUES :'
            WRITE(NULOUT,FMT='(F11.4,'' ... '',F11.4)') ZEP(1),
     &       ZEP(IFLEV)
            WRITE(NULOUT,*) 'SQUARE ROOTS OF NEW VORDIV EIGENVALUES :'
            WRITE(NULOUT,FMT='(F11.4,'' ... '',F11.4)') ZEV(1),
     &       ZEV(IFLEV)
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

          FMOCVQ(:,:,:,JMAT)=0.
          DO JJ=1,IFLEV
            FMOCVQ(JJ,JJ,:,JMAT)=1.
          ENDDO
!         -------------------------------------------------------


!             3. Extended diagnostics of the correction

          IF(KPRT.GE.2)THEN
            IF(NINT(ZLAMB(JMAT)*100.)<100)THEN
              WRITE(CLAMB,'(F6.2)') ZLAMB(JMAT)
              WRITE(CLTAG, '(I2.2)') NINT(ZLAMB(JMAT)*100.)
            ELSE
              CLAMB='1.0000'
              CLTAG='zz'
            ENDIF

!                3.1  plot modified T-correls

            WRITE(NULOUT,*) 'Diagnosing modified T-cors'
!             Reconstruct effective P correls
            ZBUFPP(:,:)=ZCORP(:,:)
            ZDET=0.
            ZEPS=100.*TINY(ZZZ)
            CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
            ZBUFPP(:,:)=MATMUL(ZBUFPP(:,:),FMOCVP(:,:,1,1))
            ZBUFPP(:,:)=MATMUL(TRANSPOSE(FMOCVP(:,:,1,1)),ZBUFPP(:,:))
            ZDET=0.
            ZEPS=100.*TINY(ZZZ)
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
            WRITE(NULOUT,*) 'writing effective T-cors on file ',
     &                      ' cort',CLTAG,'.xy'
            OPEN(NULTMP,FILE='cort'//CLTAG//'.xy')
            WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
            WRITE(NULTMP,*) '''model levels'',''model levels'',',
     &            '''modified T correl matrix, lambda=',CLAMB,''''
            DO JI=1,IFLEV
              WRITE(NULTMP,*) (ZBUFTT(JI,JJ)
     &           /SQRT(ZBUFTT(JI,JI)*ZBUFTT(JJ,JJ)),JJ=1,IFLEV)
            ENDDO
            CLOSE(NULTMP)

!                3.2  plot modified Vor-correls

            WRITE(NULOUT,*) 'Diagnosing modified Vor-cors'
!             Reconstruct effective Vor correls
            ZBUFPP(:,:)=ZCORV(:,:)
            ZDET=0.
            ZEPS=100.*TINY(ZZZ)
            CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
            ZBUFPP(:,:)=MATMUL(ZBUFPP(:,:),FMOCVV(:,:,1,1))
            ZBUFPP(:,:)=MATMUL(TRANSPOSE(FMOCVV(:,:,1,1)),ZBUFPP(:,:))
            ZDET=0.
            ZEPS=100.*TINY(ZZZ)
            CALL MINV(ZBUFPP,IFLEV,IFLEV,ZWK,ZDET,ZEPS,0,1)
!             write effective Vor-cors
            WRITE(NULOUT,*) 'writing effective Vor-cors on file ',
     &                      ' corv',CLTAG,'.xy'
            OPEN(NULTMP,FILE='corv'//CLTAG//'.xy')
            WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
            WRITE(NULTMP,*) '''model levels'',''model levels'',',
     &            '''effective V correl matrix, lambda=',CLAMB,''''
            DO JI=1,IFLEV
              WRITE(NULTMP,*) (ZBUFPP(JI,JJ)
     &         /SQRT(ZBUFPP(JI,JI)*ZBUFPP(JJ,JJ)),JJ=1,IFLEV)
!CC              WRITE(NULTMP,*) (ztargv(ji,jj)
!CC     1           /sqrt(ztargv(ji,ji)*ztargv(jj,jj)),jj=1,nflev)
            ENDDO
            CLOSE(NULTMP)
          ENDIF

!       ------------------------
        ENDDO MATLOOP
!       ------------------------

!                3.3  plot initial T-cors

        IF(KPRT.GE.2)THEN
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
          WRITE(NULTMP,*) '''model levels'',''model levels'',',
     &            '''initial T correl matrix'''
          DO JI=1,IFLEV
            WRITE(NULTMP,*) (ZBUFTT(JI,JJ)
     &           /SQRT(ZBUFTT(JI,JI)*ZBUFTT(JJ,JJ)),JJ=1,IFLEV)
          ENDDO

!                3.4  plot initial Vor-cors

          WRITE(NULOUT,*) 'writing initial V-cors on file corv00.xy'
          OPEN(NULTMP,FILE='corv00.xy')
          WRITE(NULTMP,*) IFLEV,IFLEV,1,1,IFLEV,IFLEV
          WRITE(NULTMP,*) '''model levels'',''model levels'',',
     &            '''initial V correl matrix'''
          DO JI=1,IFLEV
            WRITE(NULTMP,*) (ZCORV(JI,JJ)
     &           /SQRT(ZCORV(JI,JI)*ZCORV(JJ,JJ)),JJ=1,IFLEV)
          ENDDO
          CLOSE(NULTMP)
        ENDIF


      ENDIF

      RETURN
      END SUBROUTINE SUEJBMOD
