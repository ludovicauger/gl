      SUBROUTINE SUJBDAT(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   PCOVO3,KLEV,KNUMB)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,LSPO3
      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMJG    , ONLY : LGSA     ,LSTABAL  ,LJBENER  ,REDNMC   ,
     &            RAMENER  ,RSCENER  ,FP2TPS
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : VP00
      USE YOMDYN   , ONLY : SIDELP   ,NLOSP    ,SITR     ,SIRPRG   ,
     &            SIRPRN
      USE YOMMP    , ONLY : MYPROC
      USE YOMLCZ   , ONLY : COEQTERM
      USE YOMCST   , ONLY : RCPD     ,RLVTT
      USE YOMLAP   , ONLY : RLAPIN
      USE YOMTAG   , ONLY : MTAGFCE

#ifdef DOC
!**** *SUJBDAT* - Input data for the background constraint Jb

!     Purpose. Read and prepare data for the error covariance model.
!     --------

!     Interface. CALL SUJBDAT
!     ----------

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Explicit arguments : In : CDJBTYPE = type of setups
!     -------------------- In : KPRT = print level
!                          Out : PCOVx   = covariances for parameter x

!     Method.
!     -------
!     0. Initialize Jb type and general-purpose data.
!     1. Read data from Jbtype-dependent files.
!     2. Interpolate covariances to vertical model geometry.
!     3. Perform a set of Jbtype-dependent monkey business like :
!           Map covariances onto model spectral representation.
!           Correct (T,Ps) covariances for hydrostatic balance.
!     4. Convert (T,Ps) into P covariances, simultaneously computing
!        the P->(T,Ps) operator.


!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     -------- using plenty of Erik Andersson's code from SUNSFCE

!     Modifications :
!     ---------------
!     96-02-07 F.Bouttier : write original
!     96-02-29 P.Unden/F.Bouttier : Uncorrelated q matrix above 100 hPa
!     96-05-05 L.Isaksen : Adapted for Message Passing
!     96-10-15 J.Derber : statistical balance configuration
!     96-11-11 F.Bouttier : GSA files for statistical balance
!     97-09-10 J.Barkmeijer : Total energy Jb and option to 
!                              interpolate between STABAL96 and TE Jb
!     97-11-17 F.Bouttier/A.Untch/L.Isaksen : support changing nflev
!     98-03-15 E. Holm : Ozone in call only.
!     98-03-26 E. Holm : Included ozone.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(OUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVP(KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),
     &    PCOVD(KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1),
     &    PCOVO3(KLEV,KLEV,0:KNUMB-1)

!        Input covariance arrays
      REAL,ALLOCATABLE :: ZFCOVTPS(:,:,:),ZFCOVD(:,:,:),
     &                    ZFCOVQ(:,:,:)  ,ZFCOVP(:,:,:),ZFCOVO3(:,:,:)
      INTEGER IDIMF(2)

!        GSA file-specific data
      CHARACTER CLID*10,CLCOM*70,CLFILE*40
      REAL,ALLOCATABLE :: ZPDAT(:)

!       Specific data for (T,Ps) adjustment and q resetting
      REAL ZVARTPS(NFLEVG+1,0:NSMAX),ZCORTPS(NFLEVG+1,NFLEVG+1)
      REAL ZSUM,ZFAC,Z2LNPS
      INTEGER ILV100
      INTEGER, PARAMETER :: JPKZ = KIND(ZFAC)

!       Specific data for (T,Ps)->(P) conversion and vertical interpolation
      REAL ZSIG(NFLEVG,NFLEVG+1), ZTM(NFLEVG+1,NFLEVG)
      REAL ZCOVP(NFLEVG,NFLEVG), ZCOVPI(NFLEVG,NFLEVG)
      REAL ZDET, ZEPS, ZWORK(2*NFLEVG)
      REAL ZVI(NFLEVG+1,NFLEVG+1)

!       Specific data for total energy weights
      REAL,ALLOCATABLE :: ZTEPCOVP(:,:,:),ZTEPCOVD(:,:,:),
     &                    ZTEPCOVQ(:,:,:),ZTEPCOVTPS(:,:,:)

!     -----------------------------------------------------------------

!        0. Describe initialization method

      IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     &       CALL ABOR1('BAD INTERFACE TO SUJBDAT')

      WRITE(NULOUT,*) 'SUJBDAT: Jb data is initialized as follows:'
      IF (CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '   covP  = sigam.adjust.covTps(nlev,nlev,n)'
        WRITE(NULOUT,*) '   covUM = covP'
        WRITE(NULOUT,*) '   covD  = covP'
        WRITE(NULOUT,*) '   covQ  = covq(nlev,nlev,n)'
      ELSEIF (CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) '   covs implied by statistical balance.'
      ELSEIF (CDJBTYPE=='TOTENRGY') THEN
        WRITE(NULOUT,*) '   covs implied by total energy weights.'
      ELSE
        CALL ABOR1('Unknown Jb data config')
      ENDIF
      IF (.NOT.(LGSA)) CALL ABOR1('Jb files must be in GSA format.')

!     -----------------------------------------------------------------

!        1. Read raw data

!           1.0.0 Read GSA file preamble to determine data resolution

      IOMASTER=1
      IF (CDJBTYPE=='NONSEP93') CLFILE='nonsep93.cv'
      IF (CDJBTYPE=='STABAL96') CLFILE='stabal96.cv'
      IF ((.NOT.LMESSP).OR.(MYPROC==IOMASTER)) THEN
        WRITE(NULOUT,*) '  Opening input file ',CLFILE
        OPEN(NULTMP,FILE=clfile,FORM='unformatted')
        READ(NULTMP) CLID
        WRITE(NULOUT,*) 'GSA ID=',CLID
        IF (CDJBTYPE/=CLID) CALL ABOR1('Bad Jb ID in GSA file')
        READ(NULTMP) CLCOM
        WRITE(NULOUT,*) ' Description : ',CLCOM
        READ(NULTMP) IORIG,IDATE,ITIME,INBSET
        WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME
!       GSA set 1 header : vertical level definition
        READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
        READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ICOR1,ICOR2
        INMAXF=INBMAT-1                  ! matrices go from n=0 to itruncf
        INLEVF=IDIM1
!       matrix dimension is inlevf except if the param is (T,lnps) :
        IF ((IPAR1==2).OR.(IPAR1==13).OR.(IPAR1==14)) INLEVF=IDIM1-1
        WRITE(NULOUT,*) ' Cov file is at nlev=',INLEVF,' nmax=',INMAXF
        IF (INLEVF/=NFLEVG)
     &   CALL ABOR1('Error - Jb covs must have NFLEVG levels')
!         We still broadcast inlevf because one day we may like to
!         reimplement some vertical interpolation of correlations.
!         But for the time being it does not work. /fb
        IDIMF(1)=INMAXF
        IDIMF(2)=INLEVF
        CLOSE(NULTMP)
      ENDIF

      IF (LMESSP.AND.(NPROC>1)) THEN
        CALL BROADCINT(IDIMF,2,IOMASTER,MTAGFCE+146)
        INMAXF=IDIMF(1)
        INLEVF=IDIMF(2)
      ENDIF


!           1.0.1 Allocate raw data arrays

9990  FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      ALLOCATE(ZPDAT(NFLEVG+1))
      ALLOCATE(ZFCOVTPS(NFLEVG+1,NFLEVG+1,0:INMAXF))
      ALLOCATE(ZFCOVQ(NFLEVG,NFLEVG,0:INMAXF))
      WRITE(NULOUT,9990) 'ZPDAT     ',SIZE(ZPDAT),SHAPE(ZPDAT)
      WRITE(NULOUT,9990) 'ZFCOVTPS  ',SIZE(ZFCOVTPS),SHAPE(ZFCOVTPS)
      WRITE(NULOUT,9990) 'ZFCOVQ    ',SIZE(ZFCOVQ),SHAPE(ZFCOVQ)
      IF(CDJBTYPE=='STABAL96')THEN
        ALLOCATE(ZFCOVD (NFLEVG,NFLEVG,0:INMAXF))
        ALLOCATE(ZFCOVP (NFLEVG,NFLEVG,0:INMAXF))
        IF (LSPO3) ALLOCATE(ZFCOVO3 (NFLEVG,NFLEVG,0:INMAXF))
        WRITE(NULOUT,9990) 'ZFCOVD    ',SIZE(ZFCOVD),SHAPE(ZFCOVD)
        WRITE(NULOUT,9990) 'ZFCOVP    ',SIZE(ZFCOVP),SHAPE(ZFCOVP)
        WRITE(NULOUT,9990) 'ZFCOVO3   ',SIZE(ZFCOVO3),SHAPE(ZFCOVO3)
      ENDIF

!           1.1 Read GSA covariances on master PE

      IF ((.NOT.LMESSP).OR.(MYPROC==IOMASTER)) THEN

!         1.1.1. Open & read GSA file header
        IF ((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96')) THEN
          OPEN(NULTMP,FILE=CLFILE,FORM='unformatted')
          READ(NULTMP) CLID
          WRITE(NULOUT,*) 'GSA ID=',CLID
          IF(CLID/=CDJBTYPE) CALL ABOR1('Bad ID in GSA file')
          READ(NULTMP) CLCOM
          WRITE(NULOUT,*) ' Description : ',CLCOM
          READ(NULTMP) IORIG,IDATE,ITIME,INBSET
          WRITE(NULOUT,*) ' Orig=',IORIG,' Date=',IDATE,' Time=',ITIME

!         1.1.2. check GSA set 1 header : vertical level definition
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)
     &     .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')
          WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
          IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
          IF(IDIM1/=NFLEVG) CALL ABOR1('code/data dim mismatch')
          READ(NULTMP)
          READ(NULTMP) (ZPDAT(JJ),JJ=1,IDIM1)
          IF(KPRT>=1) WRITE(NULOUT,*) ' Matrix input levels=',
     &      ZPDAT(1:IDIM1)
          IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
          IF(IPAR1/=4) CALL ABOR1('Not vorticity in GSA set 1')
        ENDIF

!        1.1.3. read NONSEP93 GSA covariances (except 1st header)
        IF (CDJBTYPE=='NONSEP93') THEN
          WRITE(NULOUT,*) '1.Reading NONSEP93 GSA covariances'
!          GSA set 1, (T,LnPs) covs
          DO JN=0,INMAXF
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVTPS(JJ,JK,JN),JJ=1,NFLEVG+1)
     &            ,JK=1,NFLEVG+1),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO
!          GSA set 2,q covs
          READ(NULTMP)
          READ(NULTMP)
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,INMAXF
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVQ(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO
          CLOSE(NULTMP)
        ENDIF

!        1.1.4 read STABAL 96 GSA covariances (except 1st header)
        IF (CDJBTYPE=='STABAL96') THEN
          WRITE(NULOUT,*) '1.Reading STABAL96 GSA covariances'
!         GSA set 1, vort covs
          DO JN=0,INMAXF
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVP(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 1')
          ENDDO
!         GSA set 2, unbal div covs
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=12) CALL ABOR1('Not unbal div in GSA set 2')
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,INMAXF
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVD(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 2')
          ENDDO
!         GSA set 3, unbal (T,ps) covs
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=14) CALL ABOR1('Not unbal T,lnps in GSA set 3')
          IF(IDIM1/=NFLEVG+1) CALL ABOR1('code/data dim mismatch')
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,INMAXF
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVTPS(JJ,JK,JN),JJ=1,NFLEVG+1)
     &          ,JK=1,NFLEVG+1),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 3')
          ENDDO
!         GSA set 4, q covs
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=3) CALL ABOR1('Not unbal q in GSA set 4')
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,INMAXF
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVQ(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 4')
          ENDDO
!         GSA set 5, unbal ozone covs
          IF (LSPO3) THEN
            READ(NULTMP)
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            IF(IPAR1/=18) CALL ABOR1('Not unbal ozone in GSA set 5')
            READ(NULTMP)
            READ(NULTMP)
            DO JN=0,INMAXF
              READ(NULTMP) ZDUMMY
              READ(NULTMP) ((ZFCOVO3(JJ,JK,JN),JJ=1,NFLEVG),
     &         JK=1,NFLEVG),ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 5')
            ENDDO
          ENDIF
          CLOSE(NULTMP)
        ENDIF

        IF(CDJBTYPE=='NONSEP93') THEN
          WRITE(NULOUT,*) 'NONSEP93 GSA data read ok.'
        ELSEIF(CDJBTYPE=='STABAL96') THEN
          WRITE(NULOUT,*) 'STABAL96 GSA data read ok.'
        ELSEIF(CDJBTYPE=='TOTENRGY') THEN
          WRITE(NULOUT,*) 'Initializing with total energy weights'
        ELSE
          CALL ABOR1('Unknown CDJBTYPE for data input')
        ENDIF
      ENDIF

!        1.2  Broadcast covariances on all PEs

      IF (LMESSP.AND.(NPROC>1)) THEN
        CALL COMMJBDAT(CDJBTYPE,NFLEVG,INMAXF,ZPDAT,
     &                   ZFCOVTPS,ZFCOVQ,ZFCOVD,ZFCOVP,ZFCOVO3)
      ENDIF

!        1.9 Determine model vertical geometry

      IF (CDJBTYPE=='NONSEP93') THEN
        CALL SUPRECOV(KPRT,.TRUE.,ZSIG,.TRUE.,ZVI,ZPDAT,NFLEVG+1,ILV100)
      ELSEIF (CDJBTYPE=='STABAL96') THEN
        CALL SUPRECOV(
     &              KPRT,.FALSE.,ZSIG,.FALSE.,ZVI,ZPDAT,NFLEVG+1,ILV100)
        WRITE(NULOUT,*) ' 100hPa is just below level no.',ILV100
        ILV100=0    ! temporary patch for historical reasons
      ENDIF

!---------------------------------------------------------------------------

!       2. Load covariance arrays

      IF (CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '2.Interpolate covariances on model ',
     &    'p-levels using PPINTP on left and right'
        IMN=MIN(NSMAX,INMAXF)
        PCOVTPS(:,:,:)=ZFCOVTPS(:,:,0:IMN)
        PCOVQ(:,:,:)  =ZFCOVQ(:,:,0:IMN)

      ELSEIF (CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) ' No vertical interpolation of covariances.'
        IF (NFLEVG/=NFLEVG) CALL ABOR1(
     &    'Vertical interpolation of Jb-STABAL is not implemented.')

!         P is vor, D is unbal div, TPS is unbal (T,Lnps), Q is q, O3 is unbal ozone.
        IMN=MIN(NSMAX,INMAXF)
        PCOVP(:,:,0:IMN)  =ZFCOVP(:,:,0:IMN)
        PCOVD(:,:,0:IMN)  =ZFCOVD(:,:,0:IMN)
        PCOVTPS(:,:,0:IMN)=ZFCOVTPS(:,:,0:IMN)
        PCOVQ(:,:,0:IMN)  =ZFCOVQ(:,:,0:IMN)
        IF (LSPO3) PCOVO3(:,:,0:IMN)  =ZFCOVO3(:,:,0:IMN)
      ENDIF

!         2.5  Prepare total energy weights if applicable

      IF (LJBENER.OR.(RAMENER>0.)) THEN
!       fill arrays with inverse of SCALP (total energy weights)
!       times 2n+1 times arbitrary scaling
        ALLOCATE( ZTEPCOVP(KLEV,KLEV,0:NSMAX),
     &     ZTEPCOVD(KLEV,KLEV,0:NSMAX),ZTEPCOVQ(KLEV,KLEV,0:NSMAX),
     &     ZTEPCOVTPS(KLEV+1,KLEV+1,0:NSMAX) )
        ZTEPCOVP  (:,:,:)=0.0
        ZTEPCOVD  (:,:,:)=0.0
        ZTEPCOVQ  (:,:,:)=0.0
        ZTEPCOVTPS(:,:,:)=0.0 
        DO JLEV=1,NFLEVG
          DO JN=1,NSMAX
            ZFAC=REAL(2*JN+1,JPKZ)/(RSCENER*(REDNMC**2))
            ZTEPCOVP  (JLEV,JLEV,JN)=-ZFAC/(RLAPIN(JN)*SIDELP(JLEV)/2.)
            ZTEPCOVD  (JLEV,JLEV,JN)=-ZFAC/(RLAPIN(JN)*SIDELP(JLEV)/2.)
            ZTEPCOVQ  (JLEV,JLEV,JN)= ZFAC
            ZTEPCOVTPS(JLEV,JLEV,JN)= ZFAC/(RCPD*SIDELP(JLEV)/SITR/2.)
          ENDDO
          IF (COEQTERM/=0) ZTEPCOVQ(JLEV,JLEV,:)=ZTEPCOVQ(JLEV,JLEV,:)/
     &         (COEQTERM*( (RLVTT**2)/(RCPD*SITR) )*SIDELP(JLEV)/2.)
        ENDDO
        DO JN=0,NSMAX
          ZFAC=REAL(2*JN+1,JPKZ)/(RSCENER*(REDNMC**2))
          ZTEPCOVTPS(NFLEVG+1,NFLEVG+1,:)=ZFAC/(SIRPRG/SIRPRN/2.)
        ENDDO
      ENDIF

!        2.6   Load energy coeffs or interpolate with static Jb ones
 
      IF ((CDJBTYPE=='STABAL96').AND.(RAMENER>0.)) THEN
        WRITE(NULOUT,*) '**WARNING** mixing stabal96 with energy coeffs'
        PCOVP  (:,:,:)=(1.-RAMENER)*PCOVP(:,:,:)+RAMENER*ZTEPCOVP(:,:,:)
        PCOVD  (:,:,:)=(1.-RAMENER)*PCOVD(:,:,:)+RAMENER*ZTEPCOVD(:,:,:)
        PCOVQ  (:,:,:)=(1.-RAMENER)*PCOVQ(:,:,:)+RAMENER*ZTEPCOVQ(:,:,:)
        PCOVTPS(:,:,:)=(1.-RAMENER)*PCOVTPS(:,:,:)+
     &                                         RAMENER*ZTEPCOVTPS(:,:,:)
      ELSEIF (CDJBTYPE=='TOTENRGY') THEN
        PCOVP  (:,:,:)=ZTEPCOVP  (:,:,:)
        PCOVD  (:,:,:)=ZTEPCOVD  (:,:,:)
        PCOVQ  (:,:,:)=ZTEPCOVQ  (:,:,:)
        PCOVTPS(:,:,:)=ZTEPCOVTPS(:,:,:)
        LSTABAL=.TRUE.
      ENDIF
!------------------------------------------------------------------------

!       3. Miscellaneous covariance preprocessing

      WRITE(NULOUT,*) '3.Covariance preprocessing :'

!          3.1 Large-scale hacking

      IF(CDJBTYPE=='NONSEP93')THEN
        WRITE(NULOUT,*) '  Do not use error statistics for n<2'
        DO JN=0,1
          PCOVTPS(:,:,JN)=PCOVTPS(:,:,2)
          PCOVQ  (:,:,JN)=PCOVQ  (:,:,2)
        ENDDO
      ENDIF

!          3.2 Wavenumber-wise extrapolations

      IF((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96').OR.
     &   (CDJBTYPE=='TOTENRGY'))THEN
        IF(NSMAX>INMAXF)THEN
          WRITE(NULOUT,*) '  Extrapolate statistics beyond n=',INMAXF
          DO JN=INMAXF+1,NSMAX
            PCOVTPS(:,:,JN)=PCOVTPS(:,:,INMAXF)
            PCOVQ  (:,:,JN)=PCOVQ  (:,:,INMAXF)
          ENDDO
          IF((CDJBTYPE=='STABAL96').OR.(CDJBTYPE=='TOTENRGY'))THEN
            DO JN=INMAXF+1,NSMAX
              PCOVP  (:,:,JN)=PCOVP  (:,:,INMAXF)
              PCOVD  (:,:,JN)=PCOVD  (:,:,INMAXF)
            ENDDO
            IF (LSPO3) THEN
              DO JN=INMAXF+1,NSMAX
                PCOVO3 (:,:,JN)=PCOVO3 (:,:,INMAXF)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!          3.3 Adjust standard dev of Ps and T so that the vertical SIGAM
!           integral integrates to zero on the interval Ps to top of
!           model. This is a condition for the P correlations to go
!           towards zero for large vertical separations.

      IF(CDJBTYPE=='NONSEP93')THEN
!       Prepare Ps->ln(Ps) conversion
        Z2LNPS=1.
        IF (NLOSP.EQ.1) Z2LNPS=VP00
        WRITE(NULOUT,*) '  Modify (T,Ps) variances in order to ',
     &                  'nullify SIGAM integral'
        DO JN=0,NSMAX
          DO J=1,NFLEVG+1
            ZVARTPS(J,JN) = SQRT(PCOVTPS(J,J,JN))
          ENDDO
          DO J2=1,NFLEVG+1
            DO J1=1,NFLEVG+1
              ZCORTPS(J1,J2) = PCOVTPS(J1,J2,JN)
     &                         /(ZVARTPS(J1,JN)*ZVARTPS(J2,JN))
            ENDDO
          ENDDO
          ZSUM= - SUM( ZSIG(1,1:NFLEVG)*ZCORTPS(NFLEVG+1,1:NFLEVG)
     &              *ZVARTPS(1:NFLEVG,JN) ) / ZSIG(1,NFLEVG+1)
          ZFAC=SQRT(ZVARTPS(NFLEVG+1,JN)/ZSUM)
          IF(KPRT.GE.2)
     &          WRITE(NULOUT,*) ' *ZFAC T AND PS: ',ZFAC,1./ZFAC

          ZVARTPS(1:NFLEVG,JN)=ZVARTPS(1:NFLEVG,JN)*ZFAC
          ZVARTPS(NFLEVG+1,JN)=ZVARTPS(NFLEVG+1,JN)/ZFAC * Z2LNPS
          DO J2=1,NFLEVG+1
            DO J1=1,NFLEVG+1
              PCOVTPS(J1,J2,JN) = ZCORTPS(J1,J2)
     &                            *ZVARTPS(J1,JN)*ZVARTPS(J2,JN)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!          3.4 Reset q correlations to zero in the stratosphere (above 100hPa)

!     ILV100 has been precomputed in SUPRECOV
      DO J1=1,ILV100
        PCOVQ(J1,J1+1:NFLEVG,:)=0.
        PCOVQ(J1+1:NFLEVG,J1,:)=0.
      ENDDO

!------------------------------------------------------------------------

!       4. (T,Ps)->(P) conversion and inverse operator using SIGAM matrix

      IF (CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '4.Conversion from (T,Ps) to (P) covariances'
        WRITE(NULOUT,*) '  For each wavenumber n, compute',
     &           ' FP2TPS=COVTPS * (ZSIG**T) * (COVP**[-1])'
        DO JN=0,NSMAX
          CALL MXMAOP(PCOVTPS(1,1,JN),1,NFLEVG+1,ZSIG,NFLEVG,1,
     &                ZTM,1,NFLEVG+1,NFLEVG+1,NFLEVG+1,NFLEVG)
          CALL MXMAOP(ZSIG,1,NFLEVG,ZTM,1,NFLEVG+1,
     &                ZCOVP,1,NFLEVG,NFLEVG,NFLEVG+1,NFLEVG)
          PCOVP(:,:,JN)=ZCOVP(:,:)
          ZDET=0.
          ZEPS=100.*TINY(ZEPS)
          ZCOVPI(:,:)=ZCOVP(:,:)
          CALL MINV(ZCOVPI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
          CALL MXMAOP(ZTM,1,NFLEVG+1,ZCOVPI,1,NFLEVG,
     &                FP2TPS(1,1,JN),1,NFLEVG+1,NFLEVG+1,NFLEVG,NFLEVG)
        ENDDO
      ENDIF
!------------------------------------------------------------------------

!       5.  Any other covariance preprocessing

      IF(CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '5. Use P statistics for unbalanced mass ',
     &                'and divergence'

!FB      ** This is wrong ! What we should do is copy the covs normalized
!FB         by 2n+1, so now we have 5/3 times too much variance at n=1
!FB         (and 5 times too much at n=0). Perhaps this explains the
!FB         large-scale fiddling in costrajg, but we better not touch anything
!FB         before an extensive revalidation of the assimilation
!FB         behaviour... (pointed out by P.Courtier on 31 Jul 96 on the 
!FB         phone from Canada !) **

        PCOVU(:,:,:)=PCOVP(:,:,:)
        PCOVD(:,:,:)=PCOVP(:,:,:)

      ELSEIF((CDJBTYPE=='STABAL96').OR.(CDJBTYPE=='TOTENRGY')) THEN
!       Security : force dummy covariances for vor/div at n=0
        PCOVP(:,:,0)=0.
        PCOVD(:,:,0)=0.
        DO JJ=1,NFLEVG
          PCOVP(JJ,JJ,0)=1.
          PCOVD(JJ,JJ,0)=1.
        ENDDO
!       Dummy covariances for old mass
        PCOVU(:,:,:)=0.
        DO JJ=1,NFLEVG
          PCOVU(JJ,JJ,:)=1.
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE SUJBDAT
