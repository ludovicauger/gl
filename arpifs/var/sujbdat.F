      SUBROUTINE SUJBDAT(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   KLEV,KNUMB)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : NPROC
      USE YOMJG    , ONLY : LGSA     ,FP2TPS
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : VP00
      USE YOMDYN   , ONLY : NLOSP
      USE YOMMP    , ONLY : MYPROC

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
!     96-05-05 L. Isaksen : Adapted for Message Passing
!     96-10-15 J. Derber : statistical balance configuration
!     96-11-11 F. Bouttier : GSA files for statistical balance
!     97-11-13 JN.Thepaut  : Correction of spectra at DMN (Not to be merged !)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(OUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVP(KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),
     &    PCOVD(KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1)

!        file-specific data
      PARAMETER (JP31=27)
      REAL,ALLOCATABLE :: ZFCOVTPS(:,:,:),ZFCOVUM(:,:,:),ZFCOVD(:,:,:),
     &                    ZFCOVQ(:,:,:)  ,ZFCOVP (:,:,:)
!        binary file-specific data
      REAL ZPDAT(JP31+1)
      REAL , DIMENSION(JP31+1) :: ZP32=(/
     &          999.9999998311, 4182.1498056476, 7518.9960228572,
     &        11185.5640119850,15154.3327382085,19389.2036854690,
     &        23852.2122471256,28504.7870305851,33308.1107345792,
     &        38223.2510477344,43211.2160482889,48232.9803923843,
     &        53249.4987660302,58221.7132591880,63110.5575792624,
     &        67876.9595577870,72481.8426680882,76886.1269539469,
     &        81050.7295463858,84936.5648868736,88504.5447966652,
     &        91715.5783330924,94530.5714477347,96910.4264751780,
     &        98816.0413682563,100208.3086177721,101048.1137332381,
     &        101325./)
!     Define pressure levels (ZP32), of stat-files
!     Hard-coded unfortunately, because the information is not
!     available on the binary NONSEP93 stat-files themselves.
!     + define functions to correct the spectra
      INTEGER IN0(NFLEVG+1), IN1(NFLEVG+1)
      REAL    ZFN0(NFLEVG+1), ZFN1(NFLEVG+1), ZFN(NFLEVG+1)
!
!     REAL , DIMENSION(JP31+1) :: ZP32=(/
!    &    1000.0,3000.0,5000.0,7000.0,9007.9,11066.,13240.,
!    &    15579.,18115.,20865.,23833.,27015.,30405.,33989.,37755.,
!    &    41688.,45774.,50000.,54350.,58807.,63351.,67958.,72593.,
!    &    77211.,81752.,86138.,90263.,93995.,97166.,99565.,
!    &    100934.,101325./)

!        GSA file-specific data
      CHARACTER CLID*10,CLCOM*70

!       Specific data to use of internal post-processing for interpolation
      REAL ZVI(NFLEVG+1,JP31+1), ZTMI(JP31+1,NFLEVG+1)

!       Specific data for (T,Ps) adjustment and q resetting
      REAL ZVARTPS(NFLEVG+1,0:NSMAX),ZCORTPS(NFLEVG+1,NFLEVG+1)
      REAL ZSUM,ZFAC,Z2LNPS

!       Specific data for (T,Ps)->(P) conversion
      REAL ZSIG(NFLEVG,NFLEVG+1), ZTM(NFLEVG+1,NFLEVG)
      REAL ZCOVP(NFLEVG,NFLEVG), ZCOVPI(NFLEVG,NFLEVG)
      REAL ZDET, ZEPS, ZWORK(2*NFLEVG)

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
      ELSE
        CALL ABOR1('Unknown Jb data config')
      ENDIF

!     -----------------------------------------------------------------

!        1. Read raw data

!           1.0 Allocate raw data arrays

!         Stat-file resolution (needs to be predefined for COMMJBDAT)
      ITRUNC=106
      ALLOCATE(ZFCOVTPS(JP31+1,JP31+1,0:ITRUNC))
      ALLOCATE(ZFCOVQ(JP31,JP31,0:ITRUNC))
      IF(CDJBTYPE=='STABAL96')THEN
        ALLOCATE(ZFCOVD (JP31,JP31,0:ITRUNC))
        ALLOCATE(ZFCOVP (JP31,JP31,0:ITRUNC))
      ENDIF
      WRITE(NULOUT,*) ' expected data truncation=',ITRUNC

!           1.1 Read NONSEP93 files

!       Read covariances for all n : 
!       Temperature, Ps (TPS) and   Specific humidity (Q)
!       Unbalanced mass (UM) and Divergence (D) not used for the time being

!       Switch LGSA selects old or new cov file format reading. The old 
!       option (LGSA=.F.) is the default, left only for backwards compatibility

!           1.1.1 Old binary files

      IF((CDJBTYPE=='NONSEP93').AND..NOT.LGSA)THEN
        WRITE(NULOUT,*) '1.Reading NONSEP93 T,Ps and q binary files'
        OPEN(UNIT=NULTMP,FILE='covtps',FORM='UNFORMATTED')
        READ(NULTMP)
        READ(NULTMP)
        READ(NULTMP) ZFCOVTPS
        CLOSE(UNIT=NULTMP)
        OPEN(UNIT=NULTMP,FILE='covq',FORM='UNFORMATTED')
        READ(NULTMP)
        READ(NULTMP)
        READ(NULTMP) ZFCOVQ
        CLOSE(UNIT=NULTMP)
        ZPDAT(:)=ZP32(:)

!           1.1.2 New GSA files

      ELSEIF((CDJBTYPE=='NONSEP93').AND.LGSA)THEN
        IF (MYPROC.EQ.1) THEN
          WRITE(NULOUT,*) '1.Reading NONSEP93 T,Ps and q GSA files'
!         GSA file header
          OPEN(NULTMP,FILE='nonsep93.cv',FORM='unformatted')
          READ(NULTMP) CLID
          WRITE(NULOUT,*) 'GSA ID=',CLID
          IF(CLID.NE.'NONSEP93') CALL ABOR1('Bad ID in GSA file')
          READ(NULTMP) CLCOM
          WRITE(NULOUT,*) ' Description : ',CLCOM
          READ(NULTMP) IORIG,IDATE,ITIME,INBSET
          WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME

!         GSA set 1 header : vertical level definition
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF ((IDIM1.NE.IDIM2).OR.(IPAR1.NE.IPAR2)
     &     .OR.(ITYPDI1.NE.ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')
          WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
          IF(IDIM1.LE.0) CALL ABOR1(' Bad matrix dimensions')
          IF(IDIM1.NE.JP31+1) CALL ABOR1('code/data dim mismatch')
          READ(NULTMP) (ZPDAT(JJ),JJ=1,IDIM1)
          READ(NULTMP)
          IF(ITYPDI1.NE.1) CALL ABOR1('Matrix not on pressure levels')
          IF(KPRT.GE.1) WRITE(NULOUT,*) ' Matrix input p-levs=',ZPDAT(:)

!          GSA (T,LnPs) covariance matrices, set 1
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVTPS(JJ,JK,JN),JJ=1,JP31+1),JK=1,JP31+1),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO

!         GSA set 2 (do not recheck header)
          READ(NULTMP)
          READ(NULTMP)
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVQ(JJ,JK,JN),JJ=1,JP31),JK=1,JP31),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO
          CLOSE(NULTMP)
        ENDIF
        IF (NPROC.GT.1) THEN
          CALL COMMJBDAT(CDJBTYPE,JP31,ITRUNC,ZPDAT,
     &                   ZFCOVTPS,ZFCOVQ,ZFCOVD,ZFCOVP)
        ENDIF

!           1.2 Read STABAL96 files

!               1.2.1 Old STABAL binary files

      ELSEIF((CDJBTYPE=='STABAL96').AND..NOT.LGSA)THEN
        WRITE(NULOUT,*) '1.Reading STABAL96 binary files'
        OPEN(UNIT=NULTMP,FILE='covtps',FORM='UNFORMATTED')
        READ(NULTMP) ZFCOVTPS
        CLOSE(UNIT=NULTMP)
        OPEN(UNIT=NULTMP,FILE='covd',FORM='UNFORMATTED')
        READ(NULTMP) ZFCOVD
        CLOSE(UNIT=NULTMP)
        OPEN(UNIT=NULTMP,FILE='covq',FORM='UNFORMATTED')
        READ(NULTMP) ZFCOVQ
        CLOSE(UNIT=NULTMP)
        OPEN(UNIT=NULTMP,FILE='covv',FORM='UNFORMATTED')
        READ(NULTMP) ZFCOVP
        CLOSE(UNIT=NULTMP)
        ZPDAT(:)=ZP32(:)

!             1.2.2 GSA files for STABAL

      ELSEIF((CDJBTYPE=='STABAL96').AND.LGSA)THEN
        IF (MYPROC==1) THEN
          WRITE(NULOUT,*) '1.Reading STABAL96 GSA covariances'
!         GSA file header
          OPEN(NULTMP,FILE='stabal96.cv',FORM='unformatted')
          READ(NULTMP) CLID
          WRITE(NULOUT,*) 'GSA ID=',CLID
          IF(CLID/='STABAL96') CALL ABOR1('Bad ID in GSA file')
          READ(NULTMP) CLCOM
          WRITE(NULOUT,*) ' Description : ',CLCOM
          READ(NULTMP) IORIG,IDATE,ITIME,INBSET
          WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME

!         GSA set 1 header : vertical level definition
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)
     &     .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')
          WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
          IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
          IF(IDIM1/=JP31) CALL ABOR1('code/data dim mismatch')
          READ(NULTMP)
          READ(NULTMP)
          IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
          IF(IPAR1/=4) CALL ABOR1('Not vorticity in GSA set 1')

!          GSA set 1: reading vorticity covariance matrices
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVP(JJ,JK,JN),JJ=1,JP31),JK=1,JP31),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 1')
          ENDDO

!         GSA set 2 : expecting unbalanced div
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=12) CALL ABOR1('Not unbal div in GSA set 2')
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVD(JJ,JK,JN),JJ=1,JP31),JK=1,JP31),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO

!         GSA set 3 : expecting unbalanced T,lnps with level def
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=14) CALL ABOR1('Not unbal T,lnps in GSA set 3')
          IF(IDIM1/=JP31+1) CALL ABOR1('code/data dim mismatch')
          READ(NULTMP) (ZPDAT(JJ),JJ=1,IDIM1)
          READ(NULTMP)
          IF(KPRT>=1) WRITE(NULOUT,*) ' Matrix input p-levs=',ZPDAT(:)
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVTPS(JJ,JK,JN),JJ=1,JP31+1),JK=1,JP31+1),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO

!         GSA set 4 : expecting q
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=3) CALL ABOR1('Not unbal q in GSA set 4')
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVQ(JJ,JK,JN),JJ=1,JP31),JK=1,JP31),
     &       ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO
          CLOSE(NULTMP)
        ENDIF
        IF (NPROC.GT.1) THEN
          CALL COMMJBDAT(CDJBTYPE,JP31,ITRUNC,ZPDAT,
     &                   ZFCOVTPS,ZFCOVQ,ZFCOVD,ZFCOVP)
        ENDIF

      ELSE
        CALL ABOR1('Unknown CDJBTYPE for data input')
      ENDIF

!        1.9 Prepare preprocessing operators

      ILV100=0

      IF (CDJBTYPE=='NONSEP93') THEN
!     This switch activates the preparation of internal post-processing
        LLINTP=.TRUE.
        CALL SUPRECOV(KPRT,.TRUE.,ZSIG,LLINTP,ZVI,ZPDAT,JP31+1,ILV100)
      ENDIF

!---------------------------------------------------------------------------

!       2. Vertical interpolation of raw data onto model std p-levels

      IF (CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '2.Interpolate covariances on model ',
     &    'p-levels using PPINTP on left and right'
        DO JN=0,MIN(NSMAX,ITRUNC)
!       Apply the vertical interp operator and its transpose to covariances
!          Do (T,Ps) covariances
          CALL MXMAOP(ZFCOVTPS(1,1,JN),1,JP31+1,ZVI,NFLEVG+1,1,
     &                ZTMI,1,JP31+1,JP31+1,JP31+1,NFLEVG+1)
          CALL MXMAOP(ZVI,1,NFLEVG+1,ZTMI,1,JP31+1,
     &          PCOVTPS(1,1,JN),1,NFLEVG+1,NFLEVG+1,JP31+1,NFLEVG+1)
!          Do q covariances
          CALL MXMAOP(ZFCOVQ(1,1,JN),1,JP31,ZVI,NFLEVG+1,1,
     &                ZTMI,1,JP31+1,JP31,JP31,NFLEVG)
          CALL MXMAOP(ZVI,1,NFLEVG+1,ZTMI,1,JP31+1,
     &                PCOVQ(1,1,JN),1,NFLEVG,NFLEVG,JP31,NFLEVG)
        ENDDO

      ELSEIF (CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) ' No vertical interpolation of covariances.'
        IF (NFLEVG/=JP31) CALL ABOR1(
     &    'Vertical interpolation of Jb-STABAL is not implemented.')

!         P is vor, D is unbal div, TPS is unbal (T,Lnps), Q is q.
        IMN=MIN(NSMAX,ITRUNC)
        PCOVP(:,:,0:IMN)  =ZFCOVP(:,:,0:IMN)
        PCOVD(:,:,0:IMN)  =ZFCOVD(:,:,0:IMN)
        PCOVTPS(:,:,0:IMN)=ZFCOVTPS(:,:,0:IMN)
        PCOVQ(:,:,0:IMN)  =ZFCOVQ(:,:,0:IMN)
      ENDIF

!------------------------------------------------------------------------

!       3. Miscellaneous covariance preprocessing

      WRITE(NULOUT,*) '3.Covariance preprocessing :'

!          3.1 Large-scale hacking

      IF(CDJBTYPE=='NONSEP93')THEN
        WRITE(NULOUT,*) '  Do not use error statistics for n<2',
     &                  ' (sampling problem)'
        DO JN=0,1
          PCOVTPS(:,:,JN)=PCOVTPS(:,:,2)
          PCOVQ  (:,:,JN)=PCOVQ  (:,:,2)
        ENDDO
      ENDIF

!          3.2 Wavenumber-wise extrapolations

      IF((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96'))THEN
        IF(NSMAX>ITRUNC)THEN
          WRITE(NULOUT,*) '  Extrapolate statistics beyond n=',ITRUNC
          DO JN=ITRUNC+1,NSMAX
            PCOVTPS(:,:,JN)=PCOVTPS(:,:,ITRUNC)
            PCOVQ  (:,:,JN)=PCOVQ  (:,:,ITRUNC)
          ENDDO
          IF(CDJBTYPE=='STABAL96')THEN
            DO JN=ITRUNC+1,NSMAX
              PCOVP  (:,:,JN)=PCOVP  (:,:,ITRUNC)
              PCOVD  (:,:,JN)=PCOVD  (:,:,ITRUNC)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
!
!          3.2.2 Correction to the spectra at M.F.
!
! Verrue en attendant mieux/Waiting for something better...


        DO JLE=1,NFLEVG+1
          IN0(JLE)=15
          ZFN0(JLE)=0.35
          IN1(JLE)=100
          ZFN1(JLE)=1.
        ENDDO

        IN0(NFLEVG+1)=15
        ZFN0(NFLEVG+1)=0.35

        IN1(1)=8
        ZFN1(1)=.12
        IN1(2)=8
        ZFN1(2)=.23
        IN1(3)=8
        ZFN1(3)=.21

        DO JN=0,NSMAX
        IN=MAX(1,JN)

          DO JLE=1,NFLEVG+1
            IF(IN.GE.IN0(JLE))THEN
              ZFN(JLE)=( FLOAT(IN)/FLOAT(IN0(JLE)) )**
     &           (ALOG(ZFN0(JLE))/ALOG(FLOAT(NSMAX)/FLOAT(IN0(JLE))))
            ELSE
              ZFN(JLE)=1.
            ENDIF
            IF(IN.GE.IN1(JLE))THEN
              ZFN(JLE)=ZFN(JLE)*( FLOAT(IN)/FLOAT(IN1(JLE)) )**
     &           (ALOG(ZFN1(JLE))/ALOG( FLOAT(NSMAX)/FLOAT(IN1(JLE))))
            ENDIF
          ENDDO

          DO J2=1,NFLEVG+1
            DO J1=1,NFLEVG+1
              PCOVTPS(J1,J2,JN)=PCOVTPS(J1,J2,JN)/SQRT(ZFN(J1)*ZFN(J2))
            ENDDO
          ENDDO
          DO J2=1,NFLEVG
            DO J1=1,NFLEVG
              PCOVP(J1,J2,JN)=PCOVP(J1,J2,JN)/SQRT(ZFN(J1)*ZFN(J2))
              PCOVD(J1,J2,JN)=PCOVD(J1,J2,JN)/SQRT(ZFN(J1)*ZFN(J2))
              PCOVQ(J1,J2,JN)=PCOVQ(J1,J2,JN)/SQRT(ZFN(J1)*ZFN(J2))
            ENDDO
          ENDDO
        ENDDO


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

!          3.4 Reset q correlations to zero in the stratosphere (above 100hPa)

!     ILV100 has been precomputed in SUPRECOV
        DO J1=1,ILV100
          PCOVQ(J1,J1+1:NFLEVG,:)=0.
          PCOVQ(J1+1:NFLEVG,J1,:)=0.
        ENDDO
      ENDIF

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

      ELSEIF(CDJBTYPE=='STABAL96') THEN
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
