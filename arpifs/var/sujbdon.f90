SUBROUTINE SUJBDON(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,KLEV,KNUMB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMJG    , ONLY : LGSA     ,FP2TPS
USE YOMLUN   , ONLY : NULOUT   ,NULTMP
USE YOMGEM   , ONLY : VP00
USE YOMDYN   , ONLY : NLOSP

#ifdef DOC
!**** *SUJBDON* - Input data for the background constraint Jb in France

!     Purpose. Read and prepare data for the error covariance model.
!     --------

!     Interface. CALL SUJBDON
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
!     97-08-12 P.MOLL : creation of the clone of SUJBDAT 
!     97-11-18 F. Veerse : Remove ZFCOVP,ZFCOVD
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KNUMB


!        Arguments
CHARACTER*10, INTENT(IN) :: CDJBTYPE
INTEGER_M, INTENT(IN) :: KPRT
REAL_B, INTENT(OUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),&
    &PCOVP(KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),&
    &PCOVD(KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1)

!        file-specific data

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JP27

PARAMETER (JP27=27)
REAL_B,ALLOCATABLE :: ZFCOVTPS(:,:,:),ZFCOVUM(:,:,:),ZFCOVQ(:,:,:)
!        binary file-specific data
REAL_B :: ZPDAT(JP27+1),ZP28(JP27+1)
!     Define pressure levels (ZP28), of stat-files
!     Hard-coded unfortunately, because the information is not
!     available on the binary NONSEP93 stat-files themselves.

INTEGER_M :: IN0(NFLEVG+1), IN1(NFLEVG+1)
REAL_B ::    ZFN0(NFLEVG+1), ZFN1(NFLEVG+1), ZFN(NFLEVG+1)

DATA ZP28 /999.9999998311_JPRB,4182.1498056476_JPRB,7518.9960228572_JPRB,&
 &11185.5640119850_JPRB,15154.3327382085_JPRB,19389.2036854690_JPRB,&
 &23852.2122471256_JPRB,28504.7870305851_JPRB,33308.1107345792_JPRB,&
 &38223.2510477344_JPRB,43211.2160482889_JPRB,48232.9803923843_JPRB,&
 &53249.4987660302_JPRB,58221.7132591880_JPRB,63110.5575792624_JPRB,&
 &67876.9595577870_JPRB,72481.8426680882_JPRB,76886.1269539469_JPRB,&
 &81050.7295463858_JPRB,84936.5648868736_JPRB,88504.5447966652_JPRB,&
 &91715.5783330924_JPRB,94530.5714477347_JPRB,96910.4264751780_JPRB,&
 &98816.0413682563_JPRB,100208.3086177721_JPRB,101048.1137332381_JPRB,&
 &101325._JPRB/
!        GSA file-specific data
CHARACTER CLID*10,CLCOM*70

!       Specific data to use of internal post-processing for interpolation
REAL_B :: ZVI(NFLEVG+1,JP27+1), ZTMI(JP27+1,NFLEVG+1)

!       Specific data for (T,Ps) adjustment and q resetting
REAL_B :: ZVARTPS(NFLEVG+1,0:NSMAX),ZCORTPS(NFLEVG+1,NFLEVG+1)
REAL_B :: ZVARQ(NFLEVG,0:NSMAX),ZCORQ(NFLEVG,NFLEVG)
REAL_B :: ZSUM,ZFAC,Z2LNPS

!       Specific data for (T,Ps)->(P) conversion
REAL_B :: ZSIG(NFLEVG,NFLEVG+1), ZTM(NFLEVG+1,NFLEVG)
REAL_B :: ZCOVP(NFLEVG,NFLEVG), ZCOVPI(NFLEVG,NFLEVG)
REAL_B :: ZDET, ZEPS, ZWORK(2*NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILV100, IMN, IN, ISTMF, ITRUNC, J, J1, J2, JLE, JN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINTP


!     -----------------------------------------------------------------

!        0. Describe initialization method

IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
       &CALL ABOR1('BAD INTERFACE TO SUJBDON')

WRITE(NULOUT,*) 'SUJBDON: Jb data is initialized as follows:'
IF (CDJBTYPE=='NONSEP93') THEN
  WRITE(NULOUT,*) '   covP  = sigam.adjust.covTps(nlev,nlev,n)'
  WRITE(NULOUT,*) '   covUM = covP'
  WRITE(NULOUT,*) '   covD  = covP'
  WRITE(NULOUT,*) '   covQ  = covq(nlev,nlev,n)'
ELSE
  CALL ABOR1('Unknown Jb data config')
ENDIF

!     -----------------------------------------------------------------

!        1. Read raw data

!           1.0 Allocate raw data arrays

!         Stat-file resolution (needs to be predefined for COMMJBDON)
ITRUNC=106
ALLOCATE(ZFCOVTPS(JP27+1,JP27+1,0:ITRUNC))
ALLOCATE(ZFCOVQ(JP27,JP27,0:ITRUNC))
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
  READ(NULTMP) ISTMF
  READ(NULTMP)
  READ(NULTMP) ZFCOVTPS
  CLOSE(UNIT=NULTMP)
  OPEN(UNIT=NULTMP,FILE='covq',FORM='UNFORMATTED')
  READ(NULTMP)
  READ(NULTMP)
  READ(NULTMP) ZFCOVQ
  CLOSE(UNIT=NULTMP)
  ZPDAT(:)=ZP28(:)

ELSE
  CALL ABOR1('Unknown CDJBTYPE for data input')
ENDIF

!        1.9 Prepare preprocessing operators

IF (CDJBTYPE=='NONSEP93') THEN
!     This switch activates the preparation of internal post-processing
  LLINTP=.TRUE.
  CALL SUPRECOV(KPRT,.TRUE.,ZSIG,LLINTP,ZVI,ZPDAT,JP27+1,ILV100)
ENDIF

!---------------------------------------------------------------------------

!       2. Vertical interpolation of raw data onto model std p-levels

IF (CDJBTYPE=='NONSEP93') THEN
  WRITE(NULOUT,*) ' No vertical interpolation of covariances.'

!         P is vor, D is unbal div, TPS is unbal (T,Lnps), Q is q.
  IMN=MIN(NSMAX,ITRUNC)
  PCOVTPS(:,:,0:IMN)=ZFCOVTPS(:,:,0:IMN)
  PCOVQ(:,:,0:IMN)  =ZFCOVQ(:,:,0:IMN)

ENDIF

!------------------------------------------------------------------------

!       3. Miscellaneous covariance preprocessing

WRITE(NULOUT,*) '3.Covariance preprocessing :'

!          3.1 Large-scale hacking

IF(CDJBTYPE=='NONSEP93')THEN
  WRITE(NULOUT,*) '  Do not use error statistics for n<2',&
   &' (sampling problem)'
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

!          3.3 . Redressement des spectres calcules a M.F

! Verrue en attendant mieux
ISTMF=1

IF(CDJBTYPE=='NONSEP93' .AND. ISTMF == 1)THEN

  DO JLE=1,NFLEVG+1
    IN0(JLE)=30
    ZFN0(JLE)=0.30_JPRB
    IN1(JLE)=100
    ZFN1(JLE)=_ONE_
  ENDDO

  IN0(NFLEVG+1)=30
  ZFN0(NFLEVG+1)=0.30_JPRB

  IN1(1)=8
  ZFN1(1)=.12_JPRB
  IN1(2)=8
  ZFN1(2)=.23_JPRB
  IN1(3)=8
  ZFN1(3)=.21_JPRB

  DO JN=0,NSMAX
    IN=MAX(1,JN)

    DO JLE=1,NFLEVG+1
      IF(IN >= IN0(JLE))THEN
        ZFN(JLE)=( REAL(IN,JPRB)/REAL(IN0(JLE),JPRB) )**&
         &(LOG(ZFN0(JLE))/LOG(REAL(NSMAX,JPRB)/REAL(IN0(JLE),JPRB)))
      ELSE
        ZFN(JLE)=_ONE_
      ENDIF
      IF(IN >= IN1(JLE))THEN
        ZFN(JLE)=ZFN(JLE)*( REAL(IN,JPRB)/REAL(IN1(JLE),JPRB) )**&
         &(LOG(ZFN1(JLE))/LOG( REAL(NSMAX,JPRB)/REAL(IN1(JLE),JPRB)))
      ENDIF
    ENDDO

    DO J2=1,NFLEVG+1
      DO J1=1,NFLEVG+1
        PCOVTPS(J1,J2,JN)=PCOVTPS(J1,J2,JN)/SQRT(ZFN(J1)*ZFN(J2))
      ENDDO
    ENDDO
    DO J2=1,NFLEVG
      DO J1=1,NFLEVG
        PCOVQ(J1,J2,JN)=PCOVQ(J1,J2,JN)/SQRT(ZFN(J1)*ZFN(J2))
      ENDDO
    ENDDO
  ENDDO

ENDIF

!          3.4 Adjust standard dev of Ps and T so that the vertical SIGAM
!           integral integrates to zero on the interval Ps to top of
!           model. This is a condition for the P correlations to go
!           towards zero for large vertical separations.

IF(CDJBTYPE=='NONSEP93')THEN
!       Prepare Ps->ln(Ps) conversion
  Z2LNPS=_ONE_
  IF (NLOSP == 1) Z2LNPS=VP00
  WRITE(NULOUT,*) '  Modify (T,Ps) variances in order to ',&
   &'nullify SIGAM integral'
  DO JN=0,NSMAX
    DO J=1,NFLEVG+1
      ZVARTPS(J,JN) = SQRT(PCOVTPS(J,J,JN))
    ENDDO
    DO J2=1,NFLEVG+1
      DO J1=1,NFLEVG+1
        ZCORTPS(J1,J2) = PCOVTPS(J1,J2,JN)/(ZVARTPS(J1,JN)*ZVARTPS(J2,JN))
      ENDDO
    ENDDO
    ZSUM= - SUM( ZSIG(1,1:NFLEVG)*ZCORTPS(NFLEVG+1,1:NFLEVG)&
     &*ZVARTPS(1:NFLEVG,JN) ) / ZSIG(1,NFLEVG+1)
    ZFAC=SQRT(ZVARTPS(NFLEVG+1,JN)/ZSUM)
    IF(KPRT >= 2)WRITE(NULOUT,*) ' *ZFAC T AND PS: ',ZFAC,_ONE_/ZFAC

    ZVARTPS(1:NFLEVG,JN)=ZVARTPS(1:NFLEVG,JN)*ZFAC
    ZVARTPS(NFLEVG+1,JN)=ZVARTPS(NFLEVG+1,JN)/ZFAC * Z2LNPS
    DO J2=1,NFLEVG+1
      DO J1=1,NFLEVG+1
        PCOVTPS(J1,J2,JN) = ZCORTPS(J1,J2)*ZVARTPS(J1,JN)*ZVARTPS(J2,JN)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!          3.5 Reset q correlations to zero in the stratosphere (above 100hPa)

!     ILV100 has been precomputed in SUPRECOV
DO J1=1,ILV100
  PCOVQ(J1,J1+1:NFLEVG,:)=_ZERO_
  PCOVQ(J1+1:NFLEVG,J1,:)=_ZERO_
ENDDO

!------------------------------------------------------------------------

!       4. (T,Ps)->(P) conversion and inverse operator using SIGAM matrix

IF (CDJBTYPE=='NONSEP93') THEN
  WRITE(NULOUT,*) '4.Conversion from (T,Ps) to (P) covariances'
  WRITE(NULOUT,*) '  For each wavenumber n, compute',&
   &' FP2TPS=COVTPS * (ZSIG**T) * (COVP**[-1])'
  DO JN=0,NSMAX
    CALL MXMAOP(PCOVTPS(1,1,JN),1,NFLEVG+1,ZSIG,NFLEVG,1,&
     &ZTM,1,NFLEVG+1,NFLEVG+1,NFLEVG+1,NFLEVG)
    CALL MXMAOP(ZSIG,1,NFLEVG,ZTM,1,NFLEVG+1,&
     &ZCOVP,1,NFLEVG,NFLEVG,NFLEVG+1,NFLEVG)
    PCOVP(:,:,JN)=ZCOVP(:,:)
    ZDET=_ZERO_
    ZEPS=100._JPRB*TINY(ZEPS)
    ZCOVPI(:,:)=ZCOVP(:,:)
    CALL MINV(ZCOVPI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
    CALL MXMAOP(ZTM,1,NFLEVG+1,ZCOVPI,1,NFLEVG,&
     &FP2TPS(1,1,JN),1,NFLEVG+1,NFLEVG+1,NFLEVG,NFLEVG)
  ENDDO
ENDIF
!------------------------------------------------------------------------

!       5.  Any other covariance preprocessing

IF(CDJBTYPE=='NONSEP93') THEN
  WRITE(NULOUT,*) '5. Use P statistics for unbalanced mass ','and divergence'

!FB      ** This is wrong ! What we should do is copy the covs normalized
!FB         by 2n+1, so now we have 5/3 times too much variance at n=1
!FB         (and 5 times too much at n=0). Perhaps this explains the
!FB         large-scale fiddling in costrajg, but we better not touch anything
!FB         before an extensive revalidation of the assimilation
!FB         behaviour... (pointed out by P.Courtier on 31 Jul 96 on the 
!FB         phone from Canada !) **

  PCOVU(:,:,:)=PCOVP(:,:,:)
  PCOVD(:,:,:)=PCOVP(:,:,:)

ENDIF

RETURN
END SUBROUTINE SUJBDON
