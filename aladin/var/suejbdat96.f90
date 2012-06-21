      SUBROUTINE SUEJBDAT96(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,
     &                      PCOVQ,KLEV,KNUMB)

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX   ,NMSMAX
      USE YOMCT0   , ONLY : NPROC
      USE YOMJG    , ONLY : LGSA     ,FP2TPS
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : VP00     ,VAH     ,VBH
      USE YOMDYN   , ONLY : NLOSP
      USE YOMMP    , ONLY : MYPROC
      USE YEMLAP   , ONLY : NCPLM

#ifdef DOC
!**** *SUEJBDAT* - Input data for the background constraint Jb for Aladin
!
!    Purpose. Read and prepare data for the error covariance model.
!    --------
!
!    Interface. CALL SUEJBDAT96
!    ----------
!
!    Implicit arguments : common YOMJG and related files.
!    --------------------
!
!    Explicit arguments : In : CDJBTYPE = type of setups 
!    -------------------- In : KPRT = print level
!                         Out : PCOVx   = covariances for parameter x
!
!    Method.
!    -------
!    0. Initialize Jb type and general-purpose data.
!    1. Read data from Jbtype-dependent files.
!    2. Checks the geometry correspondance between model setup and files
!       (there is no interpolation!!!) - NOT YET DONE for STABAL96 !!!
!    3. Perform a set of Jbtype-dependent monkey business like :
!          Map covariances onto model spectral representation.
!          Correct (T,Ps) covariances for hydrostati!balance.
!    4. Convert (T,Ps) into P covariances, simultaneously computing
!       the P->(T,Ps) operator.
!       
!
!    Externals: see below.
!    ----------
!                       v 
!    Author : G. Gregoric, based on SUJBCOV and SUNSFCE
!    -------- 
!
!    Modifications :
!    ---------------
!    97-06-16 Original
!    98-04-20  M.Siroka : implementation of new Jb
!    98-06-24  M.Siroka : checking domain params. (EDOG routine)
!    ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!  Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(OUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVP(KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),
     &    PCOVD(KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1)
!
!  file-specific data
      PARAMETER (JP31=27)
      REAL ZPDAT(JP31+1)
      REAL,ALLOCATABLE :: ZFCOVTPS(:,:,:) , ZFCOVQ(:,:,:),
     &                    ZFCOVP  (:,:,:) , ZFCOVD(:,:,:)
!
!  GSA file-specific data
      CHARACTER CLID*10,CLCOM*70
!
#include "fkstar.h"
!
!    -----------------------------------------------------------------
!
!       0. Describe initialization method
!
      IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     &       CALL ABOR1('BAD INTERFACE TO SUEJBDAT')
!
      WRITE(NULOUT,*) 'SUEJBDAT: Jb data is initialized as follows:'
      IF (CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) '   B E  C A R E F U L ! ! ! ! ! ! !    '  
        WRITE(NULOUT,*) ' STABAL96 IS UNDER CONSTRUCTION FOR ALADIN ' 
!        CALL ABOR1 ('  STABAL96 not implemented in Aladin yet')
      ELSE
        CALL ABOR1('Unknown Jb data config')
      ENDIF
!
!    -----------------------------------------------------------------
!
!  only the 'STABAL96' & LGSA=.TRUE. option is implemented
!
      IF ((CDJBTYPE=='STABAL96').AND.LGSA) THEN
!
!  1. Read raw data
!
!  1.0 Allocate raw data arrays
!
        ITRUNC=NSMAX
        ALLOCATE(ZFCOVTPS(JP31+1,JP31+1,0:ITRUNC))
        ALLOCATE(ZFCOVQ(JP31,JP31,0:ITRUNC))
        ALLOCATE(ZFCOVD (JP31,JP31,0:ITRUNC))
        ALLOCATE(ZFCOVP (JP31,JP31,0:ITRUNC))
        WRITE(NULOUT,*) ' expected data truncation=',ITRUNC
!
!  1.1 Read GSA files for STABAL
!      (later we would like to introduce the domain parameters control)
!
        IF (MYPROC==1) THEN
          WRITE(NULOUT,*) '1.Reading STABAL96 GSA covariances'
!         GSA file header
          OPEN(NULTMP,FILE='stabal96.cv',FORM='unformatted')
          READ(NULTMP) CLID
          WRITE(NULOUT,*) 'GSA ID=',CLID
          IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
          READ(NULTMP) CLCOM
          WRITE(NULOUT,*) ' Description : ',CLCOM
          READ(NULTMP) IORIG,IDATE,ITIME,INBSET
          WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME
!
!         GSA set 0 header : model geometry definition (LAM case !)
!
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
!
          IF (ITYPMAT/=0) CALL ABOR1('No model geometry description')
          IF ((IDIM1/=1).OR.(IDIM2/=13).OR.(IPAR1/=50).OR.(IPAR2/=0)
     &       .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) CALL ABOR1
     &       ('Nonexpected parameters for model geometry description')

          READ(NULTMP)
          READ(NULTMP)

          READ(NULTMP) PLON1,PLAT1,PLON2,PLAT2,PLON0,PLAT0,
     &                 KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KFLEVG,
     &                 ICHKWD
          IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
!
!  check model geometry description
!    (LELAM case, adapted for VPP files only, for CRAY files will not work !!!)
!
            CALL EDOG(PLON0,PLAT0,PLON1,PLAT1,PLON2,PLAT2,
     &                KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KFLEVG)
!
!         GSA set 1 header : vertical level definition
!
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)
     &      .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')
          WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
          IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
          IF(IDIM1/=JP31) CALL ABOR1('code/data dim mismatch')
          READ(NULTMP)
          READ(NULTMP)
          IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
          IF(IPAR1/=4) CALL ABOR1('Not vorticity in GSA set 1')
!
!          GSA set 1: reading vorticity covariance matrices
!
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVP(JJ,JK,JN),JJ=1,JP31),JK=1,JP31),
     &                     ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word 1')
          ENDDO
!
!         GSA set 2 : expecting unbalanced div
!
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=12) CALL ABOR1('Not unbal div in GSA set 2')
          READ(NULTMP)
          READ(NULTMP)
          DO JN=0,ITRUNC
            READ(NULTMP) ZDUMMY
            READ(NULTMP) ((ZFCOVD(JJ,JK,JN),JJ=1,JP31),JK=1,JP31),
     &                     ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO
!
!         GSA set 3 : expecting unbalanced T,lnps with level def
!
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
     &                     ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
          ENDDO
!
!         GSA set 4 : expecting unabalanced q
!
          READ(NULTMP)
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          IF(IPAR1/=17) CALL ABOR1('Not unbal q in GSA set 4')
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
!
      ELSE
!
        CALL ABOR1(' *** Unknown options for SUEJBDAT96 ! ***')
!
      ENDIF
!
!---------------------------------------------------------------------------
!
!  2. Vertical interpolation
!
      WRITE(NULOUT,*) ' No vertical interpolation of covariances.'
      IF (NFLEVG/=JP31) CALL ABOR1(
     &    'Vertical interpolation of Jb-STABAL is not implemented.')
!
! P is vor, D is unbal div, TPS is unbal (T,Lnps), Q is q.
!
      IMN=MIN(NSMAX,ITRUNC)
      PCOVP(:,:,0:IMN)  =ZFCOVP(:,:,0:IMN)
      PCOVD(:,:,0:IMN)  =ZFCOVD(:,:,0:IMN)
      PCOVTPS(:,:,0:IMN)=ZFCOVTPS(:,:,0:IMN)
      PCOVQ(:,:,0:IMN)  =ZFCOVQ(:,:,0:IMN)
!  Security : force dummy covariances for vor/div at n=0
      PCOVP(:,:,0)=0.
      PCOVD(:,:,0)=0.
      DO JJ=1,NFLEVG
        PCOVP(JJ,JJ,0)=1.
        PCOVD(JJ,JJ,0)=1.
      ENDDO
!  Dummy covariances for old mass
      PCOVU(:,:,:)=0.
      DO JJ=1,NFLEVG
        PCOVU(JJ,JJ,:)=1.
      ENDDO
!
      RETURN
      END SUBROUTINE SUEJBDAT96
