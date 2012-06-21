      SUBROUTINE SUEJBDAT(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   KLEV,KNUMB)

      USE PARDIM   , ONLY : JPMXLE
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
!    Interface. CALL SUEJBDAT
!    ----------
!
!    Implicit arguments : common YOMJG and related files.
!    --------------------
!
!    Explicit arguments : In : CDJBTYPE = type of setups (only NONSEP93 is valid !!!)
!    -------------------- In : KPRT = print level
!                         Out : PCOVx   = covariances for parameter x
!
!    Method.
!    -------
!    0. Initialize Jb type and general-purpose data.
!    1. Read data from Jbtype-dependent files.
!    2. Checks the geometry correspondance between model setup and files
!       (there is no interpolation!!!)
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
!    ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!       Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(OUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     1    PCOVP(KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),
     1    PCOVD(KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1)
!
!       file-specific data
      PARAMETER (JP31=27)
      REAL,ALLOCATABLE :: ZF4COVTPS(:,:,:,:),
     1                    ZF4COVQ(:,:,:,:)  ,
     1                    ZF3COVTPS(:,:,:),ZF3COVQ(:,:,:),
     1                    ZFCOVP (:,:,:)
!
!      Specific data for (T,Ps) adjustment and q resetting
      REAL ZVARTPS(NFLEVG+1,0:NSMAX),ZCORTPS(NFLEVG+1,NFLEVG+1)
      REAL ZSUM,ZFAC,Z2LNPS
!
!      Specific data for (T,Ps)->(P) conversion
      REAL ZSP1(NFLEVG),ZSP2(NFLEVG),ZSPS1
      REAL ZSIG(NFLEVG,NFLEVG+1), ZTM(NFLEVG+1,NFLEVG)
      REAL ZCOVP(NFLEVG,NFLEVG), ZCOVPI(NFLEVG,NFLEVG)
      REAL ZDET, ZEPS, ZWORK(2*NFLEVG)
!
      REAL ZPRESF(NFLEVG+1), ZPRESH(0:NFLEVG+1)
!
      INTEGER INUMKSTAR (0:NSMAX)
      DOUBLE PRECISION DLFVALH(0:JPMXLE),DLFVBH(0:JPMXLE)
!
#include "fkstar.h"
!    -----------------------------------------------------------------
!
!       0. Describe initialization method
!
      IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     1       CALL ABOR1('BAD INTERFACE TO SUEJBDAT')
!
      WRITE(NULOUT,*) 'SUEJBDAT: Jb data is initialized as follows:'
      IF (CDJBTYPE.EQ.'NONSEP93') THEN
        WRITE(NULOUT,*) '   covP  = sigam.adjust.covTps(nlev,nlev,n)'
        WRITE(NULOUT,*) '   covUM = covP'
        WRITE(NULOUT,*) '   covD  = covP'
        WRITE(NULOUT,*) '   covQ  = covq(nlev,nlev,n)'
      ELSEIF (CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) '   B E  C A R E F U L ! ! ! ! ! ! !    '  
        WRITE(NULOUT,*) ' STABAL96 IS UNDER CONSTRUCTION FOR ALADIN ' 
!        CALL ABOR1 ('  STABAL96 not implemented in Aladin yet')
      ELSE
        CALL ABOR1('Unknown Jb data config')
      ENDIF
!
!    -----------------------------------------------------------------
!
!       1. Read raw data
!
!          1.0 Allocate raw data arrays
!
        ALLOCATE(ZF4COVTPS(NFLEVG+1,NFLEVG+1,0:NMSMAX,0:NSMAX))
        ALLOCATE(ZF4COVQ(NFLEVG,NFLEVG,0:NMSMAX,0:NSMAX))
        ALLOCATE(ZF3COVTPS(NFLEVG+1,NFLEVG+1,0:NSMAX))
        ALLOCATE(ZF3COVQ(NFLEVG,NFLEVG,0:NSMAX))
!
!          1.1 Read NONSEP93 files
!
!      Read covariances for all n : 
!      Temperature, Ps (TPS) and   Specific humidity (Q)
!      Unbalanced mass (UM) and Divergence (D) not used for the time being
!
!      If model geometry setup doesn't correpond to the one found in files,
!      program aborts
!
!
      WRITE (NULOUT,*) ' READING OF FILE covq' 
      OPEN(UNIT=NULTMP,FILE='covq',FORM='UNFORMATTED')
      READ(NULTMP) PPLON1
      READ(NULTMP) PPLAT1
      READ(NULTMP) PPLON2
      READ(NULTMP) PPLAT2
      READ(NULTMP) KKSMAX
      READ(NULTMP) KKMSMAX
      READ(NULTMP) KKLEV
      READ(NULTMP) DLFVALH      
      READ(NULTMP) DLFVBH
      READ(NULTMP)     
      READ(NULTMP)     
      READ(NULTMP)     
      READ(NULTMP) ZF4COVQ
      CLOSE(UNIT=NULTMP)
      WRITE (NULOUT,*) 'CHECKING FILE covq ...'
      CALL EDOG (PPLON1,PPLAT1,PPLON2,PPLAT2,
     &            KKSMAX,KKMSMAX,KKLEV,DLFVALH,DLFVBH) 
!
      WRITE (NULOUT,*) ' READING OF FILE covtps' 
      OPEN(UNIT=NULTMP,FILE='covtps',FORM='UNFORMATTED')
      READ(NULTMP) PPLON1
      READ(NULTMP) PPLAT1
      READ(NULTMP) PPLON2
      READ(NULTMP) PPLAT2
      READ(NULTMP) KKSMAX
      READ(NULTMP) KKMSMAX
      READ(NULTMP) KKLEV
      READ(NULTMP) DLFVALH      
      READ(NULTMP) DLFVBH
      READ(NULTMP)     
      READ(NULTMP)     
      READ(NULTMP)     
      READ(NULTMP) ZF4COVTPS
      CLOSE(UNIT=NULTMP)
!   
!       Tps matrix contains NFLEV+1 levels...
!     
      KKLEV=KKLEV-1
!     
      WRITE (NULOUT,*) 'CHECKING FILE covtps ...'
      CALL EDOG (PPLON1,PPLAT1,PPLON2,PPLAT2,
     &            KKSMAX,KKMSMAX,KKLEV,DLFVALH,DLFVBH) 
!
!     how many couples (n,m) for each k* ?
!
      DO JK=0,NSMAX
        INUMKSTAR(JK)=0
      ENDDO
!        
      DO JM=0,NMSMAX
        DO JN=0,NCPLM(JM)-1
          IK=FKSTAR(JN,JM,NSMAX,NMSMAX)
          INUMKSTAR(IK)=INUMKSTAR(IK)+1
        ENDDO
      ENDDO
!
!      3d matrix from 4d matrix by averaging over k*
!
      DO JM=0,NMSMAX
        DO JN=0,NCPLM(JM)-1
          IK=FKSTAR(JN,JM,NSMAX,NMSMAX)            
!
          DO J1=1,NFLEVG
            DO J2=1,NFLEVG
              ZF3COVQ(J1,J2,IK)=ZF3COVQ(J1,J2,IK)+
     &               ZF4COVQ(J1,J2,JM,JN)/FLOAT(INUMKSTAR(IK))                         
            ENDDO
          ENDDO
!                                    
          DO J1=1,NFLEVG+1
            DO J2=1,NFLEVG+1
              ZF3COVTPS(J1,J2,IK)=ZF3COVTPS(J1,J2,IK)+
     &                 ZF4COVTPS(J1,J2,JM,JN)/FLOAT(INUMKSTAR(IK))                                 
            ENDDO
          ENDDO
!        
        ENDDO
      ENDDO
      PCOVTPS(:,:,:)=ZF3COVTPS(:,:,:)
      PCOVQ(:,:,:)=ZF3COVQ(:,:,:)
      DEALLOCATE (ZF4COVTPS)
      DEALLOCATE (ZF4COVQ)
      DEALLOCATE (ZF3COVTPS)
      DEALLOCATE (ZF3COVQ)
!                                    
!    ------------------------------------------------------------------
!
!       1.2 Prepare preprocessing operators
!
        WRITE(NULOUT,*) '   Initializing SIGAM operator matrix'
        DO J2=1,NFLEVG
          ZSP1(:)=0.
          ZSP1(J2)=1.
          ZSPS1=0.
          CALL SIGAM(1,NFLEVG,ZSP2,ZSP1,ZSPS1,1)
          ZSIG(:,J2)=ZSP2(:)
        ENDDO
        ZSP1(:)=0.
        ZSPS1=1.
        CALL SIGAM(1,NFLEVG,ZSP2,ZSP1,ZSPS1,1)
        ZSIG(:,NFLEVG+1)=ZSP2(:)
        IF(KPRT.GE.2)THEN
          WRITE(NULOUT,*) ' suejbdat: SIGAM MATRIX '
          DO J1=1,NFLEVG
            WRITE(NULOUT,*) J1
            WRITE(NULOUT,'(17(1X,F8.0))') (ZSIG(J1,J2),J2=1,NFLEVG+1)
          ENDDO
        ENDIF
!
        ZPRESH(NFLEVG)=VP00
        CALL GPPRE(1,1,1,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
        ILV100=0
        DO JLEV=1,NFLEVG
          IF (ZPRESF(JLEV).LT.100.E02) ILV100=JLEV
        ENDDO
!
!---------------------------------------------------------------------------
!
!
!         3.3 Adjust standard dev of Ps and T so that the vertical SIGAM
!          integral integrates to zero on the interval Ps to top of
!          model. This is a condition for the P correlations to go
!          towards zero for large vertical separations.
!
      IF(CDJBTYPE=='NONSEP93')THEN
!      Prepare Ps->ln(Ps) conversion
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
!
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
!
!         3.4 Reset q correlations to zero in the stratosphere (above 100hPa)
!
!    ILV100 has been precomputed
      DO J1=1,ILV100
        PCOVQ(J1,J1+1:NFLEVG,:)=0.
        PCOVQ(J1+1:NFLEVG,J1,:)=0.
      ENDDO
!
!------------------------------------------------------------------------
!
!      4. (T,Ps)->(P) conversion and inverse operator using SIGAM matrix
!
      IF ((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96')) THEN
        WRITE(NULOUT,*) '4.Conversion from (T,Ps) to (P) covariances'
        WRITE(NULOUT,*) '  For each k*, compute',
     &           ' FP2TPS=COVTPS * (ZSIG**T) * (COVP**[-1])'
        DO JN=0,NSMAX
          CALL MXMAOP(PCOVTPS(1,1,JN),1,NFLEVG+1,ZSIG,NFLEVG,1,
     &                ZTM,1,NFLEVG+1,NFLEVG+1,NFLEVG+1,NFLEVG)
          CALL MXMAOP(ZSIG,1,NFLEVG,ZTM,1,NFLEVG+1,
     &                ZCOVP,1,NFLEVG,NFLEVG,NFLEVG+1,NFLEVG)
          IF (CDJBTYPE=='NONSEP93') THEN
            PCOVP(:,:,JN)=ZCOVP(:,:)
          ELSEIF ((CDJBTYPE=='STABAL96').AND.(JN==0)) THEN
!          The P covariances have already been read separately
            WRITE(NULOUT,*) '   The P covariances are not overwritten'
          ENDIF
          ZDET=0.
          ZEPS=100.*TINY(ZEPS)
          ZCOVPI(:,:)=ZCOVP(:,:)
          CALL MINV(ZCOVPI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
          CALL MXMAOP(ZTM,1,NFLEVG+1,ZCOVPI,1,NFLEVG,
     &                FP2TPS(1,1,JN),1,NFLEVG+1,NFLEVG+1,NFLEVG,NFLEVG)
        ENDDO
      ENDIF
!------------------------------------------------------------------------
!
!      5.  Any other covariance preprocessing
!
      IF(CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '5. Use P statistics for unbalanced mass ',
     &                'and divergence'
!
!            This comment here is from SUJBDAT (Arpege):
!
!FB      ** This is wrong ! What we should do is copy the covs normalized
!FB         by 2n+1, so now we have 5/3 times too much variance at n=1
!FB         (and 5 times too much at n=0). Perhaps this explains the
!FB         large-scale fiddling in costrajg, but we better not touch anything
!FB         before an extensive revalidation of the assimilation
!FB         behaviour... (pointed out by P.Courtier on 31 Jul 96 on the 
!FB         phone from Canada !) **
!
        PCOVU(:,:,:)=PCOVP(:,:,:)
        PCOVD(:,:,:)=PCOVP(:,:,:)
!
      ELSEIF(CDJBTYPE=='STABAL96') THEN
!      Security : force dummy covariances for vor/div at n=0
        PCOVP(:,:,0)=0.
        PCOVD(:,:,0)=0.
        DO JJ=1,NFLEVG
          PCOVP(JJ,JJ,0)=1.
          PCOVD(JJ,JJ,0)=1.
        ENDDO
      ENDIF
!
      RETURN
      END SUBROUTINE SUEJBDAT
