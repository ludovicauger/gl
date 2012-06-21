      SUBROUTINE SUJBCOR(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   PCOVO3,KLEV,KNUMB)


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NFLEVG   ,NSMAX    ,
     &            NSPEC2G  ,NTMAX    ,NUMP     ,LSPO3
      USE YOMCT0   , ONLY : NPRTRW   ,LMESSP
      USE YOMJG    , ONLY : LCORCOSU ,FGSCNM
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMLAP   , ONLY : RLAPDI   ,RCAPDI
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMLEG   , ONLY : RPNM     ,RMU
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,NPROCM   ,
     &            MYSENDA  ,MYSETV
      USE YOMTAG   , ONLY : MTAGFCE
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC
!**** *SUJBCOR* - Prepare spectral correlations for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUJBCOR(...)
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
!     96-05-05 L.Isaksen  : adapted for Message Passing
!     96-08-01 M.Fisher   : generate correlations for vorticity rather
!                           than for wind.
!     97-02-05 F.Bouttier : enforce compactly supported horizontal correls
!     97-09-25 E.Holm     : ozone included
!     98-01-01 L.Isaksen  : distribute eigenvector calculations
!     98-06-12 E.Holm     : Modified pointers in FGSCNM with/without ozone
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(IN) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVU (KLEV,KLEV,0:KNUMB-1),
     &    PCOVQ (KLEV,KLEV,0:KNUMB-1),
     &    PCOVO3(KLEV,KLEV,0:KNUMB-1)
      REAL, INTENT(INOUT) :: PCOVP(KLEV,KLEV,0:KNUMB-1),
     &    PCOVD(KLEV,KLEV,0:KNUMB-1)
!        Local
      INTEGER IPTX(10)
      REAL ZCORTPS(NFLEVG+1,NFLEVG+1),ZCORO3(KLEV,KLEV),
     &     ZCORP(KLEV,KLEV),ZCORU(KLEV,KLEV),
     &     ZCORD(KLEV,KLEV),ZCORQ(KLEV,KLEV)
      REAL ZEIGVAL(NFLEVG),ZEIGVAL2(NFLEVG+1)
      REAL ZTCOVTPS(NFLEVG+1,NFLEVG+1),ZTCOVO3(NFLEVG,NFLEVG),
     &     ZTCOVP(NFLEVG,NFLEVG),ZTCOVU(NFLEVG,NFLEVG),
     &     ZTCOVD(NFLEVG,NFLEVG),ZTCOVQ(NFLEVG,NFLEVG)
      REAL ZSPECM(NFLEVG,0:KNUMB-1),ZSPECD (NFLEVG,0:KNUMB-1),
     &     ZSPECU(NFLEVG,0:KNUMB-1),ZSPECQ (NFLEVG,0:KNUMB-1),
     &     ZSPECT(NFLEVG,0:KNUMB-1),ZSPECO3(NFLEVG,0:KNUMB-1),
     &     ZSPECPS(0:KNUMB-1)
      REAL ZSPEC(NFLEVG,0:NSMAX),ZSPECS(NFLEVG,NSPEC2G),ZSPLSC(NFLEVG),
     &     ZREEL(NBDYSZ,NFLEVG)
      REAL ZTCORTPS(NFLEVG+1,NFLEVG+1),ZTCORO3(NFLEVG,NFLEVG),
     &     ZTCORP(NFLEVG,NFLEVG),ZTCORU(NFLEVG,NFLEVG),
     &     ZTCORQ(NFLEVG,NFLEVG),ZTCORD(NFLEVG,NFLEVG)
      REAL ZPNM0(NDGNH,2*NTMAX)

      REAL, ALLOCATABLE :: ZFGEGVNS (:,:), ZFGEDVNS (:,:,:),
     &                     ZFGEGVND (:,:), ZFGEDVND (:,:,:),
     &                     ZFGEGVNQ (:,:), ZFGEDVNQ (:,:,:),
     &                     ZFGEGVNU (:,:), ZFGEDVNU (:,:,:),
     &                     ZFGEGVNO3(:,:), ZFGEDVNO3(:,:,:)

      INTERFACE
#include "gathereigmd.h"
      END INTERFACE

!     -----------------------------------------------------------------

!        0. Preliminary processing

      LLBAL96TOT=(CDJBTYPE=='STABAL96').OR.(CDJBTYPE=='TOTENRGY')

      WRITE(NULOUT,*) 'SUJBCOR: Initializing Jb correlations, ',
     &                'config=',CDJBTYPE
      IF ((CDJBTYPE=='NONSEP93').OR.LLBAL96TOT) THEN
        IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     &       CALL ABOR1('BAD INTERFACE TO SUJBCOR')
      ELSE
        CALL ABOR1('Unknown Jb correlation config')
      ENDIF

!        0.2 Prepare Legendre polynomials for compact horiz correls

      IF (LCORCOSU) THEN
        IF (LMESSP) THEN
!         broadcast the required Legendre polynomials
          IBFLEN=NDGNH*(2*NTMAX)
          ITAG=MTAGFCE+4
          IF (MYSETW==NPROCM(0)) THEN
            ZPNM0(:,:)=0.
            ZPNM0(1:NDGNH,1:2*NTMAX)=RPNM(1:NDGNH,1:2*NTMAX)
            DO JROC=1,NPRTRW-1
              ISEND=MYSENDA(JROC)
              CALL MPE_SEND(ZPNM0,IBFLEN,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF (IERR<0) CALL ABOR1(' SUJBCOR : ERROR IN MPE_SEND')
            ENDDO
          ELSE
            CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
            CALL MPE_RECV(ZPNM0,IBFLEN,MREALT,NPRCIDS(IRECV),
     &                    ITAG,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
            IF (IERR<0) CALL ABOR1(' SUJBCOR : ERROR IN MPE_RECV')
            IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUJBCOR : RECEIVED'//
     &                           ' MESSAGE LENGTH OF WRONG SIZE')
          ENDIF
        ELSE
          ZPNM0(1:NDGNH,1:2*NTMAX)=RPNM(1:NDGNH,1:2*NTMAX)
        ENDIF
      ENDIF

!    ------------------------------------------------------------------

!        1. Compute the vertical correlation matrices

      ALLOCATE (ZFGEGVNS(NFLEVG,NUMP))
      ALLOCATE (ZFGEDVNS(NFLEVG,NFLEVG,NUMP))
      ALLOCATE (ZFGEGVND(NFLEVG,NUMP))
      ALLOCATE (ZFGEDVND(NFLEVG,NFLEVG,NUMP))
      ALLOCATE (ZFGEGVNQ(NFLEVG,NUMP))
      ALLOCATE (ZFGEDVNQ(NFLEVG,NFLEVG,NUMP))
      IF (LLBAL96TOT) THEN
        ALLOCATE (ZFGEGVNU(NFLEVG+1,NUMP))
        ALLOCATE (ZFGEDVNU(NFLEVG+1,NFLEVG+1,NUMP))
      ELSE
        ALLOCATE (ZFGEGVNU(NFLEVG,NUMP))
        ALLOCATE (ZFGEDVNU(NFLEVG,NFLEVG,NUMP))
      ENDIF
      IF (LSPO3) THEN
        ALLOCATE (ZFGEGVNO3(NFLEVG,NUMP))
        ALLOCATE (ZFGEDVNO3(NFLEVG,NFLEVG,NUMP))
      ENDIF

      INLOC=0
      DO JN=0,KNUMB-1

! Work is distributed among PE's in the same way as for 
! spectral wavenumbers

        IF (MYSETW/=NPROCM(JN)) CYCLE
        INLOC=INLOC+1

!         1.1 Normalize covariances

        DO J1=1,NFLEVG
!OCL SCALAR
          DO J2=1,NFLEVG
            ZCORP(J1,J2) = PCOVP (J1,J2,JN)
     &                     /SQRT(PCOVP(J1,J1,JN)*PCOVP(J2,J2,JN))
            ZCORD(J1,J2) = PCOVD (J1,J2,JN)
     &                     /SQRT(PCOVD(J1,J1,JN)*PCOVD(J2,J2,JN))
            ZCORU(J1,J2) = PCOVU(J1,J2,JN)
     &                     /SQRT(PCOVU(J1,J1,JN)*PCOVU(J2,J2,JN))
            ZCORQ(J1,J2) = PCOVQ (J1,J2,JN)
     &                     /SQRT(PCOVQ(J1,J1,JN)*PCOVQ(J2,J2,JN))
          ENDDO
        ENDDO
        IF (LLBAL96TOT) THEN
          DO J1=1,NFLEVG+1
!OCL SCALAR
            DO J2=1,NFLEVG+1
              ZCORTPS(J1,J2) = PCOVTPS(J1,J2,JN)
     &                 /SQRT(PCOVTPS(J1,J1,JN)*PCOVTPS(J2,J2,JN))
            ENDDO
          ENDDO
          IF(LSPO3)THEN
            DO J1=1,NFLEVG
!OCL SCALAR
              DO J2=1,NFLEVG
                ZCORO3(J1,J2) = PCOVO3(J1,J2,JN)
     &                         /SQRT(PCOVO3(J1,J1,JN)*PCOVO3(J2,J2,JN))
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!          1.2  Load Eigenvalues and eigenvectors of inverse correl matrices
!               into Jb work arrays


        CALL EIGENMD(ZCORP,ZFGEDVNS(1,1,INLOC),ZEIGVAL,NFLEVG)
        ZFGEGVNS(:,INLOC)=1./ZEIGVAL(:)
        CALL EIGENMD(ZCORD,ZFGEDVND(1,1,INLOC),ZEIGVAL,NFLEVG)
        ZFGEGVND(:,INLOC)=1./ZEIGVAL(:)
        CALL EIGENMD(ZCORQ,ZFGEDVNQ(1,1,INLOC),ZEIGVAL,NFLEVG)
        ZFGEGVNQ(:,INLOC)=1./ZEIGVAL(:)
        IF (LLBAL96TOT) THEN
          CALL EIGENMD(ZCORTPS,ZFGEDVNU(1,1,INLOC),ZEIGVAL2,NFLEVG+1)
          ZFGEGVNU(:,INLOC)=1./ZEIGVAL2(:)
        ELSE
          CALL EIGENMD(ZCORU,ZFGEDVNU(1,1,INLOC),ZEIGVAL,NFLEVG)
          ZFGEGVNU(:,INLOC)=1./ZEIGVAL(:)
        ENDIF
        IF(LSPO3)THEN
          CALL EIGENMD(ZCORO3,ZFGEDVNO3(1,1,INLOC),ZEIGVAL,NFLEVG)
          ZFGEGVNO3(:,INLOC)=1./ZEIGVAL(:)
        ENDIF
      ENDDO

! Gather global FGExxxx arrays on each PE. This routine is only coded
! to work if KNUMB-1==NSMAX, like the rest of the sujbcor routine.

      CALL GATHEREIGMD(ZFGEGVNS,ZFGEDVNS,ZFGEGVND,ZFGEDVND,ZFGEGVNQ,
     & ZFGEDVNQ,ZFGEGVNU,ZFGEDVNU,ZFGEGVNO3,ZFGEDVNO3)

      DEALLOCATE (ZFGEGVNS, ZFGEDVNS, ZFGEGVND, ZFGEDVND)
      DEALLOCATE (ZFGEGVNQ, ZFGEDVNQ, ZFGEGVNU, ZFGEDVNU)
      IF (LSPO3) THEN
        DEALLOCATE (ZFGEGVNO3, ZFGEDVNO3)
      ENDIF

!    ------------------------------------------------------------------

!        2. Compute the horizontal correlation matrices

!         2.1 Extract the horizontal variance spectra, level by level

      DO J1=1,NFLEVG+1
        DO J2=1,NFLEVG+1
          ZTCOVTPS(J1,J2)=SUM(PCOVTPS(J1,J2,:))
        ENDDO
      ENDDO
      IF (LLBAL96TOT) THEN
        DO J1=1,NFLEVG
          PCOVP(J1,J1,0)=0.
          PCOVD(J1,J1,0)=0.
        ENDDO
      ENDIF
      DO J1=1,NFLEVG
        DO J2=1,NFLEVG
          ZTCOVP(J1,J2) = SUM(PCOVP (J1,J2,:))
          ZTCOVD(J1,J2) = SUM(PCOVD (J1,J2,:))
          ZTCOVU(J1,J2) = SUM(PCOVU (J1,J2,:))
          ZTCOVQ(J1,J2) = SUM(PCOVQ (J1,J2,:))
        ENDDO
      ENDDO
      IF (LSPO3) THEN
        DO J1=1,NFLEVG
          DO J2=1,NFLEVG
            ZTCOVO3(J1,J2) = SUM(PCOVO3(J1,J2,:))
          ENDDO
        ENDDO
      ENDIF

      DO JJ=1,NFLEVG
        DO JN=0,KNUMB-1
          ZSPECM(JJ,JN) = PCOVP  (JJ,JJ,JN)/ZTCOVP(JJ,JJ)
          ZSPECD(JJ,JN) = PCOVD  (JJ,JJ,JN)/ZTCOVD(JJ,JJ)
          ZSPECU(JJ,JN) = PCOVU  (JJ,JJ,JN)/ZTCOVU(JJ,JJ)
          ZSPECQ(JJ,JN) = PCOVQ  (JJ,JJ,JN)/ZTCOVQ(JJ,JJ)
          ZSPECT(JJ,JN) = PCOVTPS(JJ,JJ,JN)/ZTCOVTPS(JJ,JJ)
        ENDDO
      ENDDO
      IF (LSPO3) THEN
        DO JJ=1,NFLEVG
          DO JN=0,KNUMB-1
            ZSPECO3(JJ,JN) = PCOVO3 (JJ,JJ,JN)/ZTCOVO3(JJ,JJ)
          ENDDO
        ENDDO
      ENDIF
      ZSPECPS(:)=PCOVTPS(NFLEVG+1,NFLEVG+1,:)/
     &                           ZTCOVTPS(NFLEVG+1,NFLEVG+1)

!     Loop on variables :
      WRITE(NULOUT,*) ' Variable index definition in Jb :'
      IF (CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '     1 : U-wind (-laplacian x balmass)'
        WRITE(NULOUT,*) '     2 : V-wind (-laplacian x balmass)'
        WRITE(NULOUT,*) '     3 : unbalanced mass'
        WRITE(NULOUT,*) '     4 : Specific humidity'
        WRITE(NULOUT,*) '     5 : Temperature (for diagnostic)'
        WRITE(NULOUT,*) '     6 : Surface Pressure (for diagnostics)'
        IVARMAX=6
      ELSEIF (LLBAL96TOT) THEN
        WRITE(NULOUT,*) '     1 : vorticity'
        WRITE(NULOUT,*) '     2 : unbalanced divergence'
        WRITE(NULOUT,*) '     4 : specific humidity'
        WRITE(NULOUT,*) '     5 : unbalanced temperature'
        WRITE(NULOUT,*) '     6 : surface pressure '
        IVARMAX=6
        IF(LSPO3)THEN
          WRITE(NULOUT,*) '     7 : unbalanced ozone '
          IVARMAX=7
        ENDIF
      ENDIF
!     Variable pointers (note variable 6 has only one level)
      DO JFIL=1,6
        IPTX(JFIL)=(JFIL-1)*NFLEVG
      ENDDO
      IPTX(7)=5*NFLEVG+1

      HORIZ_LOOP : DO JFIL=1,IVARMAX

!         2.2 Prepare horizontal correlation spectra for all variables

        ZSPEC(:,:)=0.
        DO JN=0,NSMAX
          IF (CDJBTYPE=='NONSEP93') THEN
            IF (JFIL==1) ZSPEC(:,JN)=ZSPECM(:,JN)*2.0*RLAPDI(JN)**2
            IF (JFIL==2) ZSPEC(:,JN)=ZSPECM(:,JN)*2.0*RLAPDI(JN)**2
            IF (JFIL==3) ZSPEC(:,JN)=ZSPECU(:,JN)
            IF (JFIL==6) ZSPEC(1,JN)=ZSPECM(NFLEVG,JN)
          ELSEIF (LLBAL96TOT) THEN
            IF (JFIL==1) ZSPEC(:,JN)=ZSPECM (:,JN)
            IF (JFIL==2) ZSPEC(:,JN)=ZSPECD (:,JN)
            IF (JFIL==3) ZSPEC(:,JN)=ZSPECT (:,JN)
            IF (JFIL==6) ZSPEC(1,JN)=ZSPECPS(JN)
            IF (JFIL==7) ZSPEC(:,JN)=ZSPECO3(:,JN)
          ENDIF
          IF (JFIL==4) ZSPEC(:,JN)=ZSPECQ(:,JN)
          IF (JFIL==5) ZSPEC(:,JN)=ZSPECT(:,JN)
        ENDDO

        IFLEV=NFLEVG
        IF(JFIL.EQ.6) IFLEV=1

!              2.2.1 Enforce compactly supported structures by convolution
!                    with gridpoint mask (also, smooth spectra)

        IF (LCORCOSU) THEN
          CALL SUJBCOSU(KPRT,JFIL,IFLEV,ZPNM0,ZSPEC)
        ENDIF

!              2.2.2 Check positiveness of correlation spectrum
!                    i.e. of diagonal of inner Jb operator
        DO JLEV=1,IFLEV
          IF (MINVAL(ZSPEC(JLEV,:)).LT.0.) THEN
            WRITE(NULOUT,*) 'ERROR: NEGATIVE VARIANCE field no.',
     &          JFIL,' level no. ',JLEV
            WRITE(NULOUT,FMT='(10(1X,E10.2))') ZSPEC(JLEV,:)
            CALL ABOR1('SUJBCOR ERROR : negative Ch variances')
          ENDIF

!              2.2.3 Renormalize spectrum with pole value of implied structure
!                    so that Ch is a correlation operator in gridpoint space
          ZPOLE = 0.
          DO JN=0,NSMAX
            ZPOLE=ZPOLE+ZSPEC(JLEV,JN)
          ENDDO
          IF (KPRT>=2) WRITE(NULOUT,*) 'Renormalizing pole by ',zpole
          IF (ZPOLE.LE.0.)
     &      CALL ABOR1('SUJBCOR ERROR: Pole value is negative')
          ZSPEC(JLEV,:) = ZSPEC(JLEV,:)/ZPOLE
        ENDDO

!          2.3 Load inverse square root of the horizontal correlation
!              spectra into Jb work arrays - remember the 2n+1 factor !

        DO JLEV=1,IFLEV
          IFIL=JLEV+IPTX(JFIL)
          DO JN=0,NSMAX
            FGSCNM(IFIL,JN)=
     &             1./SQRT( MAX( 1.E-20 , ZSPEC(JLEV,JN)/(2.*JN+1.) ) )
          ENDDO
          IF(MINVAL(FGSCNM(IFIL,:)).LE.TINY(ZZZ))
     &      CALL ABOR1('SUJBCOR ERROR : Non positive Ch operator')
        ENDDO

      ENDDO HORIZ_LOOP

!         2.3 R.I.P. Old separable horizontal correlations (ex-SUGERCO)

!     Separable correls setup is commented out because it can no longer
!     run owing to the suppression of SUVPECM (because ECMWF OI
!     stat-files are no longer supported). However, it may be useful
!     later if another formulation of vertical correlations is designed.
!     The parameters should be defined in SUJB with namelist NAMJB.
!               Summary of old code for GAUSSIAN formulation :
!CCC      Definition of exponential length-scales a in e(-r2/2a2)
!CC       RPORVO=RPORDI=RPORPP=RPORTT=RPORPS=800000. RPORQQ=300000.
!CCC      Conversion into spectrum using polar autocorrelation field
!CC       ZR=RA*(ACOS(RMU(JGL)))
!CC       JGL latitude loop : ZC(JGL)=EXP(-(ZR**2)/(2*ZLENSC**2))
!CC       JGL,JLEV,JLON loop :  ZREEL(JLON+NSTAGP(JGL),JLEV) =ZC(JGL)
!CC       CALL REESPE(NFLEVG,NFLEVG,ZSPECS,ZREEL)
!CC       JLEV,JN loop : INM=1+JN*2
!CC       ZSPECS(JLEV,INM)=ZSPECS(JLEV,INM)*SQRT(2.*JN+1.)
!CCC      Extrapolate spectrum up to NCMAX in case of stretched model
!CC       for vort and div : ZSPEC(JLEV,INM)=-ZSPEC(JLEV,INM)*RCAPDI(JN)
!                Summary of old code for PARAMETRIC SPECTRUM formulation :
!CCC      Definition of spectrum parameters for all levels
!CC       XNCO0(:)=15 XNCO1(:)=2. XCOSP0(:)=2. XCOSP1(:)=3. VCO0(:)=.1
!CC       ZSPEC=(1./(1.+(REAL(JN)/XNCO0(JLEV))**(XCOSP0(JLEV)+XCOSP1(JLEV)) ))
!CC  S    *(VCO0(JLEV)+(REAL(JN)/XNCO1(JLEV))**XCOSP1(JLEV))
!CC       ZSPEC(JLEV,1)=0.
!CC       for mass : ZSPEC(JLEV,INM)=-ZSPEC(JLEV,INM)*RCAPIN(JN)
!CC                  ZSPEC(JLEV,1)=ZSPEC(JLEV,1+2)

!     ------------------------------------------------------------------

!         8. Diagnose implied vertical correlations

      DO J2=1,NFLEVG
        DO J1=1,NFLEVG
          ZTCORP(J1,J2)=ZTCOVP(J1,J2)
     &                   /SQRT(ZTCOVP(J1,J1)*ZTCOVP(J2,J2))
          ZTCORD(J1,J2)=ZTCOVD(J1,J2)
     &                   /SQRT(ZTCOVD(J1,J1)*ZTCOVD(J2,J2))
          ZTCORU(J1,J2)=ZTCOVU(J1,J2)
     &                   /SQRT(ZTCOVU(J1,J1)*ZTCOVU(J2,J2))
          ZTCORQ(J1,J2)=ZTCOVQ(J1,J2)
     &                   /SQRT(ZTCOVQ(J1,J1)*ZTCOVQ(J2,J2))
        ENDDO
      ENDDO
      IF(LSPO3)THEN
        DO J2=1,NFLEVG
          DO J1=1,NFLEVG
            ZTCORO3(J1,J2)=ZTCOVO3(J1,J2)
     &                     /SQRT(ZTCOVO3(J1,J1)*ZTCOVO3(J2,J2))
          ENDDO
        ENDDO
      ENDIF
      DO J2=1,NFLEVG+1
        DO J1=1,NFLEVG+1
          ZTCORTPS(J1,J2)=ZTCOVTPS(J1,J2)/
     &                SQRT(ZTCOVTPS(J1,J1)*ZTCOVTPS(J2,J2))
        ENDDO
      ENDDO

!            8.3 Print implied vertical correlation matrices

      WRITE(NULOUT,*) ' Diagnostics of the average ',
     &                'vertical correlations :'
      IF (KPRT.GE.1) THEN
 831    FORMAT(1X,100I3)
 832    FORMAT(/1X,100I3)
        IF(CDJBTYPE=='NONSEP93') THEN
          WRITE(NULOUT,'(/35X,'' Mass        correlations (*100) '')')
        ELSEIF(LLBAL96TOT) THEN
          WRITE(NULOUT,'(/35X,'' Vorticity correlations (*100) '')')
        ENDIF
        WRITE(NULOUT,832) (JLEV, JLEV=1,NFLEVG)
        DO J1=1,NFLEVG
          WRITE(NULOUT,831) (NINT(100.*ZTCORP(J2,J1)),J2=1,NFLEVG)
        ENDDO

        IF(CDJBTYPE=='NONSEP93') THEN
          WRITE(NULOUT,'(/35X,'' Un-bal mass correlations (*100) '')')
          WRITE(NULOUT,832) (JLEV, JLEV=1,NFLEVG)
          DO J1=1,NFLEVG
            WRITE(NULOUT,831) (NINT(100.*ZTCORU(J2,J1)),J2=1,NFLEVG)
          ENDDO
        ENDIF
        IF(LLBAL96TOT) THEN
          WRITE(NULOUT,'(/35X,'' Unbal Div correlations (*100) '')')
          WRITE(NULOUT,832) (JLEV, JLEV=1,NFLEVG)
          DO J1=1,NFLEVG
            WRITE(NULOUT,831) (NINT(100.*ZTCORD(J2,J1)),J2=1,NFLEVG)
          ENDDO
        ENDIF
        IF(LLBAL96TOT) WRITE(NULOUT,'(/35X,'' unbalanced'')')
        WRITE(NULOUT,'(/35X,'' T,Ps field  correlations (*100) '')')
        WRITE(NULOUT,832) (JLEV, JLEV=1,NFLEVG+1)
        DO J1=1,NFLEVG+1
          WRITE(NULOUT,831) (NINT(100.*ZTCORTPS(J2,J1)),J2=1,
     &      NFLEVG+1)
        ENDDO
        IF(LSPO3) THEN
          WRITE(NULOUT,'(/35X,'' Unbal ozone correlations (*100) '')')
          WRITE(NULOUT,832) (JLEV, JLEV=1,NFLEVG)
          DO J1=1,NFLEVG
            WRITE(NULOUT,831) (NINT(100.*ZTCORO3(J2,J1)),J2=1,NFLEVG)
          ENDDO
        ENDIF

        WRITE(NULOUT,'(/35X,'' Q humidity field correlations(*100)'')')
        WRITE(NULOUT,832) (JLEV, JLEV=1,NFLEVG)
        DO J1=1,NFLEVG
          WRITE(NULOUT,831) (NINT(100.*ZTCORQ(J2,J1)),J2=1,NFLEVG)
        ENDDO
      ENDIF

!            9. Print implied horizontal correlation structures

!     Warning: this will make sense only if FGSCNM contains Ch^-1/2, not Ch

      WRITE(NULOUT,*) ' Diagnostics of the horizontal correlations :'
      VARIABLE_LOOP : DO JFIL=1,IVARMAX
        IFLEV=NFLEVG
        IF(JFIL.EQ.6) IFLEV=1

        IF (KPRT>=1) THEN
!         Print actual length scale of spectrally fitted
!         correlation function. L**2=-2*F(0)/Laplace(F)(0)
!         (The '2' should be there in the 2D-case (Daley p.110)
          DO JLEV=1,IFLEV
            IFIL=JLEV+IPTX(JFIL)
            ZSUM=0.
            DO JN=0,NSMAX
              ZSUM=ZSUM+RCAPDI(JN)*REAL(2*JN+1)/(FGSCNM(IFIL,JN)**2)
            ENDDO
            ZSPLSC(JLEV)=SQRT( -2./ ZSUM )
          ENDDO
          WRITE(NULOUT,*) 'VARIABLE ',JFIL,' CORREL LENGTH SCALES :'
          WRITE(NULOUT,FMT='(1X,7F10.1)') ZSPLSC(1:IFLEV)
        ENDIF

        IF (KPRT>=2) THEN
!         Print spectra - big output !
          WRITE(NULOUT,*) 'Printing correlation spectra for each ',
     &       ' variable & level on file jbdiag.lst (big !)'
          OPEN(NULTMP,FILE='jbdiag.lst',POSITION='APPEND')
          DO JLEV=1,IFLEV
            WRITE(NULTMP,*) 'CORRELATION SPECTRUM FOR VARIABLE ',
     &                       JFIL,' AT LEVEL ',JLEV,' :'
            WRITE(NULTMP,*) ' log10(n) log10(var)  n        var'
            IFIL=JLEV+IPTX(JFIL)
            DO JN=0,NSMAX
              ZX=1./(FGSCNM(IFIL,JN)**2)
              WRITE(NULTMP,FMT='(E11.4,1X,E11.4,1X,I3,1X,E11.4)')
     &                LOG10(MAX(TINY(ZZZ),REAL(JN))),LOG10(ZX),JN,ZX
            ENDDO
          ENDDO
          CLOSE(NULTMP)
        ENDIF

        IF(KPRT.GE.2.AND.MYPROC.EQ.1)THEN
!         Print gridpoint structure for polar autocorrelation - big output !
!         Grid-point values are displayed at truncation NSMAX because
!         SPEREESM cannot work at NCMAX in stretched model.
          WRITE(NULOUT,*) 'Printing gridpoint correlations for each ',
     &       ' variable & level on file jbdiag.lst (big !)'
          OPEN(NULTMP,FILE='jbdiag.lst',POSITION='APPEND')
          ZSPECS(:,:)=0.
          DO JLEV=1,IFLEV
            IFIL=JLEV+IPTX(JFIL)
            DO JN=0,NSMAX
              ZSPECS(JLEV,1+JN*2)=
     &           SQRT(REAL(2*JN+1))/(FGSCNM(IFIL,JN)**2)
            ENDDO
          ENDDO
          CALL SPEREESM(NFLEVG,IFLEV,ZSPECS,ZREEL)
          DO JLEV=1,IFLEV
            WRITE(NULTMP,*) 'GRIDPOINT CORRELATION FOR VARIABLE ',
     &                       JFIL,' AT LEVEL ',JLEV,' :'
            WRITE(NULTMP,*) '  dist(km)    correl       mu       colat'
            DO JGL=1,NDGL
              WRITE(NULTMP,FMT='(4(1X,E11.4))') 
     &                   RA*ACOS(RMU(JGL))/1000.,
     &                   ZREEL(1+NSTAGP(JGL),JLEV), 
     &                   RMU(JGL),ACOS(RMU(JGL))*180./RPI
            ENDDO
          ENDDO
          CLOSE(NULTMP)
        ENDIF
      ENDDO VARIABLE_LOOP

!---------------------------------------------------------

      RETURN
      END SUBROUTINE SUJBCOR
