SUBROUTINE SUEJBCOR(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVD,PCOVQ,KLEV,KNUMB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG     ,NFLEVG   ,NSMAX    ,&
            &NSPEC2G  ,NMSMAX
USE YOMJG    , ONLY : LCORCOSU ,FGSCNM   ,FGEDVNS  ,FGEGVNS  ,&
            &FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,FGEDVNQ  ,&
            &FGEGVNQ
USE YOMCST   , ONLY : RPI      ,RA
USE YEMLAP   , ONLY : NCPLM    ,RLEPDIN  ,NPME
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT
USE YOMLEG   , ONLY : RMU
USE YOMLUN   , ONLY : NULOUT   ,NULTMP
USE YOMMP    , ONLY : MYPROC   ,MYSETW
USE YEMMP    , ONLY : NUEMP    ,NEPROCN

#ifdef DOC
!**** *SUEJBCOR* - Prepare spectral correlations for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBCOR(...)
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

!     Author : Andras Horanyi *CNRM/GMAP/EXT* (based on SUJBCOR and
!                                 also on former SUENSFCE and SUEGERCO)
!     --------

!     Modifications :
!     ---------------
!     97-11-17 Original
!     98-04-22 : M. Siroka : adaptation for new Jb
!     99-06-10 : C. Fischer: update for cy21t2
!     99-06-16 : M. Siroka : remove 'NONSEP93'
!     00-04-10 : J. Vivoda : clean ALADIN DM in YEMMP
!     01-03-14 : C. Fischer: remove lmessp / fgscnm becomes a structure
!     01-08-13 : C. Fischer: add 10^-20 for fgscnm (zspec can be 0 in aladin)
!    R. El Khatib : 01-12-06 Cleaning sm variables
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KNUMB


!        Arguments
CHARACTER*10, INTENT(IN) :: CDJBTYPE
INTEGER_M, INTENT(IN) :: KPRT
REAL_B, INTENT(IN) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),&
    &PCOVQ(KLEV,KLEV,0:KNUMB-1)
REAL_B, INTENT(INOUT) :: PCOVP(KLEV,KLEV,0:KNUMB-1),&
    &PCOVD(KLEV,KLEV,0:KNUMB-1)
!        Local
REAL_B :: ZCORTPS(NFLEVG+1,NFLEVG+1),&
     &ZCORP(KLEV,KLEV),&
     &ZCORD(KLEV,KLEV),ZCORQ(KLEV,KLEV)
REAL_B :: ZEIGVAL(NFLEVG),ZEIGVAL2(NFLEVG+1)
REAL_B :: ZTCOVTPS(NFLEVG+1,NFLEVG+1),&
     &ZTCOVP(NFLEVG,NFLEVG),&
     &ZTCOVD(NFLEVG,NFLEVG),ZTCOVQ(NFLEVG,NFLEVG)
REAL_B :: ZSPECM(NFLEVG,0:KNUMB-1),ZSPECD(NFLEVG,0:KNUMB-1),&
     &ZSPECQ(NFLEVG,0:KNUMB-1),&
     &ZSPECT(NFLEVG,0:KNUMB-1),ZSPECPS(0:KNUMB-1)
REAL_B :: ZSPEC(NFLEVG,0:NSMAX),ZSPECS(NFLEVG,NSPEC2G),ZSPLSC(NFLEVG),&
     &ZREEL(NGPTOT,NFLEVG)
REAL_B :: ZTCORTPS(NFLEVG+1,NFLEVG+1),&
     &ZTCORP(NFLEVG,NFLEVG),&
     &ZTCORQ(NFLEVG,NFLEVG),ZTCORD(NFLEVG,NFLEVG)
INTEGER_M :: INUMKSTAR (0:KNUMB-1)

REAL_B, ALLOCATABLE :: ZFGEGVNS (:,:), ZFGEDVNS (:,:,:),&
                     &ZFGEGVND (:,:), ZFGEDVND (:,:,:),&
                     &ZFGEGVNQ (:,:), ZFGEDVNQ (:,:,:),&
                     &ZFGEGVNU (:,:), ZFGEDVNU (:,:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIL, IFLEV, IK,&
             &IVARMAX, J1, &
             &J2, JFIL, JGL, JJ, JK, JLEV, JM, JN, JNN, &
             &INLOC

!     LOCAL REAL SCALARS
REAL_B :: ZPI, ZPOLE, ZSUM, ZX, ZZZ, ZMOVERN, ZWEIGHT

!     -----------------------------------------------------------------
#include "fkstar.h"
INTERFACE
#include "egathereigmd.h"
END INTERFACE

!  parameter pi
ZPI=_TWO_*ASIN(_ONE_)

!        0. Preliminary processing

WRITE(NULOUT,*) 'SUEJBCOR: Initializing Jb correlations, ','config=',CDJBTYPE
IF (CDJBTYPE=='STABAL96') THEN
  IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
   &CALL ABOR1('BAD INTERFACE TO SUEJBCOR')
ELSE
  CALL ABOR1('Unknown Jb correlation config')
ENDIF

!        0.2 Prepare Legendre polynomials for compact horiz correls
!cf  at this place, we had a nice message passing of legendre polynomials
!    which i removed (obviously only arpege business)

IF (LCORCOSU) THEN
  CALL ABOR1('* LCORCOSU option should not be valid for ALADIN ! *')
ENDIF

!    ------------------------------------------------------------------

!        1. Compute the vertical correlation matrices
!cf
!   we distribute the eigenmode decomposition of the vertical
!   correlation matrices between all the procs, which implies that we
!   use a very rare, seldom and unusual data distribution along k*.
!   in practice, we use distributed setup like nuemp (in (1:nsmax+1)),
!   neprocn (jn) (of size(0:nsmax)),
!   instead of nump, nprocm
!cf

ALLOCATE (ZFGEGVNS(NFLEVG,NUEMP))
ALLOCATE (ZFGEDVNS(NFLEVG,NFLEVG,NUEMP))
ALLOCATE (ZFGEGVND(NFLEVG,NUEMP))
ALLOCATE (ZFGEDVND(NFLEVG,NFLEVG,NUEMP))
ALLOCATE (ZFGEGVNQ(NFLEVG,NUEMP))
ALLOCATE (ZFGEDVNQ(NFLEVG,NFLEVG,NUEMP))
IF (CDJBTYPE=='STABAL96') THEN
  ALLOCATE (ZFGEGVNU(NFLEVG+1,NUEMP))
  ALLOCATE (ZFGEDVNU(NFLEVG+1,NFLEVG+1,NUEMP))
ELSE
  ALLOCATE (ZFGEGVNU(NFLEVG,NUEMP))
  ALLOCATE (ZFGEDVNU(NFLEVG,NFLEVG,NUEMP))
ENDIF

DO JK=0,KNUMB-1
  INUMKSTAR(JK)=_ZERO_
ENDDO

DO JM=0,NMSMAX
  DO JNN=0,NCPLM(JM)-1
    IK=FKSTAR(JNN,JM,NSMAX,NMSMAX)
    INUMKSTAR(IK)=INUMKSTAR(IK)+1
  ENDDO
ENDDO

INLOC=0
DO JN=0,KNUMB-1

! Work is distributed among PE's in the direction of meridional/total
! wavenumbers for aladin (0:nsmax) instead of the usual zonal direction

  IF (MYSETW/=NEPROCN(JN)) CYCLE
  INLOC=INLOC+1

!         1.1 Normalize covariances

  DO J1=1,NFLEVG
!OCL SCALAR
    DO J2=1,NFLEVG
      ZCORP(J1,J2) = PCOVP (J1,J2,JN)/SQRT(PCOVP(J1,J1,JN)*PCOVP(J2,J2,JN))
      ZCORD(J1,J2) = PCOVD (J1,J2,JN)/SQRT(PCOVD(J1,J1,JN)*PCOVD(J2,J2,JN))
      ZCORQ(J1,J2) = PCOVQ (J1,J2,JN)/SQRT(PCOVQ(J1,J1,JN)*PCOVQ(J2,J2,JN))
    ENDDO
  ENDDO
  IF (CDJBTYPE=='STABAL96') THEN
    DO J1=1,NFLEVG+1
!OCL SCALAR
      DO J2=1,NFLEVG+1
        ZCORTPS(J1,J2) = PCOVTPS(J1,J2,JN)&
         &/SQRT(PCOVTPS(J1,J1,JN)*PCOVTPS(J2,J2,JN))
      ENDDO
    ENDDO
  ENDIF

!          1.2  Load Eigenvalues and eigenvectors of inverse correl matrices
!               into Jb work arrays


  CALL EIGENMD(ZCORP,ZFGEDVNS(1,1,INLOC),ZEIGVAL,NFLEVG)
  ZFGEGVNS(:,INLOC)=_ONE_/SQRT(ZEIGVAL(:))
  CALL EIGENMD(ZCORD,ZFGEDVND(1,1,INLOC),ZEIGVAL,NFLEVG)
  ZFGEGVND(:,INLOC)=_ONE_/SQRT(ZEIGVAL(:))
  CALL EIGENMD(ZCORQ,ZFGEDVNQ(1,1,INLOC),ZEIGVAL,NFLEVG)
  ZFGEGVNQ(:,INLOC)=_ONE_/SQRT(ZEIGVAL(:))
  IF (CDJBTYPE=='STABAL96') THEN
    CALL EIGENMD(ZCORTPS,ZFGEDVNU(1,1,INLOC),ZEIGVAL2,NFLEVG+1)
    ZFGEGVNU(:,INLOC)=_ONE_/SQRT(ZEIGVAL2(:))
  ENDIF

ENDDO

! Gather global FGExxxx arrays on each PE. This routine is only coded
! to work if KNUMB-1==NSMAX, like the rest of the suejbcor routine.

CALL EGATHEREIGMD(ZFGEGVNS,ZFGEDVNS,ZFGEGVND,ZFGEDVND,ZFGEGVNQ,&
 &ZFGEDVNQ,ZFGEGVNU,ZFGEDVNU)

DEALLOCATE (ZFGEGVNS, ZFGEDVNS, ZFGEGVND, ZFGEDVND)
DEALLOCATE (ZFGEGVNQ, ZFGEDVNQ, ZFGEGVNU, ZFGEDVNU)

!    ------------------------------------------------------------------

!        2. Compute the horizontal correlation matrices

!         2.1 Extract the horizontal variance spectra, level by level

!ms
!  since in statfiles we have covariances for whole subellipse, we do not
!  need to sum up through INUMKSTAR
!ms
DO J1=1,NFLEVG+1
  DO J2=1,NFLEVG+1
!!    ZTCOVTPS(J1,J2)=SUM(REAL(INUMKSTAR(:),KIND(ZTCOVTPS))&
!!          &*PCOVTPS(J1,J2,:))
    ZTCOVTPS(J1,J2)=SUM(PCOVTPS(J1,J2,:))
  ENDDO
ENDDO
IF (CDJBTYPE=='STABAL96') THEN
  DO J1=1,NFLEVG
    PCOVP(J1,J1,0)=_ZERO_
    PCOVD(J1,J1,0)=_ZERO_
  ENDDO
ENDIF
DO J1=1,NFLEVG
  DO J2=1,NFLEVG
!!    ZTCOVP(J1,J2) = SUM(REAL(INUMKSTAR(:),KIND(ZTCOVP)))*PCOVP (J1,J2,:))
    ZTCOVP(J1,J2) = SUM(PCOVP (J1,J2,:))
!!    ZTCOVD(J1,J2) = SUM(REAL(INUMKSTAR(:),KIND(ZTCOVD))*PCOVD (J1,J2,:))
    ZTCOVD(J1,J2) = SUM(PCOVD (J1,J2,:))
!!    ZTCOVQ(J1,J2) = SUM(REAL(INUMKSTAR(:),KIND(ZTCOVQ))*PCOVQ (J1,J2,:))
    ZTCOVQ(J1,J2) = SUM(PCOVQ (J1,J2,:))
  ENDDO
ENDDO

DO JJ=1,NFLEVG
  DO JN=0,KNUMB-1
    ZSPECM(JJ,JN) = PCOVP  (JJ,JJ,JN)/ZTCOVP(JJ,JJ)
    ZSPECD(JJ,JN) = PCOVD  (JJ,JJ,JN)/ZTCOVD(JJ,JJ)
    ZSPECQ(JJ,JN) = PCOVQ  (JJ,JJ,JN)/ZTCOVQ(JJ,JJ)
    ZSPECT(JJ,JN) = PCOVTPS(JJ,JJ,JN)/ZTCOVTPS(JJ,JJ)
  ENDDO
ENDDO
ZSPECPS(:)=PCOVTPS(NFLEVG+1,NFLEVG+1,:)/ZTCOVTPS(NFLEVG+1,NFLEVG+1)

!     Loop on variables :
WRITE(NULOUT,*) ' Variable index definition in Jb :'
WRITE(NULOUT,*) '     1 : vorticity'
WRITE(NULOUT,*) '     2 : unbalanced divergence'
WRITE(NULOUT,*) '     4 : unbalanced specific humidity'
WRITE(NULOUT,*) '     5 : unbalanced temperature'
WRITE(NULOUT,*) '     6 : surface pressure '
IVARMAX=6


HORIZ_LOOP : DO JFIL=1,IVARMAX

!         2.2 Prepare horizontal correlation spectra for all variables

  ZSPEC(:,:)=_ZERO_
  DO JN=0,NSMAX
    IF (JFIL==1) ZSPEC(:,JN)=ZSPECM(:,JN)
    IF (JFIL==2) ZSPEC(:,JN)=ZSPECD(:,JN)
    IF (JFIL==3) ZSPEC(:,JN)=ZSPECT(:,JN)
    IF (JFIL==6) ZSPEC(1,JN)=ZSPECPS(JN)
    IF (JFIL==4) ZSPEC(:,JN)=ZSPECQ(:,JN)
    IF (JFIL==5) ZSPEC(:,JN)=ZSPECT(:,JN)
  ENDDO

  IFLEV=NFLEVG
  IF(JFIL == 6) IFLEV=1

!              2.2.1 Enforce compactly supported structures by convolution
!                    with gridpoint mask (also, smooth spectra)

  IF (LCORCOSU) THEN
    CALL ABOR1('* LCORCOSU option should not be valid for ALADIN ! *')
  ENDIF

!              2.2.2 Check positiveness of correlation spectrum
!                    i.e. of diagonal of inner Jb operator
  DO JLEV=1,IFLEV
    IF (MINVAL(ZSPEC(JLEV,:)) < _ZERO_) THEN
      WRITE(NULOUT,*) 'ERROR: NEGATIVE VARIANCE field no.',&
       &JFIL,' level no. ',JLEV
      WRITE(NULOUT,FMT='(10(1X,E10.2))') ZSPEC(JLEV,:)
      CALL ABOR1('SUEJBCOR ERROR : negative Ch variances')
    ENDIF

!   2.2.3 Renormalize spectrum with pole value of implied structure
!         so that Ch is a correlation operator in gridpoint space

! "gridpoint space" ? what ?

!  Renormalization also in ALADIN case, ZPOLE should be 1 up to the 0 of the
!  machine (nothing to do with geographical POLE)

    ZPOLE = _ZERO_
    DO JN=0,NSMAX
      ZPOLE=ZPOLE+ZSPEC(JLEV,JN)
    ENDDO
    IF (KPRT>=2) WRITE(NULOUT,*) 'Renormalizing by ',zpole
    IF (ZPOLE <= _ZERO_)CALL ABOR1('SUEJBCOR ERROR: Pole value is negative')
    ZSPEC(JLEV,:) = ZSPEC(JLEV,:)/ZPOLE
  ENDDO

!          2.3 Load inverse square root of the horizontal correlation
!              spectra into Jb work arrays - remember the 2n+1 factor !
!ms
!     2n+1 factor in ARPEGE  -> 2*pi*kstar in ALADIN
!  2n+1 appears after P.Courtier (as JNT sais, to match the spectral corr. with 
!  the gridpoint corr.), but why and is the ALADIN equivalent correct ?
!cf
!  to answer mariska's question: the weights are now defined as in
!  festat according to Loik Berre's developments.
!  the uggly looking values for 0 and nsmax come probably from the
!  existence of Bessel functions in the elliptic integrals of covariances.

  ZMOVERN = REAL(NMSMAX,JPRB)/REAL(NSMAX,JPRB)

  DO JN=0,NSMAX
    IF (JN /= 0 .AND. JN /= NSMAX) THEN
      ZWEIGHT=_TWO_*ZPI*JN*ZMOVERN
    ELSEIF (JN == 0) THEN
      ZWEIGHT=ZPI*ZMOVERN/4._JPRB
    ELSEIF (JN == NSMAX) THEN
      ZWEIGHT=ZPI*(REAL(NSMAX,JPRB)-0.25_JPRB)*ZMOVERN
    ENDIF
    IF (JFIL==1) THEN
      FGSCNM%VOR(:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(:,JN)/ZWEIGHT ))
    ELSE IF (JFIL==2) THEN
      FGSCNM%DIV(:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(:,JN)/ZWEIGHT ))
    ELSE IF (JFIL==3) THEN
      FGSCNM%TU (:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(:,JN)/ZWEIGHT ))
    ELSE IF (JFIL==4) THEN
      FGSCNM%Q  (:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(:,JN)/ZWEIGHT ))
    ELSE IF (JFIL==5) THEN
      FGSCNM%TU (:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(:,JN)/ZWEIGHT ))
    ELSE IF (JFIL==6) THEN
      FGSCNM%PSU(JN)  = 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(1,JN)/ZWEIGHT ))
    ELSE
      CALL ABOR1 ('UNEXPECTED JFIL WHEN FILLING FGSCNM')
    ENDIF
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
!CC       CALL REESPESM(NFLEVG,NFLEVG,ZSPECS,ZREEL)
!CC       JLEV,JN loop : INM=1+JN*2
!CC       ZSPECS(JLEV,INM)=ZSPECS(JLEV,INM)*SQRT(2.*JN+1.)
!CCC      Extrapolate spectrum up to NCMAX in case of stretched model
!CC       for vort and div : ZSPEC(JLEV,INM)=-ZSPEC(JLEV,INM)*RCAPDI(JN)
!                Summary of old code for PARAMETRIC SPECTRUM formulation :
!CCC      Definition of spectrum parameters for all levels
!CC       XNCO0(:)=15 XNCO1(:)=2. XCOSP0(:)=2. XCOSP1(:)=3. VCO0(:)=.1
!CC       ZSPEC=(1./(1.+(REAL(JN,KIND(ZSPEC))/XNCO0(JLEV))**(XCOSP0(JLEV)+XCOSP1(JLEV)) ))
!CC  S    *(VCO0(JLEV)+(REAL(JN,KIND(ZSPEC))/XNCO1(JLEV))**XCOSP1(JLEV))
!CC       ZSPEC(JLEV,1)=0.
!CC       for mass : ZSPEC(JLEV,INM)=-ZSPEC(JLEV,INM)*RCAPIN(JN)
!CC                  ZSPEC(JLEV,1)=ZSPEC(JLEV,1+2)

!     ------------------------------------------------------------------

!         8. Diagnose implied vertical correlations

DO J2=1,NFLEVG
  DO J1=1,NFLEVG
    ZTCORP(J1,J2)=ZTCOVP(J1,J2)/SQRT(ZTCOVP(J1,J1)*ZTCOVP(J2,J2))
    ZTCORD(J1,J2)=ZTCOVD(J1,J2)/SQRT(ZTCOVD(J1,J1)*ZTCOVD(J2,J2))
    ZTCORQ(J1,J2)=ZTCOVQ(J1,J2)/SQRT(ZTCOVQ(J1,J1)*ZTCOVQ(J2,J2))
  ENDDO
ENDDO
DO J2=1,NFLEVG+1
  DO J1=1,NFLEVG+1
    ZTCORTPS(J1,J2)=ZTCOVTPS(J1,J2)/SQRT(ZTCOVTPS(J1,J1)*ZTCOVTPS(J2,J2))
  ENDDO
ENDDO

!            8.3 Print implied vertical correlation matrices

WRITE(NULOUT,*) ' Diagnostics of the average ','vertical correlations :'
IF (KPRT >= 1) THEN
  831 FORMAT(31(1X,I3))
  832 FORMAT(32(1X,I3))
  IF(CDJBTYPE=='STABAL96') THEN
    WRITE(NULOUT,'(/35X,'' Vorticity correlations (*100) '')')
  ENDIF
  WRITE(NULOUT,'(/3X,31I3)') (JLEV, JLEV=1,NFLEVG)
  DO J1=1,NFLEVG
    WRITE(NULOUT,831) (NINT(100._JPRB*ZTCORP(J2,J1)),J2=1,NFLEVG)
  ENDDO

  IF(CDJBTYPE=='STABAL96') THEN
    WRITE(NULOUT,'(/35X,'' Unbal Div correlations (*100) '')')
    WRITE(NULOUT,'(/3X,31I3)') (JLEV, JLEV=1,NFLEVG)
    DO J1=1,NFLEVG
      WRITE(NULOUT,831) (NINT(100._JPRB*ZTCORD(J2,J1)),J2=1,NFLEVG)
    ENDDO
  ENDIF
  IF(CDJBTYPE=='STABAL96') WRITE(NULOUT,'(/35X,'' unbalanced'')')
  WRITE(NULOUT,'(/35X,'' T,Ps field  correlations (*100) '')')
  WRITE(NULOUT,'(/3X,32I3)') (JLEV, JLEV=1,NFLEVG+1)
  DO J1=1,NFLEVG+1
    WRITE(NULOUT,832) (NINT(100._JPRB*ZTCORTPS(J2,J1)),J2=1,NFLEVG+1)
  ENDDO

  WRITE(NULOUT,'(/35X,'' unbalanced Q humidity field correlations(*100)'')')
  WRITE(NULOUT,'(/3X,31I3)') (JLEV, JLEV=1,NFLEVG)
  DO J1=1,NFLEVG
    WRITE(NULOUT,831) (NINT(100._JPRB*ZTCORQ(J2,J1)),J2=1,NFLEVG)
  ENDDO
ENDIF

!            9. Print implied horizontal correlation structures

!     Warning: this will make sense only if FGSCNM contains Ch^-1/2, not Ch

!  diagnostics bellow was not checked (ms)

WRITE(NULOUT,*) ' Diagnostics of the horizontal correlations :'
VARIABLE_LOOP : DO JFIL=1,IVARMAX
  IFLEV=NFLEVG
  IF(JFIL == 6) IFLEV=1

  IF (KPRT>=1) THEN
!         Print actual length scale of spectrally fitted
!         correlation function. L**2=-2*F(0)/Laplace(F)(0)
!         (The '2' should be there in the 2D-case (Daley p.110)
    DO JLEV=1,IFLEV
      IFIL=JLEV+(JFIL-1)*NFLEVG
      ZSUM=_ZERO_
      DO JN=0,NSMAX
        IF (JFIL==1) ZSUM=ZSUM+RLEPDIN(NPME(1)+JN) &
                    &                    /(FGSCNM%VOR(JLEV,JN)**2)
        IF (JFIL==2) ZSUM=ZSUM+RLEPDIN(NPME(1)+JN) &
                    &                    /(FGSCNM%DIV(JLEV,JN)**2)
        IF (JFIL==3) ZSUM=ZSUM+RLEPDIN(NPME(1)+JN) &
                    &                    /(FGSCNM%TU(JLEV,JN)**2)
        IF (JFIL==4) ZSUM=ZSUM+RLEPDIN(NPME(1)+JN) &
                    &                    /(FGSCNM%Q(JLEV,JN)**2)
        IF (JFIL==5) ZSUM=ZSUM+RLEPDIN(NPME(1)+JN) &
                    &                    /(FGSCNM%TU(JLEV,JN)**2)
        IF (JFIL==6) ZSUM=ZSUM+RLEPDIN(NPME(1)+JN) &
                    &                    /(FGSCNM%PSU(JN)**2)
      ENDDO
      ZSPLSC(JLEV)=SQRT( -_TWO_/ ZSUM )
    ENDDO
    WRITE(NULOUT,*) 'VARIABLE ',JFIL,' CORREL LENGTH SCALES :'
    WRITE(NULOUT,FMT='(1X,7F10.1)') ZSPLSC(1:IFLEV)
  ENDIF

  IF (KPRT>=2) THEN
!         Print spectra - big output !
    WRITE(NULOUT,*) 'Printing correlation spectra for each ',&
     &' variable & level on file jbdiag.lst (big !)'
    OPEN(NULTMP,FILE='jbdiag.lst',POSITION='APPEND')
    DO JLEV=1,IFLEV
      WRITE(NULTMP,*) 'CORRELATION SPECTRUM FOR VARIABLE ',&
       &JFIL,' AT LEVEL ',JLEV,' :'
      WRITE(NULTMP,*) ' log10(n) log10(var)  n        var'
      IFIL=JLEV+(JFIL-1)*NFLEVG
      DO JN=0,NSMAX
        IF (JFIL==1) ZX=_ONE_/(FGSCNM%VOR(JLEV,JN)**2)
        IF (JFIL==2) ZX=_ONE_/(FGSCNM%DIV(JLEV,JN)**2)
        IF (JFIL==3) ZX=_ONE_/(FGSCNM%TU (JLEV,JN)**2)
        IF (JFIL==4) ZX=_ONE_/(FGSCNM%Q  (JLEV,JN)**2)
        IF (JFIL==5) ZX=_ONE_/(FGSCNM%TU (JLEV,JN)**2)
        IF (JFIL==6) ZX=_ONE_/(FGSCNM%PSU(JN)**2)
        WRITE(NULTMP,FMT='(E11.4,1X,E11.4,1X,I3,1X,E11.4)')&
         &LOG10(MAX(TINY(ZZZ),REAL(JN,JPRB))),LOG10(ZX),JN,ZX
      ENDDO
    ENDDO
    CLOSE(NULTMP)
  ENDIF

  IF(KPRT >= 2.AND.MYPROC == 1)THEN
!         Print gridpoint structure for polar autocorrelation - big output !
!         Grid-point values are displayed at truncation NSMAX because
!         SPEREESM cannot work at NCMAX in stretched model.
    WRITE(NULOUT,*) 'Printing gridpoint correlations for each ',&
     &' variable & level on file jbdiag.lst (big !)'
    OPEN(NULTMP,FILE='jbdiag.lst',POSITION='APPEND')
    ZSPECS(:,:)=_ZERO_
    DO JLEV=1,IFLEV
      IFIL=JLEV+(JFIL-1)*NFLEVG
      DO JN=0,NSMAX
        IF (JFIL==1) ZSPECS(JLEV,JN+1)=_ONE_/(FGSCNM%VOR(JLEV,JN)**2)
        IF (JFIL==2) ZSPECS(JLEV,JN+1)=_ONE_/(FGSCNM%DIV(JLEV,JN)**2)
        IF (JFIL==3) ZSPECS(JLEV,JN+1)=_ONE_/(FGSCNM%TU (JLEV,JN)**2)
        IF (JFIL==4) ZSPECS(JLEV,JN+1)=_ONE_/(FGSCNM%Q  (JLEV,JN)**2)
        IF (JFIL==5) ZSPECS(JLEV,JN+1)=_ONE_/(FGSCNM%TU (JLEV,JN)**2)
        IF (JFIL==6) ZSPECS(JLEV,JN+1)=_ONE_/(FGSCNM%PSU(JN)**2)
      ENDDO
    ENDDO
    CALL ESPEREE(NFLEVG,IFLEV,ZSPECS,ZREEL)
    DO JLEV=1,IFLEV
      WRITE(NULTMP,*) 'GRIDPOINT CORRELATION FOR VARIABLE ',&
       &JFIL,' AT LEVEL ',JLEV,' :'
      WRITE(NULTMP,*) '  dist(km)    correl       mu       colat'
      DO JGL=1,NDGLG
        WRITE(NULTMP,FMT='(4(1X,E11.4))')&
         &RA*ACOS(RMU(JGL))/1000._JPRB,&
         &ZREEL(1+NSTAGP(JGL),JLEV),&
         &RMU(JGL),ACOS(RMU(JGL))*180._JPRB/RPI
      ENDDO
    ENDDO
    CLOSE(NULTMP)
  ENDIF
ENDDO VARIABLE_LOOP

!---------------------------------------------------------

RETURN
END SUBROUTINE SUEJBCOR
