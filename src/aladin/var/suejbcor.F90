SUBROUTINE SUEJBCOR(YDGEOMETRY,CDJBTYPE,PCOVTPS,PCOVP,PCOVD,PCOVQ,KLEV,KNUMB,YD_JB_STRUCT)

!**** *SUEJBCOR* - Prepare spectral correlations for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBCOR(...)
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : IPRT = print level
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
!      97-11-17 Original

!     Modifications :
!     ---------------
!      01-03-14 : C. Fischer: remove lmessp / fgscnm becomes a structure
!      01-08-13 : C. Fischer: add 10^-20 for fgscnm (zspec can be 0 in aladin)
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      03-04-03 : C. Fischer & V. Guidard: correction of various bugs
!      03-04-16 : C. Fischer & V. Guidard: remove aborts when lcorcosu
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C.Soci     07-Oct-2004 CY29 cleaning
!      A.Trojakova  22-Jun-2006 phasing CY31T1
!      K.Yessad : Nov 2006  Check that the matrix entering EIGENMD is positive definite.
!      T. Montmerle: May 2011      oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOM_GRIB_CODES  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBLNSP
USE YOMLUN   , ONLY : NULOUT   ,RESERVE_LUN, FREE_LUN   ,NULERR
USE YOMMP0   , ONLY : MYPROC   ,MYSETW
USE YOMCST   , ONLY : RPI 

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       , INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM)   , INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM)   , INTENT(IN)    :: KNUMB
CHARACTER(LEN=10)    , INTENT(IN)    :: CDJBTYPE
REAL(KIND=JPRB)      , INTENT(IN)    :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1)
REAL(KIND=JPRB)      , INTENT(INOUT) :: PCOVP(KLEV,KLEV,0:KNUMB-1)
REAL(KIND=JPRB)      , INTENT(INOUT) :: PCOVD(KLEV,KLEV,0:KNUMB-1)
REAL(KIND=JPRB)      , INTENT(IN)    :: PCOVQ(KLEV,KLEV,0:KNUMB-1)
TYPE(TYPE_JB_STRUCT) , INTENT(INOUT) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: IULTMP

!     ------------------------------------------------------------------

LOGICAL         ::LL2D
REAL(KIND=JPRB) :: ZCORTPS(YDGEOMETRY%YRDIMV%NFLEVG+1,YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & ZCORP(KLEV,KLEV),&
 & ZCORD(KLEV,KLEV),ZCORQ(KLEV,KLEV)  
REAL(KIND=JPRB) :: ZEIGVAL(YDGEOMETRY%YRDIMV%NFLEVG),ZEIGVAL2(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZTCOVTPS(YDGEOMETRY%YRDIMV%NFLEVG+1,YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & ZTCOVP(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZTCOVD(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG),ZTCOVQ(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)  
REAL(KIND=JPRB) :: ZSPECM(YDGEOMETRY%YRDIMV%NFLEVG,0:KNUMB-1),ZSPECD(YDGEOMETRY%YRDIMV%NFLEVG,0:KNUMB-1),&
 & ZSPECQ(YDGEOMETRY%YRDIMV%NFLEVG,0:KNUMB-1),&
 & ZSPECT(YDGEOMETRY%YRDIMV%NFLEVG,0:KNUMB-1),ZSPECPS(0:KNUMB-1)  
REAL(KIND=JPRB) :: ZSPEC(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX),&
 & ZSPECS(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NSPEC2),ZSPLSC(YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZREEL(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)  
REAL(KIND=JPRB) :: ZTCORTPS(YDGEOMETRY%YRDIMV%NFLEVG+1,YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & ZTCORP(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZTCORQ(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG),ZTCORD(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)  
INTEGER(KIND=JPIM) :: INUMKSTAR (0:KNUMB-1)

REAL(KIND=JPRB), ALLOCATABLE :: ZFGEGVNS (:,:), ZFGEDVNS (:,:,:),&
 & ZFGEGVND (:,:), ZFGEDVND (:,:,:),&
 & ZFGEGVNQ (:,:), ZFGEDVNQ (:,:,:),&
 & ZFGEGVNU (:,:), ZFGEDVNU (:,:,:)  

INTEGER(KIND=JPIM) :: IFIL, IFLEV, IK,&
 & IVARMAX, J1,&
 & J2, JFIL, JGL, JJ, JK, JLEV, JM, JN, JNN,&
 & INLOC , JFIELD, IPTJB, IPRT

REAL(KIND=JPRB) :: ZPOLE, ZSUM, ZX, ZZZ, ZMOVERN, ZWEIGHT
#ifdef PARKIND1_SINGLE
REAL(KIND=JPRB) :: ZEPS = 1.0E-18_JPRB
#else
REAL(KIND=JPRB) :: ZEPS = 1.0E-99_JPRB
#endif
LOGICAL :: LLEVI,LLEVN,LLEVZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

#include "fkstar.func.h"
#include "abor1.intfb.h"
#include "efill_isotropic.intfb.h"
#include "egathereigmd.intfb.h"
#include "eigenmd.intfb.h"
#include "esperee.intfb.h"

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEJBCOR',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NUEMP=>YDGEOMETRY%YREMP%NUEMP, NEPROCN=>YDGEOMETRY%YREMP%NEPROCN, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NDLON=>YDGEOMETRY%YRDIM%NDLON, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, &
 & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & YRLEP=>YDGEOMETRY%YRELAP, &
 & EDELX=>YDGEOMETRY%YREGEO%EDELX)

!     -----------------------------------------------------------------

!        0. Preliminary processing

WRITE(NULOUT,*) 'SUEJBCOR: Initializing Jb correlations, ','config=',CDJBTYPE
IF (CDJBTYPE=='STABAL96') THEN
  IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
   & CALL ABOR1('SUEJBCOR: BAD INTERFACE TO SUEJBCOR')  
ELSE
  CALL ABOR1('SUEJBCOR: Unknown Jb correlation config')
ENDIF

IPRT = YD_JB_STRUCT%CONFIG%NJBVERB
!    ------------------------------------------------------------------

CALL GSTATS(1928,0)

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
ALLOCATE (ZFGEGVNU(NFLEVG+1,NUEMP))
ALLOCATE (ZFGEDVNU(NFLEVG+1,NFLEVG+1,NUEMP))

DO JK=0,KNUMB-1
  INUMKSTAR(JK)=0.0_JPRB
ENDDO

DO JM=0,NMSMAX
  DO JNN=0,YRLEP%NCPLM(JM)-1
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
#ifdef VPP
! Is the next directive really relevent ?? REK
!OCL SCALAR
#endif
    DO J2=1,NFLEVG
      ZCORP(J1,J2) = PCOVP(J1,J2,JN)/SQRT(MAX(ZEPS,PCOVP(J1,J1,JN))*MAX(ZEPS,PCOVP(J2,J2,JN)))
      ZCORD(J1,J2) = PCOVD(J1,J2,JN)/SQRT(MAX(ZEPS,PCOVD(J1,J1,JN))*MAX(ZEPS,PCOVD(J2,J2,JN)))
      ZCORQ(J1,J2) = PCOVQ(J1,J2,JN)/SQRT(MAX(ZEPS,PCOVQ(J1,J1,JN))*MAX(ZEPS,PCOVQ(J2,J2,JN)))
    ENDDO
    ZCORP(J1,J1) = 1.0_JPRB
    ZCORD(J1,J1) = 1.0_JPRB
    ZCORQ(J1,J1) = 1.0_JPRB
  ENDDO
  DO J1=1,NFLEVG+1
#ifdef VPP
! Is the next directive really relevent ?? REK
!OCL SCALAR
#endif
    DO J2=1,NFLEVG+1
      ZCORTPS(J1,J2) = PCOVTPS(J1,J2,JN)&
       & /SQRT(PCOVTPS(J1,J1,JN)*PCOVTPS(J2,J2,JN))  
    ENDDO
  ENDDO

!          1.2  Load Eigenvalues and eigenvectors of inverse correl matrices
!               into Jb work arrays

  CALL EIGENMD(ZCORP,ZFGEDVNS(1,1,INLOC),ZEIGVAL,NFLEVG,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORP has at least one not real eigenvalue.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORP has at least one real eigenvalue < 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORP has at least one real eigenvalue = 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL FLUSH(NULERR)
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABOR1(' SUEJBCOR: ABOR1 nr 1.2a')
  ZFGEGVNS(:,INLOC)=1.0_JPRB/SQRT(ZEIGVAL(:))

  CALL EIGENMD(ZCORD,ZFGEDVND(1,1,INLOC),ZEIGVAL,NFLEVG,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORD has at least one not real eigenvalue.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORD has at least one real eigenvalue < 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORD has at least one real eigenvalue = 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL FLUSH(NULERR)
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABOR1(' SUEJBCOR: ABOR1 nr 1.2b')
  ZFGEGVND(:,INLOC)=1.0_JPRB/SQRT(ZEIGVAL(:))

  CALL EIGENMD(ZCORQ,ZFGEDVNQ(1,1,INLOC),ZEIGVAL,NFLEVG,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORQ has at least one not real eigenvalue.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORQ has at least one real eigenvalue < 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORQ has at least one real eigenvalue = 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL FLUSH(NULERR)
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABOR1(' SUEJBCOR: ABOR1 nr 1.2c')
  ZFGEGVNQ(:,INLOC)=1.0_JPRB/SQRT(ZEIGVAL(:))

  CALL EIGENMD(ZCORTPS,ZFGEDVNU(1,1,INLOC),ZEIGVAL2,NFLEVG+1,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORTPS has at least one not real eigenvalue.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORTPS has at least one real eigenvalue < 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    WRITE(NULERR,*) ' SUEJBCOR: ZCORTPS has at least one real eigenvalue = 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL FLUSH(NULERR)
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABOR1(' SUEJBCOR: ABOR1 nr 1.2d')
  ZFGEGVNU(:,INLOC)=1.0_JPRB/SQRT(ZEIGVAL2(:))

ENDDO
CALL GSTATS(1928,1)

! Gather global FGExxxx arrays on each PE. This routine is only coded
! to work if KNUMB-1==NSMAX, like the rest of the suejbcor routine.

CALL EGATHEREIGMD(YDGEOMETRY%YRDIM,YDGEOMETRY%YREMP,YD_JB_STRUCT,ZFGEGVNS,ZFGEDVNS, &
 & ZFGEGVND,ZFGEDVND,ZFGEGVNQ,ZFGEDVNQ,ZFGEGVNU,ZFGEDVNU)

DEALLOCATE (ZFGEGVNS, ZFGEDVNS, ZFGEGVND, ZFGEDVND)
DEALLOCATE (ZFGEGVNQ, ZFGEDVNQ, ZFGEGVNU, ZFGEDVNU)
!    ------------------------------------------------------------------

!        2. Compute the horizontal correlation matrices

!         2.1 Extract the horizontal variance spectra, level by level

!ms
!  since in statfiles we have covariances for whole subellipse, we do not
!  need to sum up through INUMKSTAR
!ms

CALL GSTATS(1929,0)
DO J1=1,NFLEVG+1
  DO J2=1,NFLEVG+1
!!    ZTCOVTPS(J1,J2)=SUM(REAL(INUMKSTAR(:),KIND(ZTCOVTPS))&
!!          &*PCOVTPS(J1,J2,:))
    ZTCOVTPS(J1,J2)=SUM(PCOVTPS(J1,J2,:))
  ENDDO
ENDDO

DO J1=1,NFLEVG
  DO J2=1,NFLEVG
    PCOVP(J1,J2,0)=0.0_JPRB
    PCOVD(J1,J2,0)=0.0_JPRB
  ENDDO
ENDDO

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

  ZSPEC(:,:)=0.0_JPRB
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

!              2.2.2 Check positiveness of correlation spectrum
!                    i.e. of diagonal of inner Jb operator
  DO JLEV=1,IFLEV
    IF (MINVAL(ZSPEC(JLEV,:)) < 0.0_JPRB) THEN
      WRITE(NULOUT,*) 'ERROR: NEGATIVE VARIANCE field no.',&
       & JFIL,' level no. ',JLEV  
      WRITE(NULOUT,FMT='(10(1X,E10.2))') ZSPEC(JLEV,:)
      CALL ABOR1('SUEJBCOR ERROR : negative Ch variances')
    ENDIF
!   2.2.3 Renormalize spectrum with pole value of implied structure
!         so that Ch is a correlation operator in gridpoint space

! "gridpoint space" ? what ?

!  Renormalization also in ALADIN case, ZPOLE should be 1 up to the 0 of the
!  machine (nothing to do with geographical POLE)

    ZPOLE = 0.0_JPRB
    DO JN=0,NSMAX
      ZPOLE=ZPOLE+ZSPEC(JLEV,JN)
    ENDDO
    IF (IPRT>=2) WRITE(NULOUT,*) 'Renormalizing by ',ZPOLE
    IF (ZPOLE <= 0.0_JPRB)CALL ABOR1('SUEJBCOR ERROR: Pole value is negative')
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

 

  LL2D=.FALSE.
  IPTJB=HUGE(IPTJB)
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (JFIL==1 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==2 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==3 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==4 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==5 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==6 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
      LL2D=.TRUE.
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ENDIF
   ENDDO
  IF (IPTJB==HUGE(IPTJB)) THEN
    WRITE (NULOUT,*) 'FAILED TO MATCH JFIL=',JFIL,' WITH IPTJB'
    CALL ABOR1 ('SUEJBCOR: FAILED TO MATCH JFIL WITH IPTJB')
  ENDIF

  DO JN=0,NSMAX
    IF (JN /= 0 .AND. JN /= NSMAX) THEN
      ZWEIGHT=2.0_JPRB*RPI*JN*ZMOVERN
    ELSEIF (JN == 0) THEN
      ZWEIGHT=RPI*ZMOVERN/4._JPRB
    ELSEIF (JN == NSMAX) THEN
      ZWEIGHT=RPI*(REAL(NSMAX,JPRB)-0.25_JPRB)*ZMOVERN
    ENDIF 
    IF (LL2D) THEN
      YD_JB_STRUCT%JB_DATA%FGSCNM2D(JN,IPTJB)=&
          & 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(1,JN)/ZWEIGHT ))
    ELSE
      YD_JB_STRUCT%JB_DATA%FGSCNM3D(:,JN,IPTJB)=&
          & 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPEC(:,JN)/ZWEIGHT ))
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
IF (IPRT >= 1) THEN
  831 FORMAT(31(1X,I3))
  832 FORMAT(32(1X,I3))
  WRITE(NULOUT,'(/35X,'' Vorticity correlations (*100) '')')
  WRITE(NULOUT,'(/3X,31I3)') (JLEV, JLEV=1,NFLEVG)
  DO J1=1,NFLEVG
    WRITE(NULOUT,831) (NINT(100._JPRB*ZTCORP(J2,J1)),J2=1,NFLEVG)
  ENDDO

  WRITE(NULOUT,'(/35X,'' Unbal Div correlations (*100) '')')
  WRITE(NULOUT,'(/3X,31I3)') (JLEV, JLEV=1,NFLEVG)
  DO J1=1,NFLEVG
    WRITE(NULOUT,831) (NINT(100._JPRB*ZTCORD(J2,J1)),J2=1,NFLEVG)
  ENDDO
  WRITE(NULOUT,'(/35X,'' unbalanced'')')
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
CALL GSTATS(1929,1)

!            9. Print implied horizontal correlation structures

!     Warning: this will make sense only if FGSCNM contains Ch^-1/2, not Ch

WRITE(NULOUT,*) ' Diagnostics of the horizontal correlations :'

VARIABLE_LOOP : DO JFIL=1,IVARMAX
  IFLEV=NFLEVG
  IF(JFIL == 6) IFLEV=1
  LL2D=.FALSE.
  IPTJB=HUGE(IPTJB)
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (JFIL==1 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==2 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==3 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==4 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==5 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (JFIL==6 .AND. YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
      LL2D=.TRUE.
      IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    ENDIF
  ENDDO

  IF (IPTJB==HUGE(IPTJB)) THEN
    WRITE (NULOUT,*) 'FAILED TO MATCH JFIL=',JFIL,' WITH IPTJB'
    CALL ABOR1 ('SUEJBCOR: FAILED TO MATCH JFIL WITH IPTJB')
  ENDIF


  
  IF (IPRT>=1) THEN
!         Print actual length scale of spectrally fitted
!         correlation function. L**2=-2*F(0)/Laplace(F)(0)
!         (The '2' should be there in the 2D-case (Daley p.110)
    DO JLEV=1,IFLEV
      IFIL=JLEV+(JFIL-1)*NFLEVG
      ZSUM=0.0_JPRB
      DO JN=0,NSMAX
        IF (LL2D) THEN
          ZSUM=ZSUM+YRLEP%RLEPDIN(YRLEP%NPNE(JN))/(YD_JB_STRUCT%JB_DATA%FGSCNM2D(JN,IPTJB)**2)
        ELSE
          ZSUM=ZSUM+YRLEP%RLEPDIN(YRLEP%NPNE(JN))/(YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,JN,IPTJB)**2)
        ENDIF
      ENDDO
      ZSPLSC(JLEV)=SQRT( -2.0_JPRB/ ZSUM )
    ENDDO
    WRITE(NULOUT,*) 'VARIABLE ',JFIL,' CORREL LENGTH SCALES :'
    WRITE(NULOUT,FMT='(1X,7F10.1)') ZSPLSC(1:IFLEV)
  ENDIF

  IF (IPRT>=2) THEN
!         Print spectra - big output !
    WRITE(NULOUT,*) 'Printing correlation spectra for each ',&
     & ' variable & level on file jbdiag.lst (big !)'  
    IULTMP = RESERVE_LUN()
    OPEN(IULTMP,FILE='jbdiag.lst',POSITION='APPEND')
    DO JLEV=1,IFLEV
      WRITE(IULTMP,*) 'CORRELATION SPECTRUM FOR VARIABLE ',&
       & JFIL,' AT LEVEL ',JLEV,' :'  
      WRITE(IULTMP,*) ' log10(n) log10(var)  n        var'
      IFIL=JLEV+(JFIL-1)*NFLEVG
      DO JN=0,NSMAX
        IF (LL2D) THEN
          ZX=1.0_JPRB/(YD_JB_STRUCT%JB_DATA%FGSCNM2D(JN,IPTJB)**2)
        ELSE
          ZX=1.0_JPRB/(YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,JN,IPTJB)**2)
        ENDIF
        WRITE(IULTMP,FMT='(E11.4,1X,E11.4,1X,I3,1X,E11.4)')&
         & LOG10(MAX(TINY(ZZZ),REAL(JN,JPRB))),LOG10(ZX),JN,ZX  
      ENDDO
    ENDDO
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)
  ENDIF

  IF(IPRT >= 2) THEN
    IF (MYPROC == 1)THEN
!         Print gridpoint structure for polar autocorrelation - big output !
!         Grid-point values are displayed at truncation NSMAX
      WRITE(NULOUT,*) 'Printing gridpoint correlations for each ',&
       & ' variable & level on file jbdiag.lst (big !)'  
      OPEN(IULTMP,FILE='jbdiag.lst',POSITION='APPEND')
    ENDIF
    ZSPEC(:,:)=0.0_JPRB
    DO JLEV=1,IFLEV
      IFIL=JLEV+(JFIL-1)*NFLEVG
      DO JN=0,NSMAX
        IF (LL2D) THEN
          ZSPECS(JLEV,JN)=1.0_JPRB/(YD_JB_STRUCT%JB_DATA%FGSCNM2D(JN,IPTJB)**2)
          ELSE
          ZSPECS(JLEV,JN)=1.0_JPRB/(YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,JN,IPTJB)**2)
        ENDIF
      ENDDO
    ENDDO
    CALL EFILL_ISOTROPIC(YDGEOMETRY,YDGEOMETRY%YRLAP%NVALUE,YDGEOMETRY%YRELAP%MVALUE,NFLEVG,0,NSMAX,NSPEC2,ZSPEC,ZSPECS,'SP')
    CALL ESPEREE(YDGEOMETRY,NFLEVG,IFLEV,ZSPECS,ZREEL)
    IF (MYPROC == 1)THEN
      DO JLEV=1,IFLEV
        WRITE(IULTMP,*) 'GRIDPOINT CORRELATION FOR VARIABLE ',&
         & JFIL,' AT LEVEL ',JLEV,' :'  
        WRITE(IULTMP,*) '  dist(km)         correl       '
        DO JGL=1,NDLON
          WRITE(IULTMP,FMT='(2(1X,E11.4))')&
           & (REAL(JGL-1,JPRB))*EDELX/1000._JPRB,&
           & ZREEL(JGL,JLEV)  
        ENDDO
      ENDDO
      CLOSE(IULTMP)
      CALL FREE_LUN(IULTMP)
    ENDIF
  ENDIF
ENDDO VARIABLE_LOOP
!---------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEJBCOR',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBCOR
