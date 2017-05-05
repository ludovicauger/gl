SUBROUTINE LAPINEAAD(YDGEOMETRY,YDML_GCONF,YDML_DYN,KST,KPROF,YDSL,KSTGLO,&
 & KIBL,&
 & PINC,KINC,KDIM1,KDIM2,&
 & PB1,PB2,PB15,&
 & PCCO,PCCO5,&
 & KL0,PLSCAW,PRSCAW,PLSCAW5,&
 & PSCO,PLEV,PSCO5,PLEV5,&
 & PUF5,PVF5,POUT5,KLOCK)

!**** *LAPINEAAD* - semi-LAgrangian scheme:(Interpolation - Part A)
!                                               (adjoint version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the semi-Lagrangian trajectory.
!           Computes the weights ready for interpolations at origin point.

!**   Interface.
!     ----------
!        *CALL* *LAPINEAAD(.....)

!        Explicit arguments :
!        --------------------
!          KST      - first element of arrays where computations are performed.
!          KPROF    - depth of work.
!          YDSL     - SL_STRUCT definition.
!          KSTGLO   - global offset into nproma buffer.
!          KIBL     - index into YRGSGEOM/YRCSGEOM instances in YDGEOMETRY
!          KDIM1,KDIM2 - dimensions of KINC, PINC
!          KINC     - addresses of interpolation increments in global buffer
!          PINC     - interpolation increments to global buffer (vector only)
!          PB1      - SLBUF1-buffer for interpolations.
!          PB2      - SLBUF2-buf to communicate info from non lag. to lag. dyn.
!          PB15     - SLBUF1-buf traj for interpolations.

!          PCCO     - information about comput. space position of interpol. point.
!          PCCO5    - cf. PCCO (trajectory)
!          KL0      - index of the four western points
!                     of the 16 points interpolation grid.
!          PLSCAW   - linear weights (distances) for interpolations.
!          PRSCAW   - non-linear weights for interpolations.
!          PLSCAW5  - linear weights (distances) for interpolations (trajectory).
!          PSCO     - information about geographic position of interpol. point.
!          PLEV     - vertical coordinate of the interpolation point.
!          PSCO5    - cf. PSCO (trajectory)
!          PLEV5    - cf. PLEV (trajectory)
!          PUF5     - interpolated U-wind (trajectory)
!          PVF5     - interpolated V-wind (trajectory)
!          POUT5    - indicator of O point of the SL trajectory (for LAM only).
!                     If O lays inside the domain, the value is zero.
!          KLOCK    - ??? (used for OpenMP purposes).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       See includes below.
!       Called by CALL_SL_AD.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!      C. Temperton (ECMWF)
!      Original : 99/10/15

! Modifications (list from LAPINEAD)
! -------------
!   Modified Jul 2001 by K. YESSAD: update dummy arguments of LAINOR.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   16-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   Modified 05-01-11 by C. Temperton: streamlining.
!   Modified 05-02-02 by C. Temperton: transfer computations from
!                            end of LAIDEPAD to start of LARMESAD.
!   D.Salmond     08-Feb-2005 New LAPINEAAD
!   K. Yessad     07-Sep-2005 Now calls directly LARCINAAD
!   Modified 21-06-2006 by F. Vana: LRPLANE=.T.
!   F. Vana       08-Jan-2007 KDEP for vectorized (LAM) adjoint
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   F. Vana       14-Aug-2008 Weights driven interpolation + optimization.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   F. Vana :     11-Dec-2008 OpenMP for vector platforms
!   F. Vana     13-Jan-2009: TL/AD of SLHD
!   K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!   G. Mozdzynski (May 2012): further cleaning
!   F. Vana  13-Feb-2014 KappaT for heat quentities.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
! End Modifications
!------------------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD     , ONLY : MODEL_DYNAMICS_TYPE
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMCT0                 , ONLY : LRPLANE
USE YOMDYNA                , ONLY : LSLHD, LSLHDQUAD, LSLHD_OLD
USE YOMCST                 , ONLY : RPI
USE EINT_MOD               , ONLY : SL_STRUCT

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(IN):: YDML_GCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL
INTEGER(KIND=JPIM),INTENT(OUT)   :: KINC(KDIM1,KDIM2,YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PINC(KDIM1,KDIM2,YDML_DYN%YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,YDML_DYN%YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB2%NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(YDSL%NASLB1,YDML_DYN%YRPTRSLB15%NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTCCO%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3,YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTLSCAW%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTSCO%NDIM, &
 & YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP-1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLSDEPI(YDSL%NDGSAH:YDSL%NDGENH)

REAL(KIND=JPRB) :: ZGMDTX(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZGMDTY(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: ISTALAT(YDSL%NDGSAH:YDSL%NDGENH)
INTEGER(KIND=JPIM) :: IGLGLO, JGL
INTEGER(KIND=JPIM) :: ITIP, IDIM, IROT, IL0(1,1,0:3)

LOGICAL :: LLOCK_UP

REAL(KIND=JPRB) :: ZDEPI

REAL(KIND=JPRB) :: ZUF0(1),ZVF0(1),ZWF0(1),ZWRL0(1),ZWRL05(1)
REAL(KIND=JPRB) :: ZLSCAW5(1,1,YDML_DYN%YYTLSCAW%NDIM)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "larcinaad.intfb.h"
#include "larmesad.intfb.h"
#include "elarmesad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEAAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 &  YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL), &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM(KIBL), YDEGEO=>YDGEOMETRY%YREGEO, YDDYN=>YDML_DYN%YRDYN, &
 & YDPTRSLB1=>YDML_DYN%YRPTRSLB1, &
 & YDPTRSLB2=>YDML_DYN%YRPTRSLB2,YDRIP=>YDML_GCONF%YRRIP, &
 & YDPTRSLB15=>YDML_DYN%YRPTRSLB15)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & LADVF=>YDDYN%LADVF, NITMP=>YDDYN%NITMP, NVSEPC=>YDDYN%NVSEPC, &
 & NVSEPL=>YDDYN%NVSEPL, VETAON=>YDDYN%VETAON, VETAOX=>YDDYN%VETAOX, &
 & EDELX=>YDEGEO%EDELX, EDELY=>YDEGEO%EDELY, &
 & MSLB1UR9=>YDPTRSLB1%MSLB1UR9, MSLB1VR9=>YDPTRSLB1%MSLB1VR9, &
 & NFLDSLB1=>YDPTRSLB1%NFLDSLB1, &
 & MSLB1UR95=>YDPTRSLB15%MSLB1UR95, MSLB1VR95=>YDPTRSLB15%MSLB1VR95, &
 & NFLDSLB15=>YDPTRSLB15%NFLDSLB15, &
 & MSLB2KAPPA=>YDPTRSLB2%MSLB2KAPPA, MSLB2KAPPA5=>YDPTRSLB2%MSLB2KAPPA5, &
 & MSLB2KAPPAT=>YDPTRSLB2%MSLB2KAPPAT, MSLB2KAPPAT5=>YDPTRSLB2%MSLB2KAPPAT5, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2, &
 & RTDT=>YDRIP%RTDT)
!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

ZDEPI=2.0_JPRB*RPI

DO JGL=MAX(YDSL%NDGSAG,YDSL%NDGSAL+YDSL%NFRSTLOFF-YDSL%NSLWIDE)-YDSL%NFRSTLOFF,&
   & MIN(YDSL%NDGENG,YDSL%NDGENL+YDSL%NFRSTLOFF+YDSL%NSLWIDE)-YDSL%NFRSTLOFF  
  IGLGLO=JGL+YDSL%NFRSTLOFF
  ZLSDEPI(JGL)=REAL(YDSL%NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IF(LRPLANE) THEN
  ZGMDTX (KST:KPROF)=0.5_JPRB*YDGSGEOM%GM(KST:KPROF)*RTDT/EDELX
  ZGMDTY (KST:KPROF)=0.5_JPRB*YDGSGEOM%GM(KST:KPROF)*RTDT/EDELY
ENDIF

DO JGL=MAX(YDSL%NDGSAH,LBOUND(YDSL%NSLOFF,1)),MIN(YDSL%NDGENH,UBOUND(YDSL%NSLOFF,1))
  ISTALAT(JGL)=YDSL%NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF WEIGHTS AND INDICES ARRAYS FOR INTERPOLATIONS.
!              -------------------------------------------------------------

IF (LRPLANE) THEN
! * Use PSCO (SINLA and COPHI) to transfer origin point coordinates from LAPINEA5
!   before they are overwritten by "2 Omega vectorial a k". The perturbations
!   are stored there in LARCINB in order to be consistent with the NL code.
  IF(LADVF) THEN
    PCCO5(KST:KPROF,1:NFLEVG,YDML_DYN%YYTCCO%M_RLON,NITMP)=PSCO5(KST:KPROF,1:NFLEVG,YDML_DYN%YYTSCO%M_SINLA,NITMP)
    PCCO5(KST:KPROF,1:NFLEVG,YDML_DYN%YYTCCO%M_RLAT,NITMP)=PSCO5(KST:KPROF,1:NFLEVG,YDML_DYN%YYTSCO%M_COPHI,NITMP)
    PCCO(KST:KPROF,1:NFLEVG,YDML_DYN%YYTCCO%M_RLON)=PSCO(KST:KPROF,1:NFLEVG,YDML_DYN%YYTSCO%M_SINLA)
    PCCO(KST:KPROF,1:NFLEVG,YDML_DYN%YYTCCO%M_RLAT)=PSCO(KST:KPROF,1:NFLEVG,YDML_DYN%YYTSCO%M_COPHI)
    PSCO(KST:KPROF,1:NFLEVG,YDML_DYN%YYTSCO%M_SINLA)=0.0_JPRB
    PSCO(KST:KPROF,1:NFLEVG,YDML_DYN%YYTSCO%M_COPHI)=0.0_JPRB
  ENDIF
ENDIF

IROT=1
IDIM=1
LLOCK_UP=.FALSE.
ITIP=3

! * Remark: IL0,ZLSCAW5,ZWRL0,ZWRL05,ZUF0,ZVF0,ZWF0
!   are not used in this call of LARCINAAD.

CALL LARCINAAD(YDGEOMETRY,YDML_GCONF%YGFL,YDML_DYN,IDIM,KSTGLO,KST,KPROF,YDSL,&
 & ISTALAT,LSLHD,LSLHDQUAD,LSLHD_OLD,ITIP,IROT,LRPLANE,LLOCK_UP,ZLSDEPI,&
 & KIBL,&
 & PSCO,PLEV,&
 & PSCO5(1,1,1,NITMP),PLEV5(1,1,NITMP),&
 & PB2(1,MSLB2KAPPA),PB2(1,MSLB2KAPPA5),&
 & PB2(1,MSLB2KAPPAT),PB2(1,MSLB2KAPPAT5),&
 & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),ZWRL0,&
 & PB15(1,MSLB1UR95),PB15(1,MSLB1VR95),ZWRL05,&
 & NVSEPC,NVSEPL,KLOCK,&
 & PINC(1,1,NITMP),KINC(1,1,NITMP),KDIM1,KDIM2,&
 & PCCO,ZUF0,ZVF0,ZWF0,&
 & PCCO5(1,1,1,NITMP),&
 & IL0,PLSCAW,PRSCAW,ZLSCAW5)

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE SL TRAJECTORY.
!              ---------------------------------

IF (LRPLANE) THEN
  CALL ELARMESAD(YDGEOMETRY,YDML_DYN,YDML_GCONF,KSTGLO,KST,KPROF,YDSL,ISTALAT,ZGMDTX,ZGMDTY,PB1,PB15,PB2,&
   & PINC,KINC,KDIM1,KDIM2,&
   & ZLSDEPI,KIBL,&
   & PSCO,PLEV,PCCO,&
   & KL0,KLOCK,PSCO5,PLEV5,PCCO5,PLSCAW5,POUT5)
ELSE
  CALL LARMESAD(YDGEOMETRY,YDML_GCONF,YDML_DYN,KSTGLO,KST,KPROF,YDSL,ISTALAT,PB1,PB15,PB2,&
   & PINC,KINC,KDIM1,KDIM2,&
   & ZLSDEPI,KIBL,&
   & PSCO,PLEV,PCCO,&
   & KL0,KLOCK,PSCO5,PLEV5,PCCO5,PUF5,PVF5,PLSCAW5)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAPINEAAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEAAD
