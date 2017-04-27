#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CALL_SL(YDGEOMETRY,YDGMV,&
 ! --- INPUT ------------------------------------------------------------------
 & YDMODEL,PGFL,&
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & YDSL,KVSEPC,KVSEPL,PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,PGFLPC,&
 ! --- OUTPUT -----------------------------------------------------------------
 & KL0,PLSCAW,PUP9,PVP9,PTP9,PGFLP9,KLH0,PRSCAW,PSCO)

!**** *CALL_SL* - Semi-Lagrangian Interpolation

!     Purpose.
!     --------
!           Semi-Lagrangian Interpolation

!**   Interface.
!     ----------
!        *CALL* *CALL_SL*

!        Explicit arguments :
!        --------------------
!        INPUT:
!          PGFL        - grid-point fields

!        INPUT/OUTPUT:
!          YDSL        - SL_STRUCT definition
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp)
!          KVSEPL      - vertical separation (used in SL adjoint, linear intrp)
!          PB1         - SLBUF1-buffer for interpolations.
!          PB2         - SLBUF2-buf to communicate info from non lag to lag dyn.
!          PGMVT1      - t+dt GMV (upper air) variables.
!          PGMVT1S     - t+dt GMVS (surface) variables.
!          PGFLT1      - SL-buf to communicate info on unified_treatment
!                        grid-point fields
!          PGFLPC      - to store PC scheme quantities for GFL

!        OUTPUT:
!          KL0         - indices of the four western points of the 16 point
!                        interpolation grid
!          PLSCAW     -  linear weights (distances) for interpolations.
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LSLPHY=.T. only).
!          PGFLP9      - Interpolated quantity at O in unified_treatment
!                        grid-point fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL.

!     Author.
!     -------
!        Deborah Salmond 

! Modifications
! -------------
!   Modified 01-03-16 by M. Janousek: add calls to LAM routines
!   Modified 01-06-26 by K. YESSAD:
!    - cleanings (remove useless variables),
!      update or correct some comments, especially in the context of the
!      introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!      are interpolated and no longer winds if lvercor=true).
!    - Restore options using Hermite vertical interpolations.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   Modified at ECMWF (24 -> 24R1): some local arrays become allocatable.
!   Modified 01-10-15 D.Salmond: FULLIMP mods.
!   Modified 02-10-01 G.Mozdzynski: support for radiation on-demand comms
!   Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 09-2002  P.Smolikova: variable d4 in NH
!   Modified 08-2002  C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!   Modified 04-2003  K. YESSAD: bug correction.
!   Modified 03-10-01 G. Radnoti: update calls to eslextpol*
!   Modified 08-2003  F. Vana: option LSLHD.
!   Modified 08-2003  P.Smolikova: option LRDBBC.
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   M.Hortal  01-Dec-2003 Extra-fields produced in the dynamics
!   D.Salmond 22-Dec-2003 Karim's Larcin cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   Modified 04-11-04 F. Vana: regularization of SLHD
!   20-Feb-2005 J. Vivoda GWADV scheme for PC_FULL 
!   14-Oct-2005 Y. Bouteloup SL computation of CVGQ for French physics
!   22-02-2006 O. Spaniel: Phasing CY31
!   K. Yessad 07-02-2007: Splitting alti/surf for (gw) in NH+LGWADV.
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   Modified 28-Aug-2007 F. Vana: removing 4 points splines arrays
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   26-Aug-2008 J. Masek and F. Vana   New dataflow for SLHD interpolators.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad Dec 2008: merge SLCOMM+SLCOMM1 -> SLCOMM.
!   K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!   K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   G. Mozdzynski (Aug 2011): support higher order interpolation
!   M. Diamantakis (June 2012): add code for quasi-monotone mass fixer 
!   G. Mozdzynski (May 2012): further cleaning
!   M. Diamantakis (Feb 2013): simplify mass fixers to avoid extra arg PCUB
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   R. El Khatib 27-Jul-2016 interface to eslextpol
! End Modifications
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV       , ONLY : TGMV
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCT0       , ONLY : LSLAG, LRPLANE, LSLPHY
USE YOMMP0       , ONLY : NPROC
USE YOMDYNA      , ONLY : LPC_CHEAP
USE YOMMASK      , ONLY : NFIXSFLD
USE EINT_MOD     , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM, &
 &                                       YDGEOMETRY%YRDIM%NGPBLKS) 
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC(YDGEOMETRY%YRDIM%NGPBLKS) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL(YDGEOMETRY%YRDIM%NGPBLKS) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,YDMODEL%YRML_DYN%YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDMODEL%YRML_DYN%YRPTRSLB2%NFLDSLB2,YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM,&
 &                                         YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM1, &
 &                                         YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIMPC,&
 &                                         YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLP9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NUMFLDS,&
 &                                         YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTLSCAW%NDIM,&
 &                                         YDGEOMETRY%YRDIM%NGPBLKS)
! * Indices for interpolation of full-level data.
INTEGER(KIND=JPIM), INTENT(OUT)  :: KLH0 (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3,YDGEOMETRY%YRDIM%NGPBLKS)     ! 2nd index
! * Interpolation weights and indices for interpolation of layer quantities
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,&
 &                                         YDMODEL%YRML_DYN%YYTRSCAW%NDIM,&
 &                                         YDGEOMETRY%YRDIM%NGPBLKS)     ! cf. PRSCAW in LAPINEB
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTSCO%NDIM, &
 &                                       YDGEOMETRY%YRDIM%NGPBLKS)
! cf. PSCO in LAPINEB
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JSTGLO, IST, IEND, IBL

LOGICAL :: LLINC, LLSLPHY, LLDIAB, LLEXCLUDE
INTEGER(KIND=JPIM) :: IDUMARR(2)

!                                                       for interp. grid.
! * Indices for interpolation of half-level (interface) data.
INTEGER(KIND=JPIM) :: IL0H(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG-1,0:3,YDGEOMETRY%YRDIM%NGPBLKS)

! * interpolated quantities arrays.
REAL(KIND=JPRB) :: ZUF (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)       ! cf. PUF in LAPINEA.
REAL(KIND=JPRB) :: ZVF (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)       ! cf. PVF in LAPINEA.
! * weights, interpolation grid, geometry.
REAL(KIND=JPRB) :: ZCCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTCCO%NDIM,YDGEOMETRY%YRDIM%NGPBLKS) ! cf. PCCO in LAPINEB

! * Interpolation weights and indices for interp. of interlayer quantities
REAL(KIND=JPRB) :: ZLSCAWH(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG-1,YDMODEL%YRML_DYN%YYTLSCAWH%NDIM, &
 &                         YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZRSCAWH(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG-1,YDMODEL%YRML_DYN%YYTRSCAWH%NDIM, &
 &                         YDGEOMETRY%YRDIM%NGPBLKS)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "eslextpol.intfb.h"
#include "lapinea.intfb.h"
#include "lapineb.intfb.h"
#include "slcomm.intfb.h"
#include "slcomm2a.intfb.h"
#include "slextpol.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CALL_SL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM,  YDCSGEOM=>YDGEOMETRY%YRCSGEOM, &
 &  YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, &
 & YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVSPLIP=>YDGEOMETRY%YRVSPLIP, &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, YDHSLMER=>YDGEOMETRY%YRHSLMER,  YDSPGEOM=>YDGEOMETRY%YSPGEOM,  &
 & YDDYN=>YDMODEL%YRML_DYN%YRDYN,YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YDPTRSLB2=>YDMODEL%YRML_DYN%YRPTRSLB2, &
 & YDPTRSLB1=>YDMODEL%YRML_DYN%YRPTRSLB1, &
  & YDECUCONVCA=>YDMODEL%YRML_PHY_EC%YRECUCONVCA,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,  &
  & YDGPDDH=>YDMODEL%YRML_DIAG%YRGPDDH)

ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIMPC=>YGFL%NDIMPC, &
 & NUMFLDS=>YGFL%NUMFLDS, YQ=>YGFL%YQ, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSUL=>YDDIMV%NFLSUL, &
 & NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
 & LCA_ADVECT=>YDECUCONVCA%LCA_ADVECT, LCUCONV_CA=>YDECUCONVCA%LCUCONV_CA, &
 & RLATDEP=>YDECUCONVCA%RLATDEP, RLONDEP=>YDECUCONVCA%RLONDEP, &
 & LAGPHY=>YDEPHY%LAGPHY, LEPHYS=>YDEPHY%LEPHYS, &
 & LMPHYS=>YDPHY%LMPHYS, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & YT1=>YDGMV%YT1, &
 & GFLTNDSL_DDH=>YDGPDDH%GFLTNDSL_DDH, GMVTNDSI_DDH=>YDGPDDH%GMVTNDSI_DDH, &
 & GMVTNDSL_DDH=>YDGPDDH%GMVTNDSL_DDH, &
 & MSLB1UR0=>YDPTRSLB1%MSLB1UR0, MSLB1WR0=>YDPTRSLB1%MSLB1WR0, &
 & NFLDSLB1=>YDPTRSLB1%NFLDSLB1, RPARSL1=>YDPTRSLB1%RPARSL1, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ---------------------------

! * Lagged physics is called.
LLDIAB = (LMPHYS.OR.LEPHYS) .AND. LAGPHY
LLSLPHY = LSLPHY.AND.LLDIAB.AND.LSLAG
LLINC=.FALSE.
LLEXCLUDE=.TRUE.

!     ------------------------------------------------------------------

!*       2.    FIRST PART OF PROCESSOR COMMUNICATIONS WHEN NEEDED.
!              ---------------------------------------------------

IF( .NOT.(LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN

  CALL GSTATS(8,2)
  CALL GSTATS(51,0)

  IF (NPROC > 1) THEN

    IF(YDSL%LSLONDEM)THEN
      YDSL%LSLONDEM_ACTIVE=.TRUE.
      NFIXSFLD(1)=MSLB1UR0
      NFIXSFLD(2)=MSLB1WR0+NFLEVG+NFLSUL
    ENDIF

    IF (YDSL%LSLONDEM_ACTIVE) THEN
      CALL SLCOMM(YDSL,NFIXSFLD,NFLDSLB1,LLINC,1,PB1)
    ELSE
      CALL SLCOMM(YDSL,IDUMARR,NFLDSLB1,LLINC,0,PB1)
    ENDIF

  ENDIF

  IF (YDSL%LSLONDEM_ACTIVE) THEN
    YDSL%MASK_SL2=0
    IF (.NOT.LRPLANE) THEN
      CALL SLEXTPOL(YDGEOMETRY%YRDIM,YDSL,NFLDSLB1,NFIXSFLD,3,RPARSL1,PB1,KMASK2=YDSL%MASK_SL2)  
    ELSE
      CALL ESLEXTPOL(YDGEOMETRY,YDSL,NFLDSLB1,NFIXSFLD,3,PB1,KMASK2=YDSL%MASK_SL2)  
    ENDIF
  ELSE
    IF (.NOT.LRPLANE) THEN
      CALL SLEXTPOL(YDGEOMETRY%YRDIM,YDSL,NFLDSLB1,IDUMARR,1,RPARSL1,PB1)  
    ELSE
      CALL ESLEXTPOL(YDGEOMETRY,YDSL,NFLDSLB1,IDUMARR,1,PB1)  
    ENDIF
  ENDIF

  CALL GSTATS(51,1)
  CALL GSTATS(37,0)

ENDIF

!     ------------------------------------------------------------------

!*       3.    SL-TRAJECTORY RESEARCH, WEIGHTS AND INTERP. GRID CALCULATION.
!              -------------------------------------------------------------

IF( .NOT.(LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN

  CALL GSTATS(1004,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JSTGLO,IST,IEND,IBL)
  DO JSTGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    IBL=(JSTGLO-1)/NPROMA+1

    CALL LAPINEA(&
     ! --- INPUT --------------------------------------------------------------
     & YDGEOMETRY,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN,IST,IEND,YDSL,IBL,PB1(1,1),PB2(1,1,IBL),&
     ! --- INPUT/OUTPUT -------------------------------------------------------
     & KVSEPC(IBL),KVSEPL(IBL),&
     ! --- OUTPUT -------------------------------------------------------------
     & ZCCO(1,1,1,IBL),ZUF(1,1,IBL),ZVF(1,1,IBL),&
     & KL0(1,1,0,IBL),KLH0(1,1,0,IBL),PLSCAW(1,1,1,IBL),PRSCAW(1,1,1,IBL),&
     & IL0H(1,0,0,IBL),ZLSCAWH(1,0,1,IBL),ZRSCAWH(1,0,1,IBL),&
     & PSCO(1,1,1,IBL),PGFLT1(1,1,1,IBL))

  ENDDO

!$OMP END PARALLEL DO
  CALL GSTATS(1004,1)

  IF (LCUCONV_CA .AND. LCA_ADVECT) THEN
    RLONDEP(1:NPROMA,1:NFLEVG,1:NGPBLKS)=ZCCO(1:NPROMA,1:NFLEVG,YDMODEL%YRML_DYN%YYTCCO%M_RLON,1:NGPBLKS)
    RLATDEP(1:NPROMA,1:NFLEVG,1:NGPBLKS)=ZCCO(1:NPROMA,1:NFLEVG,YDMODEL%YRML_DYN%YYTCCO%M_RLAT,1:NGPBLKS)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    SECOND PART OF PROCESSOR COMMUNICATIONS WHEN NEEDED.
!              ----------------------------------------------------

IF( .NOT.(LPC_CHEAP.AND.(NCURRENT_ITER > 0)) .AND. (&
 & NPROC > 1 .AND. YDSL%LSLONDEM_ACTIVE)) THEN

  LLINC=.FALSE.
  CALL GSTATS(37,2)
  CALL GSTATS(89,0)

  CALL SLCOMM2A(YDGEOMETRY%YRDIM,YDSL,NFIXSFLD,LLEXCLUDE,&
   & YDSL%MASK_SL2,&
   & NFLDSLB1,LLINC,PB1)

  CALL GSTATS(89,1)
  CALL GSTATS(37,3)

  IF (.NOT.LRPLANE) THEN
    CALL SLEXTPOL(YDGEOMETRY%YRDIM,YDSL,NFLDSLB1,NFIXSFLD,2,RPARSL1,PB1)  
  ELSE
    CALL ESLEXTPOL(YDGEOMETRY,YDSL,NFLDSLB1,NFIXSFLD,2,PB1)  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    INTERPOLATIONS.
!              ---------------

CALL GSTATS(1005,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JSTGLO,IST,IEND,IBL)
DO JSTGLO=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IBL=(JSTGLO-1)/NPROMA+1

  CALL LAPINEB(YDGEOMETRY,YDGMV,&
   ! --- INPUT -------------------------------------------------------------
   & YDMODEL,NFLDSLB2,IST,IEND,YDSL,JSTGLO,LLSLPHY,&
   & IBL,&
   & KL0(1,1,0,IBL),KLH0(1,1,0,IBL),PLSCAW(1,1,1,IBL),PRSCAW(1,1,1,IBL),&
   & IL0H(1,0,0,IBL),ZLSCAWH(1,0,1,IBL),ZRSCAWH(1,0,1,IBL),&
   & ZUF(1,1,IBL),ZVF(1,1,IBL),PB1(1,1),PGFL(1,1,YQ%MP,IBL),&
   ! --- INPUT/OUTPUT ------------------------------------------------------
   & PSCO(1,1,1,IBL),ZCCO(1,1,1,IBL),&
   & PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL),&
   & PGFLPC(1,1,1,IBL),&
   & GMVTNDSL_DDH(1,1,1,IBL),GFLTNDSL_DDH(1,1,1,IBL),GMVTNDSI_DDH(1,1,1,IBL),&
   ! --- OUTPUT ------------------------------------------------------------
   & PUP9(1,1,IBL),PVP9(1,1,IBL),PTP9(1,1,IBL),PGFLP9(1,1,1,IBL))

ENDDO

!$OMP END PARALLEL DO
CALL GSTATS(1005,1)

!     ------------------------------------------------------------------

!*       6.    FINAL ACTIONS AND DEALLOCATIONS.
!              ---------------------------------

IF( .NOT.(LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN
  CALL GSTATS(37,1)
  CALL GSTATS(8,3)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CALL_SL',1,ZHOOK_HANDLE)
END SUBROUTINE CALL_SL
