SUBROUTINE LARCINHB(YDGEOMETRY,KST,KPROF,KASLB1,KL0H,PLSCAWH,PRSCAWH,PB1,PGWF)

! LARCINHB - semi-LAgrangian scheme (Interpolation)

! Purpose
! -------
!   LARCINHB - semi-Lagrangian scheme: origin point interpolations
!   for quantities situated at interface levels, i.e. vertical wind.
!   This subroutine is called only if LNHDYN=LGWADV=.TRUE. and LVFE_GW=F.

!   Abbreviation "vwv" stands for "vertical wind variable".

! Interface
! ---------
!   INPUT:
!     KST         - first elt of arrays where computations are performed.
!     KPROF       - depth of work.
!     KASLB1      - horizontal dimension of SL fields.
!     KL0H        - index of the four western points of the 16 points interpolation grid.
!     PLSCAWH     - linear weights (distances) for interpolations.
!     PRSCAWH     - non-linear weights for interpolations.
!     PB1         - "SLBUF1" buffer for interpolations.

!   OUTPUT:
!     PGWF        - Interpolated 3D quantity at O in the "gw" eqn.

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!      Aug-2002 C. SMITH, based on subroutine LARCINB.

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning!
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   19-Nov-2004 F. Vana    introducing splines and LAITRE_GMV
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   28-Aug-2007 F. Vana    removing splines
!   30-Jun-2008 J. Masek   Dataflow for new SLHD interpolators.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   F. Vana  15-Oct-2009: option NSPLTHOI
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   F. Vana  21-Feb-2011: horiz. turbulence, N[x]LAG=4
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   S. Malardel (Nov 2013): COMAD weights for SL interpolations
!   F. Vana  13-Feb-2014  Distinguish between heat and momentum SLHD.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYNA  , ONLY : LSLHD_SVD, L3DTURB, LCOMAD_SVD
USE YOMDYN   , ONLY : YRDYN
USE PTRSLB1  , ONLY : YRPTRSLB1
USE INTDYNSL_MOD,ONLY : YYTRSCAWH, YYTLSCAWH

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0H(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG-1,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAWH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG-1,YYTLSCAWH%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAWH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG-1,YYTRSCAWH%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(KASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWF(YDGEOMETRY%YRDIM%NPROMA,1:YDGEOMETRY%YRDIMV%NFLEVG) 

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWK, IWKM
REAL(KIND=JPRB) :: ZGWF(YDGEOMETRY%YRDIM%NPROMA,1:YDGEOMETRY%YRDIMV%NFLEVG)
LOGICAL :: LLHOI2, LLMOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "laitre_gmv.intfb.h"
#include "laitli.intfb.h"

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LARCINHB',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & LQMHVD=>YRDYN%LQMHVD, LQMVD=>YRDYN%LQMVD, NSLDIMK=>YRDYN%NSLDIMK, &
 & NSPLTHOI=>YRDYN%NSPLTHOI, NSVDLAG=>YRDYN%NSVDLAG, &
 & MSLB1VD0=>YRPTRSLB1%MSLB1VD0, MSLB1VD9=>YRPTRSLB1%MSLB1VD9, &
 & MSLB1VDF9=>YRPTRSLB1%MSLB1VDF9, NFLDSLB1=>YRPTRSLB1%NFLDSLB1)
!------------------------------------------------------------------------------

! 0. PRELIMINARY INITIALISATIONS.

! Pointers for interpolation weights controlling the horizontal part of 3D turbulence
!  IWKM - momentum variables
IF (L3DTURB) THEN
  IWKM=2
ELSE
  IWKM=1
ENDIF

LLMOM=.TRUE.

! 1. ORIGIN POINT INTERPOLATIONS.

! * Vertical divergence equation.
CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKM, &
 & LCOMAD_SVD,LSLHD_SVD,LLMOM,LQMVD,LQMHVD,KL0H(1,0,0),PLSCAWH,PRSCAWH, &
 & PB1(1,MSLB1VD9),PGWF)

IF ((NSPLTHOI /= 0).AND.(NSVDLAG<4)) THEN
  ! --- part of the RHS requiring a "high order" interpolation
  !     not affected by a diffusion
  IF (NSPLTHOI == 1) THEN
    LLHOI2=.FALSE.
    IWK=NSLDIMK
  ELSE
    LLHOI2=LSLHD_SVD
    IWK=IWKM
  ENDIF
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWK, &
   & LCOMAD_SVD,LLHOI2,LLMOM,LQMVD,LQMHVD,KL0H(1,0,0),PLSCAWH,PRSCAWH, &
   & PB1(1,MSLB1VDF9),ZGWF)
  PGWF(KST:KPROF,1:NFLEVG)=PGWF(KST:KPROF,1:NFLEVG)+ZGWF(KST:KPROF,1:NFLEVG)
ENDIF

IF (NSVDLAG >= 3) THEN
  IF (LCOMAD_SVD) THEN
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAWH(1,0,YYTLSCAWH%M_WDLAMAD),PLSCAWH(1,0,YYTLSCAWH%M_WDLOMAD+1),&
     & KL0H(1,0,1),PLSCAWH(1,0,YYTLSCAWH%M_WDVERMAD),&
     & PB1(1,MSLB1VD0),ZGWF)
  ELSE
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAWH(1,0,YYTLSCAWH%M_WDLAT),PLSCAWH(1,0,YYTLSCAWH%M_WDLO+1),&
     & KL0H(1,0,1),PLSCAWH(1,0,YYTLSCAWH%M_WDVER),&
     & PB1(1,MSLB1VD0),ZGWF)
  ENDIF
  PGWF(KST:KPROF,1:NFLEVG)=PGWF(KST:KPROF,1:NFLEVG)+ZGWF(KST:KPROF,1:NFLEVG)
ENDIF

!------------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARCINHB',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINHB
