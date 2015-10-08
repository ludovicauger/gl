SUBROUTINE LARCINBTL(YDGEOMETRY,YDGMV,KST,KPROF,KASLB1,LD2TLFF1,KL0,KLH0,&
 & PLSCAW,PRSCAW,PB1,PB15,&
 & PGMVF,PDP,PGFLF,PCF,PUFZ,PVFZ,&
 & PUF5,PVF5,PUFZ5,PVFZ5,PLSCAW5,PRSCAW5)

!**** *LARCINBTL - semi-LAgrangian scheme:(Interpolation)
!                                            (tangent-linear version)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINBTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST     - first element where computations are performed.
!          KPROF   - depth of work.
!          KASLB1  - horizontal dimension of SL fields
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PLSCAW  - linear weights (distances) for interpolations.
!          PRSCAW  - non-linear weights for interpolations.
!          PB1     - "SLBUF1" buffer for interpolations.
!          PB15    - "SLBUF1" buffer for interpolations (trajectory).

!        OUTPUT:
!          PGMVF   - Interpolated quantity at O for GMV.
!          PDP     - Interpolated 2D term at O for continuity equation.
!          PGFLF   - Interpolated quantity at O for GFL
!          PCF     - Interpolated 3D quantity at O in the continuity equation.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ    - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ    - Interpolated V-wind at O for L2TLFF=.T. option.
! ---------------------------- trajectory variables --------------------------
!          PUF5    - Trajectory for PGMVF(.,.,MGPGMV_U).
!          PVF5    - Trajectory for PGMVF(.,.,MGPGMV_V).
!          PUFZ5   - Trajectory for PUFZ.
!          PVFZ5   - Trajectory for PVFZ.
! ----------------------------------------------------------------------------

!        TRAJECTORY INPUT:
!          PLSCAW5 - linear weights (distances) for interpolations (trajectory).
!          PRSCAW5 - non-linear weights for interpolations (trajectory).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAPINEBTL.
!        Calls LAITRE_GMV_TL,LAITLITL,LAIDDITL

!     Reference.
!     ----------

!     Author.
!     -------
!      C. Temperton (ECMWF)
!      Original: 99/07/12

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D.Salmond     22-Dec-2003 Karim's Larcin cleaning
!      Modified 05-01-19 by C. Temperton: cleaning.
!      Modified 19-Mar-2007 K. Yessad: reorder according to LARCINB.
!      E.Holm      07/06/27: Option to advect without wind increments (LADV5)
!      F.Vana   30-Jun-2008: Weights driven interpolation
!      K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!      K. Yessad Nov 2009: rationalisation of dummy argument interfaces: PGMVF
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      F. Vana  13-Feb-2014  Distinguish between heat and mometum SLHD
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE YOMDYNA  , ONLY : LSLHD_W, LSLHD_T
USE YOMDYN   , ONLY : YRDYN
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB15 , ONLY : YRPTRSLB15
USE INTDYNSL_MOD,ONLY : YYTRSCAW, YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(KASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(KASLB1,YRPTRSLB15%NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NGPGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRSCAW%NDIM)
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZGMVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), &
 & ZGMVF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDUM5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: JLEV, JROF,JGFL

LOGICAL         :: LLADV5, LLSLHD_P, LLSLHD_GFL, LLMOM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "laidditl.intfb.h"
#include "laitlitl.intfb.h"
#include "laitre_gmv_tl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINBTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & NTLAG=>YRDYN%NTLAG, NVLAG=>YRDYN%NVLAG, NWLAG=>YRDYN%NWLAG, &
 & MGPGMV_T=>YDGMV%MGPGMV_T, MGPGMV_U=>YDGMV%MGPGMV_U, MGPGMV_V=>YDGMV%MGPGMV_V, &
 & NGPGMV=>YDGMV%NGPGMV, LSLHDHEAT=>YRDYN%LSLHDHEAT, &
 & MSLB1C9=>YRPTRSLB1%MSLB1C9, MSLB1GFL9=>YRPTRSLB1%MSLB1GFL9, &
 & MSLB1SP9=>YRPTRSLB1%MSLB1SP9, MSLB1T0=>YRPTRSLB1%MSLB1T0, &
 & MSLB1T9=>YRPTRSLB1%MSLB1T9, MSLB1U0=>YRPTRSLB1%MSLB1U0, &
 & MSLB1U9=>YRPTRSLB1%MSLB1U9, MSLB1UR9=>YRPTRSLB1%MSLB1UR9, &
 & MSLB1V0=>YRPTRSLB1%MSLB1V0, MSLB1V9=>YRPTRSLB1%MSLB1V9, &
 & MSLB1VR9=>YRPTRSLB1%MSLB1VR9, NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB1C95=>YRPTRSLB15%MSLB1C95, MSLB1GFL95=>YRPTRSLB15%MSLB1GFL95, &
 & MSLB1SP95=>YRPTRSLB15%MSLB1SP95, MSLB1T05=>YRPTRSLB15%MSLB1T05, &
 & MSLB1T95=>YRPTRSLB15%MSLB1T95, MSLB1U05=>YRPTRSLB15%MSLB1U05, &
 & MSLB1U95=>YRPTRSLB15%MSLB1U95, MSLB1UR95=>YRPTRSLB15%MSLB1UR95, &
 & MSLB1V05=>YRPTRSLB15%MSLB1V05, MSLB1V95=>YRPTRSLB15%MSLB1V95, &
 & MSLB1VR95=>YRPTRSLB15%MSLB1VR95, NFLDSLB15=>YRPTRSLB15%NFLDSLB15)

!     ------------------------------------------------------------------

!*       2.    ORIGIN POINT INTERPOLATIONS FOR GMV VARIABLES.
!              ----------------------------------------------

! * U-Momentum equation:

LLMOM=.TRUE.
! --- part of the RHS requiring a "high order" interpolation:
LLADV5=.FALSE.
CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
 & LSLHD_W,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
 & PB1(1,MSLB1U9),PB15(1,MSLB1U95),PGMVF(1,1,MGPGMV_U),PUF5)  

IF(NWLAG == 3) THEN
  ! --- save U in some cases:
  IF (LD2TLFF1) THEN
    ! Interpolate U at the origin point and use PUFZ
    ! to store the interpolated quantities.
    LLADV5=.FALSE.
    CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
     & LSLHD_W,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
     & PB1(1,MSLB1UR9),PB15(1,MSLB1UR95),PUFZ,PUFZ5)  
  ELSE
    ! Save PGMVF(.,.,MGPGMV_U) in case of refined treatment of
    ! Coriolis term and lagged physics in 2TL scheme:
    PUFZ(KST:KPROF,1:NFLEVG)=PGMVF(KST:KPROF,1:NFLEVG,MGPGMV_U)
    PUFZ5(KST:KPROF,1:NFLEVG)=PUF5(KST:KPROF,1:NFLEVG)
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  CALL LAITLITL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PB1(1,MSLB1U0),PB15(1,MSLB1U05),ZGMVF,ZGMVF5)  
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_U)=PGMVF(JROF,JLEV,MGPGMV_U)+ZGMVF(JROF,JLEV)
      PUF5(JROF,JLEV)=PUF5(JROF,JLEV)+ZGMVF5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * V-Momentum equation:

! --- part of the RHS requiring a "high order" interpolation:
LLADV5=.FALSE.
CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
 & LSLHD_W,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
 & PB1(1,MSLB1V9),PB15(1,MSLB1V95),PGMVF(1,1,MGPGMV_V),PVF5)  

IF(NWLAG == 3) THEN
  ! --- save V in some cases:
  IF (LD2TLFF1) THEN
    ! Interpolate V at the origin point and use PVFZ
    ! to store the interpolated quantities.
    LLADV5=.FALSE.
    CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
     & LSLHD_W,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
     & PB1(1,MSLB1VR9),PB15(1,MSLB1VR95),PVFZ,PVFZ5)  
  ELSE
    ! Save PGMVF(.,.,MGPGMV_V) in case of refined treatment of
    ! Coriolis term and lagged physics in 2TL scheme:
    PVFZ(KST:KPROF,1:NFLEVG)=PGMVF(KST:KPROF,1:NFLEVG,MGPGMV_V)
    PVFZ5(KST:KPROF,1:NFLEVG)=PVF5(KST:KPROF,1:NFLEVG)
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  CALL LAITLITL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PB1(1,MSLB1V0),PB15(1,MSLB1V05),ZGMVF,ZGMVF5)  
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_V)=PGMVF(JROF,JLEV,MGPGMV_V)+ZGMVF(JROF,JLEV)
      PVF5(JROF,JLEV)=PVF5(JROF,JLEV)+ZGMVF5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Temperature equation:

LLMOM=.FALSE. .OR. (.NOT.LSLHDHEAT)
! --- part of the RHS requiring a "high order" interpolation:
LLADV5=.FALSE.
CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
 & LSLHD_T,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
 & PB1(1,MSLB1T9),PB15(1,MSLB1T95),PGMVF(1,1,MGPGMV_T),ZDUM5)  

IF(NTLAG == 3) THEN
  ! --- part of the RHS requiring a trilinear interpolation:
  CALL LAITLITL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PB1(1,MSLB1T0),PB15(1,MSLB1T05),ZGMVF,ZDUM5)  
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_T)=PGMVF(JROF,JLEV,MGPGMV_T)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       3.    ORIGIN POINT INTERPOLATIONS FOR GFL VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.

DO JGFL=1,NUMFLDS
  IF(YCOMP(JGFL)%LADV) THEN
    IF (TRIM(YCOMP(JGFL)%CNAME) == 'TKE' ) THEN
      LLMOM=.TRUE.  ! the only momentum GFL variable so far
    ELSE
      LLMOM=.FALSE. .OR. (.NOT.LSLHDHEAT)
    ENDIF
    ! --- part of the RHS requiring a "high order" interpolation:
    !     (LAITRE_GFL_TL = LAITRE_GMV_TL for the time being)
    LLADV5=YCOMP(JGFL)%LADV5
    LLSLHD_GFL=( YCOMP(JGFL)%CSLINT == 'LAITRI(SLD) ' )
    CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
     & LLSLHD_GFL,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
     & PB1(1,MSLB1GFL9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)), &
     & PB15(1,MSLB1GFL95+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)),&
     & PGFLF(1,1,JGFL),ZDUM5)  
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       4.    ORIGIN POINT INTERPOLATIONS FOR GMVS VARIABLES.
!              -----------------------------------------------

LLMOM=.FALSE. .OR. (.NOT.LSLHDHEAT)
! The interpolations are tri-dimensional and 2D ones.

! * Continuity equation:

! --- 3D part of the RHS requiring a "high order" interpolation:
IF(NVLAG == 2) THEN
  LLADV5=.FALSE.
  LLSLHD_P=.FALSE.
  CALL LAITRE_GMV_TL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN, &
   & LLSLHD_P,LLMOM,LLADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
   & PB1(1,MSLB1C9),PB15(1,MSLB1C95),PCF,ZDUM5)  
ENDIF

! --- 3D part of the RHS requiring a trilinear interpolation:
IF(NVLAG == 3) THEN
  CALL LAITLITL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PB1(1,MSLB1C9),PB15(1,MSLB1C95),PCF,ZDUM5)  
ENDIF

! --- 2D part of the RHS requiring a "high order" interpolation:
CALL LAIDDITL(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & PRSCAW(1,1,YYTRSCAW%M_WCLA(1)),PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(1)),&
 & PRSCAW5(1,1,YYTRSCAW%M_WCLA(1)),PLSCAW5(1,1,YYTLSCAW%M_WDLO),PRSCAW5(1,1,YYTRSCAW%M_WCLO(1)),KLH0,&
 & PB1(1,MSLB1SP9),PB15(1,MSLB1SP95),PDP,ZDUM5)  

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARCINBTL',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINBTL

