#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DYN_AD(YDGEOMETRY,YDGMV,YDGMV5,YDSURF5,&
 ! --- INPUT IN TL ----------------------------------------------------
 & YDMODEL,KST,KEND,PBETADT,PDT,&
 & PSLHDA,PSLHDD0,&
 & KIBL,POROGL,POROGM,&
 & PRE0,PRDELP0,PHI0,PHIF0,PCTY0,PKENE0,PATND,&
 & PGFL,&
 ! --- INPUT/OUTPUT IN TL ---------------------------------------------
 & KSETTLOFF,PGMV,PGMVS,&
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,&
 ! --- TRAJECTORY-INPUT -----------------------------------------------
 & PRE5,PRDELP5,PHI5,PCTY5,PSD_VF5,&
 ! --- TRAJECTORY-INOUT -----------------------------------------------
 & PGMV5,PGMV5S,PGFL5,PTRAJ_SLAG)

!**** *CPG_DYN_AD* - Adjoint grid point calculations: non lagged dynamics.

!     Purpose.
!     --------
!           Adjoint grid point calculations: non lagged dynamics
!           + simple physics.

!**   Interface.
!     ----------
!        *CALL* *CPG_DYN_AD(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        PBETADT   : BETADT or 0 according to configuration.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                   'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PSLHDA    : Scaling factor of the deformation in f(d) function
!                    (including the model resolution correction)
!        PSLHDD0   : Treshold for deformation tensor enhancement
!        KIBL      : index into YRCSGEOM/YRGSGEOM instances in YDGEOMETRY
!        POROGL    : zonal component of "grad(surf orography)"
!        POROGM    : meridian component of "grad(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PHI0      : geopotential height "gz" at t at half levels.
!        PHIF0     : geopotential height "gz" at t at full levels.
!        PCTY0     : contains vertical velocities, vertical integral of divergence at t.
!        PKENE0    : kinetic energy at t.
!        PATND     : adiabatic Lagrangian tendencies.
!        PGFL      : unified_treatment grid-point fields at t.

!     INPUT/OUTPUT:
!     -------------
!        PGMV      : GMV variables at t-dt and t.
!        PGMVS     : GMVS variables at t-dt and t.
!        PB1       : "SLBUF1" buffer.
!        PB2       : "SLBUF2" buffer.
!        PGMVT1    : GMV variables at t+dt.
!        PGMVT1S   : GMVS variables at t+dt.
!        PGFLT1    : t+dt term for the unified_treatment of grid-point fields
!                    (as input contains the non lagged physics).

!     TRAJECTORY (INPUT):
!     -------------------
!       PRE5,PRDELP5,
!       PHI5,
!       PCTY5,
!       PSD_VF5,
!       They are computed in CPG5_GP, see in CPG5_GP for comments.
!       PTRAJ_SLAG trajectory structure for SL quantities (non lagged part is read
!              directly here, don't need to transfer it from CPG5)

!     TRAJECTORY (INOUT):
!     -------------------
!       PGMV5     : GMV variables at t-dt and t (trajectory).
!       PGMV5S    : GMVS variables at t-dt and t (trajectory).
!       PGFL5     : GFL variables at t-dt and t (trajectory).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad, after CPGAD (old part 4 of CPGAD)

! Modifications
! -------------
!   Original     : 12 Jul 2004.
!   Modified by K. Yessad 21-Mar-2006: CPEULDYNAD instead of CPDYNAD+GNHDYNAD.
!   17-Apr-2007 S. Ivatek-S Over dimensioning of PGPNH and PGPNH5 to NFGPNH+1,
!                          boundary checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   F. Vana 13-Jan-2009: New dummies for KAPPA computation
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP_AD.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   K. Yessad (Dec 2011): various modifications.
!   K. Yessad (Nov 2012): simplify testings.
!   M. Diamantakis & F. Vana (Feb 2014): add code for LSETTLSVF option
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   E. Arbogast (Sep 2018): SURF comes from trajectory and is intent IN
! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LSLAG, LTWOTL
USE INTDYN_MOD,ONLY : YYTTND, YYTCTY5, YYTCTY0
USE YOMTRAJ  , ONLY : TRAJ_SLAG_TYPE, LPRTTRAJ
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)          ,INTENT(INOUT) :: YDGMV
TYPE(TGMV)          ,INTENT(INOUT) :: YDGMV5
TYPE(TSURF)         ,INTENT(IN)    :: YDSURF5
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KST
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KEND
INTEGER(KIND=JPIM)  ,INTENT(OUT)   :: KSETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PBETADT
REAL(KIND=JPRB)     ,INTENT(IN)    :: PDT
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSLHDA(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSLHDD0(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KIBL
REAL(KIND=JPRB)     ,INTENT(IN)    :: POROGL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)     ,INTENT(IN)    :: POROGM(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PRE0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PRDELP0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PHI0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PHIF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PCTY0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY0%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PKENE0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PB1(YDGEOMETRY%YRDIM%NPROMA,YDMODEL%YRML_DYN%YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDMODEL%YRML_DYN%YRPTRSLB2%NFLDSLB2)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM1)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PRE5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PRDELP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PHI5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PCTY5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY5%NDIM)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSD_VF5(YDGEOMETRY%YRDIM%NPROMA,YDSURF5%YSD_VFD%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGMV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV5%YT5%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGMV5S(YDGEOMETRY%YRDIM%NPROMA,YDGMV5%YT5%NDIMS)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGFL5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM5)
TYPE(TRAJ_SLAG_TYPE),INTENT(IN)    :: PTRAJ_SLAG
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB)       :: ZWRL95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cpeuldynad.intfb.h"
#include "lacdynad.intfb.h"
#include "vdiflczad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN_AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDVAB=>YDGEOMETRY%YRVAB, &
 &  YDDYN=>YDMODEL%YRML_DYN%YRDYN,YDPTRSLB1=>YDMODEL%YRML_DYN%YRPTRSLB1,YDPTRSLB2=>YDMODEL%YRML_DYN%YRPTRSLB2, &
 & YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY, &
 & YDPHLC=>YDMODEL%YRML_PHY_SLIN%YRPHLC,YDVDF=>YDMODEL%YRML_PHY_G%YRVDF)

ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIM5=>YGFL%NDIM5, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & LSETTLSVF=>YDDYN%LSETTLSVF, &
 & LEPHYS=>YDEPHY%LEPHYS, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & YT5=>YDGMV5%YT5, &
 & LSPHLC=>YDPHLC%LSPHLC, &
 & MSLB1C0=>YDPTRSLB1%MSLB1C0, MSLB1SP9=>YDPTRSLB1%MSLB1SP9, &
 & NFLDSLB1=>YDPTRSLB1%NFLDSLB1, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2, &
 & YSD_VF=>YDSURF5%YSD_VF, YSD_VFD=>YDSURF5%YSD_VFD, &
 & LMPHYS=>YDPHY%LMPHYS)
!     ------------------------------------------------------------------

!*       2.    Semi-lagrangian scheme 
!              -----------------------

!* Cases nsiter=0, predictor and corrector for lpc_full.

IF (LSLAG) THEN

!*       2.2   simplified physics.

  IF (((.NOT.LMPHYS).OR.LEPHYS).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZAD(YDVDF,YDVAB,YDPHLC,KST,KEND,NPROMA,NFLEVG,PDT,&
       & PSD_VF5(1,YSD_VF%YLSM%MP),PHI5,&
       & PHI0,PHIF0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
    ELSE
      CALL VDIFLCZAD(YDVDF,YDVAB,YDPHLC,KST,KEND,NPROMA,NFLEVG,PDT,&
       & PSD_VF5(1,YSD_VF%YLSM%MP),PHI5,&
       & PHI0,PHIF0,&
       & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
    ENDIF
  ENDIF

!*       2.1   Semi-lagrangian dynamics (not lagged part).

  ! First collapse the surface pressure increments to a 2-D field
  ! (C0 -> SP9) - from improved vectorization in LARCINAD
  PB1(KST:KEND,MSLB1SP9)=0.0_JPRB
  DO JLEV=1,NFLEVG
    PB1(KST:KEND,MSLB1SP9)=PB1(KST:KEND,MSLB1SP9)&
     & +PB1(KST:KEND,MSLB1C0-NFLSA+JLEV)
  ENDDO

  !    Reading trajectory for ZWRL95 quantity
  IF ( LSETTLSVF) THEN
    ZWRL95(KST:KEND,1:NFLEVG)=PTRAJ_SLAG%PWRL95(KST:KEND,1:NFLEVG)
    IF (LPRTTRAJ.AND.PTRAJ_SLAG%LASTCHUNK) WRITE(NULOUT,*) 'GREPTRAJ READ TRAJ_SLAG%PWRL95 IN CPG_DYN_AD'
  ENDIF

  CALL LACDYNAD(YDGEOMETRY,YDGMV,YDGMV5,YDEPHY,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN,YDPHY,KST,KEND,PBETADT,PDT,PSLHDA,PSLHDD0,&
   & KIBL,POROGL,POROGM,&
   & PGFL,PRE0,PRDELP0,PCTY0,PATND,KSETTLOFF,ZWRL95,&
   & PGMV(1,1,1),PGMVS(1,1),PB1(1,1),PB2(1,1),PGMVT1(1,1,1),PGMVT1S(1,1),&
   & PGFL5,PRE5,PRDELP5,PCTY5,PGMV5(1,1,1),PGMV5S(1,1))

ENDIF

!     ------------------------------------------------------------------

!*       3.    Eulerian scheme.
!              ----------------

!* Cases nsiter=0, predictor and corrector for lpc_full.

IF (.NOT.LSLAG) THEN

!*       3.2   Simple physics.

  IF (((.NOT.LMPHYS).OR.LEPHYS).AND.LSPHLC) THEN
    CALL VDIFLCZAD(YDVDF,YDVAB,YDPHLC,KST,KEND,NPROMA,NFLEVG,PDT,&
     & PSD_VF5(1,YSD_VF%YLSM%MP),PHI5,&
     & PHI0,PHIF0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))
  ENDIF

!*       3.1   Dynamics with Eulerian advection treatment

  CALL CPEULDYNAD(YDGEOMETRY,YDGMV,YDGMV5,YGFL,YDMODEL%YRML_DYN,YDPHY,KST,KEND,PBETADT,PDT,&
   & KIBL,PGFL,PKENE0,PCTY0,&
   & PRE0,PRDELP0,PATND,&
   & PGFLT1,PGMVT1(1,1,1),PGMVT1S(1,1),PGMV(1,1,1),PGMVS(1,1),&
   & PB2(1,1),&
   & PGMV5(1,1,1),PGFL5,PCTY5,PRE5,PRDELP5)

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_DYN_AD',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DYN_AD
