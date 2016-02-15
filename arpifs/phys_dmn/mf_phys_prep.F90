SUBROUTINE MF_PHYS_PREP(YDGEOMETRY,YDGMV,&
 ! --- INPUT -----------------------------------------------------------------
 & KST,KEND,POROG,PGMV,PR0,PR9,&
 & PGWFT0,PGWFT9,PGWFL,PGWFM,PNHPRE0F,PNHPRE9F,PNHPRE0H,PNHPRE9H,&
 & PRE0F,PRE9F,PRE0,PRE9,PXYB0,PXYB9,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PW0,PW9,PW0L,PW0M,PRE0F_PHY,PRE9F_PHY,PRE0_PHY,PRE9_PHY,&
 & PREHYD0F_PHY,PREHYD9F_PHY,PREHYD0_PHY,PREHYD9_PHY,&
 & PXYB0_PHY,PXYB9_PHY)

!**** *MF_PHYS_PREP* .

!     Purpose.
!     --------
!         Does preparations for MF physics (some memory transfers
!          for example)

!**   Interface.
!     ----------
!        *CALL* *MF_PHYS_PREP(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!      KST              : first element of work.
!      KEND             : last element of work.
!      POROG            : surface orography.
!      PGMV             : upper air GMV variables at time t and t-dt.
!      PR0              : air constant "R" at t.
!      PR9              : air constant "R" at t-dt.
!      PGWFT0           : [gw] at full levels at t.
!      PGWFT9           : [gw] at full levels at t-dt.
!      PGWFL            : zonal comp grad(gw) at full levels at time t.
!      PGWFM            : merid comp grad(gw) at full levels at time t.
!      PNHPRE0F         : "pre" at full levels (time t).
!      PNHPRE9F         : "pre" at full levels (time t-dt).
!      PNHPRE0H         : "pre" at half levels (time t).
!      PNHPRE9H         : "pre" at half levels (time t-dt).
!      PRE0F            : "prehyd" or "presim" at full levels at time t.
!      PRE9F            : "prehyd" or "presim" at full levels at time t-dt.
!      PRE0             : "prehyd" or "presim" at half levels at time t.
!      PRE9             : "prehyd" or "presim" at half levels at time t-dt.
!      PXYB0            : contains pressure depth, "delta", "alpha" at time t.
!      PXYB9            : contains pressure depth, "delta", "alpha" at time t-dt.

!     OUTPUT:
!     -------
!      PW0              : "w" at full levels at time t.
!      PW9              : "w" at full levels at time t-dt.
!      PW0L             : zonal comp grad(w) at full levels at t.
!      PW0M             : merid comp grad(w) at full levels at t.
!      PRE0F_PHY        : input "pre" for AROME at full levels at time t.
!      PRE9F_PHY        : input "pre" for AROME at full levels at time t-dt.
!      PRE0_PHY         : input "pre" for AROME at half levels at time t.
!      PRE9_PHY         : input "pre" for AROME at half levels at time t-dt.
!      PREHYD0F_PHY     : input "prehyd" for phys. at full levels at t.
!      PREHYD9F_PHY     : input "prehyd" for phys. at full levels at t-dt.
!      PREHYD0_PHY      : input "prehyd" for phys. at half levels at t.
!      PREHYD9_PHY      : input "prehyd" for phys. at half levels at t-dt.
!      PXYB0_PHY        : contains pressure depth, "delta", "alpha" for physics input at t.
!      PXYB9_PHY        : contains pressure depth, "delta", "alpha" for physics input at t-dt.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        K. Yessad (March 2008), after some CPG pieces of code.

!     Modifications.
!     --------------
!   K. Yessad (March 2009): correct false comments for LRWSDLG=T
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   F. Vana  22-Feb_2011:  Horizontal derivatives of w for 3D TKE shear
!   R. El Khatib 16-Mar-2012 Cleaning
!     -------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LTWOTL   ,LNHDYN
USE YOMCST   , ONLY : RG
USE YOMARPHY , ONLY : YRARPHY
USE YOMDYNA  , ONLY : LRWSDLR  ,L3DTURB
USE INTDYN_MOD,ONLY : YYTXYB0_PHY,YYTXYB9_PHY,YYTXYB0  ,YYTXYB9

!     -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB),INTENT(IN)       :: POROG(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),INTENT(IN)       :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB),INTENT(IN)       :: PR0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PR9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PGWFT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PGWFT9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PGWFL(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PGWFM(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PNHPRE0F(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PNHPRE9F(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PNHPRE0H(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN)       :: PNHPRE9H(YDGEOMETRY%YRDIM%NPROMNH,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT)    :: PRE0F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),INTENT(INOUT)    :: PRE9F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),INTENT(INOUT)    :: PRE0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),INTENT(INOUT)    :: PRE9(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),INTENT(INOUT)    :: PXYB0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB0%NDIM) 
REAL(KIND=JPRB),INTENT(INOUT)    :: PXYB9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB9%NDIM) 
REAL(KIND=JPRB),INTENT(OUT)      :: PW0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),INTENT(OUT)      :: PW9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),INTENT(OUT)      :: PW0L(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PW0M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PRE0F_PHY(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PRE9F_PHY(YDGEOMETRY%YRDIM%NPROMM9,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PRE0_PHY(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PRE9_PHY(YDGEOMETRY%YRDIM%NPROMM9,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PREHYD0F_PHY(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PREHYD9F_PHY(YDGEOMETRY%YRDIM%NPROMM9,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PREHYD0_PHY(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PREHYD9_PHY(YDGEOMETRY%YRDIM%NPROMM9,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)      :: PXYB0_PHY(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB0_PHY%NDIM) 
REAL(KIND=JPRB),INTENT(OUT)      :: PXYB9_PHY(YDGEOMETRY%YRDIM%NPROMM9,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB9_PHY%NDIM) 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZUSG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gnhdlrb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MF_PHYS_PREP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDSPGEOM=>YDGEOMETRY%YSPGEOM, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDHSLMER=>YDGEOMETRY%YRHSLMER,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDVAB=>YDGEOMETRY%YRVAB, &
  & YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDVSLETA=>YDGEOMETRY%YRVSLETA, YDVSPLIP=>YDGEOMETRY%YRVSPLIP)
ASSOCIATE(YT0=>YDGMV%YT0, YT9=>YDGMV%YT9, &
 & LMPA=>YRARPHY%LMPA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NPROMNH=>YDDIM%NPROMNH, NPROMA=>YDDIM%NPROMA, &
 & NPROMM9=>YDDIM%NPROMM9, NDIMGMV=>YDGMV%NDIMGMV)

!     ------------------------------------------------------------------

!        1.    Input for AROME physics: transfer "w" and "pre"
!              -----------------------------------------------

! This piece of code was in CPG before CY34.
! Saves "w" and "pre" (input for AROME physics)

ZUSG=1.0_JPRB/RG

PW9(:,:)=0.0_JPRB
IF (L3DTURB.AND.LNHDYN) THEN
  PW0(KST:KEND,1:NFLEVG)=PGWFT0(KST:KEND,1:NFLEVG)*ZUSG
  PW0L(KST:KEND,1:NFLEVG)=PGWFL(KST:KEND,1:NFLEVG)*ZUSG
  PW0M(KST:KEND,1:NFLEVG)=PGWFM(KST:KEND,1:NFLEVG)*ZUSG
ELSE
  PW0(:,:)=0.0_JPRB
  PW0L(:,:)=0.0_JPRB
  PW0M(:,:)=0.0_JPRB
ENDIF
PRE0F_PHY(:,:)=0.0_JPRB
PRE0_PHY(:,:)=0.0_JPRB
PRE9F_PHY(:,:)=0.0_JPRB
PRE9_PHY(:,:)=0.0_JPRB

IF (LMPA) THEN
  IF (LNHDYN.AND.LTWOTL) THEN
    PRE0F_PHY(KST:KEND,1:NFLEVG)=PNHPRE0F(KST:KEND,1:NFLEVG)
    PRE0_PHY(KST:KEND,0:NFLEVG)=PNHPRE0H(KST:KEND,0:NFLEVG)
    PW0(KST:KEND,1:NFLEVG)=PGWFT0(KST:KEND,1:NFLEVG)*ZUSG
  ELSEIF (LNHDYN.AND.(.NOT.LTWOTL)) THEN
    PRE9F_PHY(KST:KEND,1:NFLEVG)=PNHPRE9F(KST:KEND,1:NFLEVG)
    PRE9_PHY(KST:KEND,0:NFLEVG)=PNHPRE9H(KST:KEND,0:NFLEVG)
    PW9(KST:KEND,1:NFLEVG)=PGWFT9(KST:KEND,1:NFLEVG)*ZUSG
  ELSEIF ((.NOT.LNHDYN).AND.LTWOTL) THEN
    PRE0F_PHY(KST:KEND,1:NFLEVG)=PRE0F(KST:KEND,1:NFLEVG)
    PRE0_PHY(KST:KEND,0:NFLEVG)=PRE0(KST:KEND,0:NFLEVG)
    PW0(KST:KEND,1:NFLEVG)=PGWFT0(KST:KEND,1:NFLEVG)*ZUSG
  ELSEIF ((.NOT.LNHDYN).AND.(.NOT.LTWOTL)) THEN
    PRE9F_PHY(KST:KEND,1:NFLEVG)=PRE9F(KST:KEND,1:NFLEVG)
    PRE9_PHY(KST:KEND,0:NFLEVG)=PRE9(KST:KEND,0:NFLEVG)
    PW9(KST:KEND,1:NFLEVG)=PGWFT9(KST:KEND,1:NFLEVG)*ZUSG
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!        2.    LRWSDLR=T: restore variables based on "prehyd" 
!              ----------------------------------------------

! If LRWSDLR=T (NH model only),
!  input quantities (computed in GPPREH+GPXYB+GPPREF) are
!  "presim" quantities. MF physics keeps the thin layer assumption for the
!  time being, so hydrostatic pressures quantities must be transformed
!  to provide "prehyd"-based quantities to the physics input.
!  (k.y.: maybe something must be done also for "etadot d prehyd/d eta" and
!  "omega/prehyd" but I don't know how to proceed). 
!  We recall that d(presim)/d(prehyd)=(r**2/a**2)*(G/g).
!  If LRWSDLR=F we do a simple copy.

! "t" variables.
IF (LNHDYN.AND.LRWSDLR) THEN
  CALL GNHDLRB(YDGEOMETRY,NPROMA,KST,KEND,.FALSE., &
   & POROG,PGMV(1,1,YT0%MT),PR0,PGMV(1,1,YT0%MSPD),PRE0F,PRE0,&
   & PXYB0(1,1,YYTXYB0%M_DELP),PXYB0(1,1,YYTXYB0%M_RDELP),PXYB0(1,1,YYTXYB0%M_LNPR),PXYB0(1,1,YYTXYB0%M_ALPH),&
   & PREFO=PREHYD0F_PHY,PREHO=PREHYD0_PHY,&
   & PDELPO=PXYB0_PHY(1,1,YYTXYB0_PHY%M_DELP),PRDELPO=PXYB0_PHY(1,1,YYTXYB0_PHY%M_RDELP),&
   & PLNPRO=PXYB0_PHY(1,1,YYTXYB0_PHY%M_LNPR),PALPHO=PXYB0_PHY(1,1,YYTXYB0_PHY%M_ALPH))
ELSE
  PREHYD0F_PHY(KST:KEND,1:NFLEVG)=PRE0F(KST:KEND,1:NFLEVG)
  PREHYD0_PHY(KST:KEND,0:NFLEVG)=PRE0(KST:KEND,0:NFLEVG)
  PXYB0_PHY(KST:KEND,1:NFLEVG,YYTXYB0_PHY%M_DELP)=PXYB0(KST:KEND,1:NFLEVG,YYTXYB0%M_DELP)
  PXYB0_PHY(KST:KEND,1:NFLEVG,YYTXYB0_PHY%M_RDELP)=PXYB0(KST:KEND,1:NFLEVG,YYTXYB0%M_RDELP)
  PXYB0_PHY(KST:KEND,1:NFLEVG,YYTXYB0_PHY%M_LNPR)=PXYB0(KST:KEND,1:NFLEVG,YYTXYB0%M_LNPR)
  PXYB0_PHY(KST:KEND,1:NFLEVG,YYTXYB0_PHY%M_ALPH)=PXYB0(KST:KEND,1:NFLEVG,YYTXYB0%M_ALPH)
ENDIF

! "t-dt" variables.
IF (.NOT.LTWOTL) THEN
  IF (LNHDYN.AND.LRWSDLR) THEN
    CALL GNHDLRB(YDGEOMETRY,NPROMA,KST,KEND,.FALSE., &
     & POROG,PGMV(1,1,YT9%MT),PR9,PGMV(1,1,YT9%MSPD),PRE9F,PRE9,&
     & PXYB9(1,1,YYTXYB9%M_DELP),PXYB9(1,1,YYTXYB9%M_RDELP),PXYB9(1,1,YYTXYB9%M_LNPR),PXYB9(1,1,YYTXYB9%M_ALPH),&
     & PREFO=PREHYD9F_PHY,PREHO=PREHYD9_PHY,&
     & PDELPO=PXYB9_PHY(1,1,YYTXYB9_PHY%M_DELP),PRDELPO=PXYB9_PHY(1,1,YYTXYB9_PHY%M_RDELP),&
     & PLNPRO=PXYB9_PHY(1,1,YYTXYB9_PHY%M_LNPR),PALPHO=PXYB9_PHY(1,1,YYTXYB9_PHY%M_ALPH))
  ELSE
    PREHYD9F_PHY(KST:KEND,1:NFLEVG)=PRE9F(KST:KEND,1:NFLEVG)
    PREHYD9_PHY(KST:KEND,0:NFLEVG)=PRE9(KST:KEND,0:NFLEVG)
    PXYB9_PHY(KST:KEND,1:NFLEVG,YYTXYB9_PHY%M_DELP)=PXYB9(KST:KEND,1:NFLEVG,YYTXYB9%M_DELP)
    PXYB9_PHY(KST:KEND,1:NFLEVG,YYTXYB9_PHY%M_RDELP)=PXYB9(KST:KEND,1:NFLEVG,YYTXYB9%M_RDELP)
    PXYB9_PHY(KST:KEND,1:NFLEVG,YYTXYB9_PHY%M_LNPR)=PXYB9(KST:KEND,1:NFLEVG,YYTXYB9%M_LNPR)
    PXYB9_PHY(KST:KEND,1:NFLEVG,YYTXYB9_PHY%M_ALPH)=PXYB9(KST:KEND,1:NFLEVG,YYTXYB9%M_ALPH)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MF_PHYS_PREP',1,ZHOOK_HANDLE)
END SUBROUTINE MF_PHYS_PREP
