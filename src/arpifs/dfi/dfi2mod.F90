SUBROUTINE DFI2MOD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH,YDVARBC,YDTCV)

!**** *DFI2MOD*  - Controls integration for digital filter initialization

!     Purpose.
!     --------
!     CONTROLS  MODIFIED DIGITAL FILTER INITIALIZATION ON LEVEL 2

!**   Interface.
!     ----------
!        *CALL* *DFI2MOD(...)*

!        Explicit arguments :
!        --------------------
!        KSTDFI : number of integration steps in one direction
!        PSTEP  : time step for dfi
!        KSTDFIA: number of adiab. integration steps in one direction
!        PSTEPA : adiabatic time step for dfi
!        LDIFH  : controls horizontal diffusion for adiabatic integrations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!       DFI3   : deepest level DFI control routine
!       ZEROACU: sets accumulation arrays zero
!       COPSP  : duplicates spectral state vectors
!       DIFSP  : calculates difference of two sets of fields
!       CORSP  : calculates difference of two sets of fields
!       REAST  : resets astronomical constants after each integration session
!       SUGRIDF : initialize gridpoint fields

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      Gabor Radnoti GMAP/MICECO
!      Original : 92-12-24

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. El Khatib  26-Nov-2008  Cleaning
!      K. Yessad (July 2014): Move some variables.
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden     Sept 2016   Removed use of SPA3

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMRIP0      , ONLY : NINDAT, NSSSSS
USE YOMCT2       , ONLY : NSTAR2, NSTOP2
USE VARBC_CLASS  , ONLY : CLASS_VARBC
USE TOVSCV_MOD   , ONLY : TOVSCV
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to DFI3
TYPE(FIELDS)      ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)       ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTDFI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTEP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTDFIA
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTEPA
LOGICAL           ,INTENT(IN)    :: LDIFH
TYPE(CLASS_VARBC) ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)      ,INTENT(IN)    :: YDTCV

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IDEC, IDFI, ININDAT, INSSSSS, ISTAR2, ISTOP, ISTOP2, IFILE

LOGICAL :: LLDIAB, LLEPHYS, LLMPHYS, LLSPOR

REAL(KIND=JPRB) :: ZTSTEP

REAL(KIND=JPRB) :: ZDSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D), &
 &                 ZDSPD2D(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NFD2D)
REAL(KIND=JPRB) :: ZDSPA1(YDGEOMETRY%YRDIMV%NFLEVL,2)
REAL(KIND=JPRB) :: ZBSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D), &
 &                 ZBSPD2D(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NFD2D)
REAL(KIND=JPRB) :: ZBSPA1(YDGEOMETRY%YRDIMV%NFLEVL,2)
REAL(KIND=JPRB) :: ZASPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D), &
 &                 ZASPD2D(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NFD2D)
REAL(KIND=JPRB) :: ZASPA1(YDGEOMETRY%YRDIMV%NFLEVL,2)
REAL(KIND=JPRB) :: ZCSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NS3D), & 
 &                 ZCSPD2D(YDGEOMETRY%YRDIM%NSPEC2,YDMODEL%YRML_GCONF%YRDIMF%NFD2D)
REAL(KIND=JPRB) :: ZCSPA1(YDGEOMETRY%YRDIMV%NFLEVL,2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "copsp.intfb.h"
#include "corsp.intfb.h"
#include "dfi3.intfb.h"
#include "difsp.intfb.h"
#include "reast.intfb.h"
#include "zeroacu.intfb.h"
#include "sugridf.intfb.h" 
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DFI2MOD',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDSPEC=>YDFIELDS%YRSPEC, &
 &  YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY, &
 & YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YGFL=>YDMODEL%YRML_GCONF%YGFL, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NS3D=>YDDIMF%NS3D, NFD2D=>YDDIMF%NFD2D, &
 & NSPEC2=>YDDIM%NSPEC2, &
 & LMPHYS=>YDPHY%LMPHYS, LREASUR=>YDPHY%LREASUR, &
 & YQ=>YGFL%YQ, &
 & NFLSUR=>YDDIMV%NFLSUR, NFLEVL=>YDDIMV%NFLEVL, &
 & LEPHYS=>YDEPHY%LEPHYS, NSTOP=>YDRIP%NSTOP, &
 & TSTEP=>YDRIP%TSTEP)
!     ------------------------------------------------------------------

IF (YQ%LGP) THEN
CALL ABOR1('YQ%LGP not possible with this dfi option')
ENDIF


!*       0.    Initialize local variables and arrays
!              -------------------------------------

CALL ZEROACU(YDGEOMETRY,YDMODEL%YRML_GCONF,ZDSPA3,ZDSPD2D,ZDSPA1)
CALL COPSP(YDGEOMETRY,YDDIMF,ZCSPA3,ZCSPD2D,ZCSPA1,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)

!*       1. save constants to local ones before overwriting
!           -----------------------------------------------

LLMPHYS = LMPHYS
LLEPHYS = LEPHYS
ZTSTEP  = TSTEP
ISTAR2  = NSTAR2
ISTOP2  = NSTOP2
ISTOP   = NSTOP
NSTOP2  = 999
NSTOP   = 999
ININDAT = NINDAT
INSSSSS = NSSSSS

!* Launching different DFI sessions

!                           *********************************
!        2. DFI session:    * BACKWARD ADIABATIC            *
!                           *********************************

IDFI=1
LLDIAB=.FALSE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
 &        ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)

CALL COPSP(YDGEOMETRY,YDDIMF,ZASPA3,ZASPD2D,ZASPA1,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
CALL COPSP(YDGEOMETRY,YDDIMF,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,ZCSPA3,ZCSPD2D,ZCSPA1)

!                           *********************************
!        3. DFI session:    * FORWARD  ADIABATIC            *
!                           *********************************
IDFI=3
LLDIAB=.FALSE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
 & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)

CALL COPSP(YDGEOMETRY,YDDIMF,ZCSPA3,ZCSPD2D,ZCSPA1,ZDSPA3,ZDSPD2D,ZDSPA1)
CALL COPSP(YDGEOMETRY,YDDIMF,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,ZASPA3,ZASPD2D,ZASPA1)
CALL ZEROACU(YDGEOMETRY,YDMODEL%YRML_GCONF,ZDSPA3,ZDSPD2D,ZDSPA1)

!                           *********************************
!*       4. DFI session:    * FORWARD/1:     DIABATIC       *
!                           *********************************
IDFI=5
LLDIAB=.FALSE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
 &        ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)
IDFI=2
LLDIAB=.TRUE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
 &        ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)

CALL COPSP(YDGEOMETRY,YDDIMF,ZBSPA3,ZBSPD2D,ZBSPA1,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)

!                           *********************************
!        5. DFI session:    *    FORWARD/2:  DIABATIC       *
!                           *********************************
IDFI=3
LLDIAB=.TRUE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
 &        ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)

CALL COPSP(YDGEOMETRY,YDDIMF,ZASPA3,ZASPD2D,ZASPA1,ZDSPA3,ZDSPD2D,ZDSPA1)
CALL COPSP(YDGEOMETRY,YDDIMF,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,ZBSPA3,ZBSPD2D,ZBSPA1)
CALL ZEROACU(YDGEOMETRY,YDMODEL%YRML_GCONF,ZDSPA3,ZDSPD2D,ZDSPA1)

!                           *********************************
!        6. DFI session:    * BACKWARD ADIABATIC            *
!                           *********************************

IDFI=1
LLDIAB=.FALSE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
 &        ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)

CALL COPSP(YDGEOMETRY,YDDIMF,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,ZBSPA3,ZBSPD2D,ZBSPA1)

!                           *********************************
!        7. DFI session:    * FORWARD  ADIABATIC            *
!                           *********************************
IDFI=3
LLDIAB=.FALSE.
CALL DFI3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,LLDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
 &        ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,YDTCV)

CALL COPSP(YDGEOMETRY,YDDIMF,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,ZDSPA3,ZDSPD2D,ZDSPA1)

!*       8. Correction
!           ----------

CALL CORSP(YDGEOMETRY,YDDIMF,ZCSPA3,ZCSPD2D,ZCSPA1,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
CALL DIFSP(YDGEOMETRY,YDDIMF,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,ZASPA3,ZASPD2D,ZASPA1,ZCSPA3,ZCSPD2D,ZCSPA1)

!*       9. Reset original constants
!           ------------------------

LMPHYS = LLMPHYS
LEPHYS = LLEPHYS
TSTEP  = ZTSTEP
NSTAR2 = ISTAR2
NSTOP2 = ISTOP2
NSTOP  = ISTOP
IDFI=999
CALL REAST(YDRIP,IDFI,KSTDFI,ININDAT,INSSSSS,IDEC)
IF (LREASUR) THEN
  LLSPOR =.FALSE.
  IFILE=0
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL,IFILE,YDSPEC%OROG,LLSPOR)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DFI2MOD',1,ZHOOK_HANDLE)
END SUBROUTINE DFI2MOD
