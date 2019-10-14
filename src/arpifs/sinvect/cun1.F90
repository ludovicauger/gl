SUBROUTINE CUN1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)

!**** *CUN1*  - Controls the job to compute unstable modes at level 1

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Compute unstable modes

!**   Interface.
!     ----------
!        *CALL* *CUN1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     CUN2   - level 2 control routine for unstable modes
!     ----------     SU1YOM - initialize level 1 commons

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!      Joseph Tribbia                     *ECMWF*
!      Original : 91-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulation 

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT1   , ONLY : N1POS, N1GDI, N1SDI
USE YOMCT0   , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT
USE YOMLCZ   , ONLY : NITERL, NWEIGL, XKAPA, L_BALANCED_REDUCTION
USE VARBC_CLASS,ONLY: CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to CUN2
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC

INTEGER(KIND=JPIM) :: IITERL, IWEIGL
REAL(KIND=JPRB) :: ZKAPA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "balanced_reduction.intfb.h"
#include "cnt2.intfb.h"
#include "cun2.intfb.h"
#include "su1yom.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CUN1',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY)

ASSOCIATE(LNEBCO=>YDPHY%LNEBCO, LNEIGE=>YDPHY%LNEIGE, LNEBN=>YDPHY%LNEBN, &
 & LMPHYS=>YDPHY%LMPHYS, LVDIF=>YDPHY%LVDIF, LHMTO=>YDPHY%LHMTO, &
 & LSTRA=>YDPHY%LSTRA, LSFHYD=>YDPHY%LSFHYD, LRAY=>YDPHY%LRAY, &
 & LCVRA=>YDPHY%LCVRA, LGWD=>YDPHY%LGWD, LTHERMO=>YDPHY%LTHERMO)
!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
N1POS=0
N1GDI=0
N1SDI=1
!      ------------------------------------------------------------------

!*       2.    Call level 2 control routine.
!              -----------------------------

!*  2.1 : trajectory computation

IF (.NOT. LECMWF) THEN
  WRITE(NULOUT,'('' >> Sub CUN1 : COMPUTE TRAJECTORY'')')
  CALL CNT2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT)
  LMPHYS=.FALSE.
  LTHERMO=.FALSE.
  LVDIF=.FALSE.
  LRAY=.FALSE.
  LGWD=.FALSE.
  LCVRA=.FALSE.
  LSTRA=.FALSE.
  LSFHYD=.FALSE.
  LNEBCO=.FALSE.
  LNEBN=.FALSE.
  LNEIGE=.FALSE.
  LHMTO=.FALSE.
ENDIF

!*  2.2 : unstable mode

IF (.NOT.L_BALANCED_REDUCTION) THEN
  CALL CUN2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT)
ELSE
  IITERL=NITERL
  IWEIGL=NWEIGL
  ZKAPA=XKAPA
  CALL BALANCED_REDUCTION(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,XKAPA,IITERL,IWEIGL)
ENDIF
!      ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CUN1',1,ZHOOK_HANDLE)
END SUBROUTINE CUN1
