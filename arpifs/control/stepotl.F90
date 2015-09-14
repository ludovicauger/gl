SUBROUTINE STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF, YDSPEC)

!**** *STEPOTL*  - Controls tangent linear integration at lowest level

!     Purpose.
!     --------
!     Controls the tangent linear integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOTL(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF                (in)
!   1   : configuration of IOPACK        IO handling
!   2+3 : configuration of (E)TRANSINVH  inverse transforms
!   4   : configuration of SCAN2MTL      grid point computations   (under SCAN2M*)
!   6   : configuration of OBS           comparison to observations(under SCAN2M*)
!   7   : configuration of ECOUPL1       coupling for LAM models
!   8   : configuration of (E)TRANSDIRH  direct transforms
!   9   : configuration of (E)SPC..      spectral space computations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       Mats Hamrud and Philippe Courtier  *ECMWF*
!       Original    : 87-10-15

! Modifications
! -------------
!   J.Vivoda    : 03-2002  PC schemes for NH dynamics (LPC_XXXX keys)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   01-Jul-2008 :B. Chapnik LL_CPL consistent between stepotl and ad
!   F. Vana     : 13-Jan-2009 Remove useless LSPC_FROM_DI key
!   K. Yessad (Sep 2010): organigramme simplification.
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   K. Yessad (Dec 2011): various contributions.
!   F. Vana  28-Nov-2013: Redesigned trajectory handling
!   K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMCT0   , ONLY : LR2D, NCONF, LOPDIS, LELAM
USE YOMRIP   , ONLY : YRRIP
USE YOMDYNA  , ONLY : LRUBC
USE YOMCT3   , ONLY : NSTEP
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YEMLAP   , ONLY : YRLEP
USE YOMLAP   , ONLY : YRLAP
USE YOMTIM   , ONLY : RSTART, RVSTART, RTIMEF
USE ELBC0A_MOD,ONLY : NECRIPL, NECOTL
USE ELBC0B_MOD,ONLY : YRELBC0B
USE YOMTRAJ  , ONLY : TRAJEC
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)         :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)          :: YDMTRAJ
CHARACTER(LEN=9)  ,INTENT(IN)       :: CDCONF 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
!     ------------------------------------------------------------------
CHARACTER(LEN=1)   :: CLCONF_TRANSDIR
INTEGER(KIND=JPIM) :: ISPEC2, ISPEC2V
INTEGER(KIND=JPIM) :: IJUM

LOGICAL :: LLESPCL      ! do spectral nudging in LAM models
LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point GFL
LOGICAL :: LL_DFISTEP
LOGICAL :: LLIAU        ! do IAU in LAM models

REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "ecoupl1.intfb.h"
#include "espcm.intfb.h"
#include "etransdirh.intfb.h"
#include "etransinvh.intfb.h"
#include "iopack.intfb.h"
#include "opdis.intfb.h"
#include "scan2mtl.intfb.h"
#include "spcm.intfb.h"
#include "spc2m.intfb.h"
#include "transdirh.intfb.h"
#include "transinvh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP)

!     ------------------------------------------------------------------

!*       0.    VARIOUS INITIALIZATIONS
!              -----------------------

! Timestepping on grid-point GFL is done when both:
! - grid-point calculations are required
! - direct spectral transforms are required
LL_TST_GPGFL=(CDCONF(7:8) /= '00')

CALL GSTATS(1889,0)
CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
IJUM=NINT(MAX(ZJUM/100._JPRB,1.0_JPRB))
IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0)THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL '',A9)') NSTEP,CDCONF
ENDIF
CALL GSTATS(1889,1)

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOTL ',ZCT,ZVT,ZWT,RSTART,RTIMEF)
ENDIF

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  LLCPL = (YRELBC0B%LECOBI.AND.NECRIPL == 1.AND..NOT.LRUBC) .AND.((&
   & CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.&
   & CDCONF(6:6) == '1')&
   & .AND.CDCONF(5:5) == '0').AND.(&
   & NCONF/100 == 0.OR.NCONF/100 == 2.OR.&
   & NCONF/100 == 7.OR.NCONF == 801.OR. NECOTL < 0)
ELSE
  LLCPL=.FALSE.
ENDIF

IF (CDCONF(7:7)=='D') THEN
  LL_DFISTEP=.TRUE.
ELSE
  LL_DFISTEP=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!*       1.    READ TRAJECTORY (NOT NORMALLY DONE HERE ANY LONGER).
!              ----------------------------------------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(YDGEOMETRY,YDFIELDS,YDGFL5,CDCONF(1:1), YDSPEC, PTRAJEC=TRAJEC(NSTEP))
ENDIF
!     ------------------------------------------------------------------

!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0')THEN

  IF (LELAM) THEN
    CALL ETRANSINVH(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,CDCONF, YDSPEC)
  ELSE
    CALL TRANSINVH(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CDCONF, YDSPEC)
  ENDIF

ENDIF
!     ------------------------------------------------------------------

!*       3.    GRIDPOINT COMPUTATIONS.
!             ------------------------

IF(CDCONF(3:8) /= '000000') THEN
  CALL SCAN2MTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF,LL_TST_GPGFL,LL_DFISTEP,TRAJEC(NSTEP))
ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

!Moved to CNT4TL
!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(7:8) /= '00')THEN
  CLCONF_TRANSDIR=CDCONF(8:8)
  IF (LELAM) THEN
    IF (LLCPL) CALL ECOUPL1(YDGEOMETRY,YDGFL,YDGMV,LL_DFISTEP)
    CALL ETRANSDIRH(YDGEOMETRY,YDGFL,YDGMV,CLCONF_TRANSDIR, YDSPEC)
  ELSE
    CALL TRANSDIRH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF_TRANSDIR, YDSPEC)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN

  IF (LELAM) THEN
    IF (LR2D) THEN
      CALL ABOR1('STEPOTL : ESPC2M DOES NOT EXIST')
    ELSE
      ! no spectral nudging in TL code for the time being
      LLESPCL=.FALSE.
      ! no IAU in TL code 
      LLIAU=.FALSE.
      ISPEC2=0
      ISPEC2V=0
      CALL ESPCM(YDGEOMETRY,CDCONF(9:9),LLESPCL,LLIAU,ISPEC2,ISPEC2V,YRLAP,YRLEP,YDSPEC)
    ENDIF
  ELSE
    IF (LR2D) THEN
      CALL SPC2M(YDGEOMETRY,CDCONF(9:9),YRLAP,YDSPEC)
    ELSE
      CALL SPCM(YDGEOMETRY,CDCONF(9:9),YRLAP,YDSPEC)
    ENDIF
  ENDIF

ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPOTL',1,ZHOOK_HANDLE)
END SUBROUTINE STEPOTL

