SUBROUTINE PREDYNFPOS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,LDBEFORE, YDSP, LDOOPS)

!**** *PREDYNFPOS*  - Prepare before dynamic post-processing

!     Purpose.
!     --------
!        To save and and pre-condition input data before post-processing

!**   Interface.
!     ----------
!        *CALL* *PREDYNFPOS(CDCONF)

!        Explicit arguments :
!        --------------------
!           LDBEFORE : .TRUE. before post-processing ; .FALSE. after

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    
!        WRSPEC   - write out spectral arrays
!        RDSPEC   - read in spectral arrays
!        PRESPFPOS - pack spectral data and surface temperature
!                    prior to post-processing

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*
!        Original : 31-Jul-2012 from PRESPFPOS

!     Modifications.
!     --------------
!        J Hague  : Sep-2013  optional YDSP added
!        K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LALLOPR
USE YOMRIP   , ONLY : YRRIP
USE YOMLUN   , ONLY : NULOUT
USE YOMINI   , ONLY : LDFI
USE YOMDIMF  , ONLY : YRDIMF
USE YOMFPC   , ONLY : LFPPACKING
USE SPECTRAL_FIELDS_MOD , ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), DEALLOCATE_SPEC
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)  :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT) :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

LOGICAL  ,INTENT(IN)    :: LDBEFORE
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
LOGICAL, OPTIONAL, INTENT(IN) :: LDOOPS
!     ------------------------------------------------------------------
LOGICAL :: LLKEEP,LLPACKING_ACTIVE,LLAFTER,LLVOR_SAVE,LLOOPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "rdspec.intfb.h"
#include "wrspec.intfb.h"
#include "prespfpos.intfb.h"
#include "stepo.intfb.h"
#include "stepo_oops.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(LVOR=>YRDIMF%LVOR, &
 & NSTOP=>YRRIP%NSTOP)
!      -----------------------------------------------------------

!*       1.    VARIOUS INITIALIZATION
!              ----------------------

CALL GSTATS(1776,0)

LLKEEP=.TRUE.
LLPACKING_ACTIVE=(NSTOP > 0 .OR. LDFI) .AND. LFPPACKING
LLAFTER=.NOT.LDBEFORE

!*       2.    SAVE MODEL DATA AND PACK INPUT DATA
!              -----------------------------------

IF (LDBEFORE .AND. LLPACKING_ACTIVE) THEN

!        2.1 Save input I/O data

! Save model spectral arrays
  CALL WRSPEC(YDDIMV,YDSP)

!        2.2 Pack input I/O data

  IF (LLPACKING_ACTIVE) THEN  
    CALL PRESPFPOS(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDSP)
  ENDIF

ENDIF

!*       3.    CONVERT INPUT DATA
!              ------------------

!        3.1 Inverse spectral transforms + convert Tv into T if (lsprt)

IF (LDBEFORE) THEN

! Bypass this step only in the 2nd part of the fullpos conf 928

! Note that calling stepo here rather than (e)transinvh enables to enter scan2m
! because we enter scan2m once cdconf(3:3) /= '0', 
! and that way we convert TV into T if (lsprt) in scan2m.
! After all, it is meaningfull not to separate these two operations since RT
! applies for spectral variables.
! How clever, isn't it ? And how dangerous, too, to enter scan2m with "zero"
! gridpoint action ... REK.
! Get Vorticity for FULLPOS
  LLVOR_SAVE=LVOR
  LVOR=.TRUE.
  LLOOPS=.FALSE.
  IF (PRESENT(LDOOPS)) LLOOPS=LDOOPS
  IF (LLOOPS) THEN
    CALL STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0AA000000')
  ELSE
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0AA000000',YDSP,YDVARBC)
  ENDIF
  LVOR=LLVOR_SAVE 

  IF (.NOT.(NSTOP > 0 .OR. LDFI)) THEN
    CALL DEALLOCATE_SPEC(YDSP)
    IF (LALLOPR) WRITE(NULOUT,*) 'SPA3 DEALLOCATED'
  ENDIF
ENDIF

!*       4.    READ BACK MODEL DATE AFTER POST-PROCESSING
!              ------------------------------------------

IF (LLAFTER .AND. LLPACKING_ACTIVE) THEN

! Read back model spectral arrays
  CALL RDSPEC(YDDIMV,LLKEEP, YDSP)

ENDIF

CALL GSTATS(1776,1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREDYNFPOS
