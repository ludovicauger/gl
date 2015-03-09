SUBROUTINE PREDYNFPOS(LDBEFORE, YDSP, LDOOPS)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NFPOS, LFPART2, LALLOPR
USE YOMRIP   , ONLY : YRRIP
USE YOMLUN   , ONLY : NULOUT
USE YOMINI   , ONLY : LDFI
USE YOMDIMF  , ONLY : YRDIMF
USE YOMFPC   , ONLY : LFPPACKING
USE SURFACE_FIELDS_MIX, ONLY : YRSURF, SURF_STORE, SURF_RESTORE
USE SPECTRAL_FIELDS_MOD , ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), DEALLOCATE_SPEC

!     ------------------------------------------------------------------

IMPLICIT NONE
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
ASSOCIATE(LVOR=>YRDIMF%LVOR, &
 & NSTOP=>YRRIP%NSTOP, &
 & YSP_RRD=>YRSURF%YSP_RRD)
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
  CALL WRSPEC(YDSP)
! And surface temperature
  IF (YSP_RRD%NUMFLDS > 0) THEN
    CALL SURF_STORE(YRSURF)
  ENDIF

!        2.2 Pack input I/O data

  IF (LLPACKING_ACTIVE) THEN  
    CALL PRESPFPOS(YDSP)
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
! Furthermore this trick works also for nfpos=928 since we can't call sprt(0) 
! in specfita if nfpos=928.
! How clever, isn't it ? And how dangerous, too, to enter scan2m with "zero"
! gridpoint action ... REK.
  IF (.NOT.(NFPOS == 928 .AND. LFPART2)) THEN
! Get Vorticity for FULLPOS
    LLVOR_SAVE=LVOR
    LVOR=.TRUE.
    LLOOPS=.false.
    IF (PRESENT(LDOOPS)) LLOOPS=LDOOPS
    IF (LLOOPS) THEN
      CALL STEPO_OOPS('0AA000000',YDSP)
    ELSE
      CALL STEPO('0AA000000',YDSP)
    ENDIF
    LVOR=LLVOR_SAVE 
  ENDIF

  IF (.NOT.(NSTOP > 0 .OR. LDFI)) THEN
    CALL DEALLOCATE_SPEC(YDSP)
    IF (LALLOPR) WRITE(NULOUT,*) 'SPA3 DEALLOCATED'
  ENDIF
ENDIF

!*       4.    READ BACK MODEL DATE AFTER POST-PROCESSING
!              ------------------------------------------

IF (LLAFTER .AND. LLPACKING_ACTIVE) THEN

! Read back model spectral arrays
  CALL RDSPEC(LLKEEP, YDSP)
! And surface temperature
  IF (YSP_RRD%NUMFLDS > 0) THEN
    CALL SURF_RESTORE(YRSURF)
  ENDIF

ENDIF

CALL GSTATS(1776,1)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREDYNFPOS
