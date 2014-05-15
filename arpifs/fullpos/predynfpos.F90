SUBROUTINE PREDYNFPOS(LDBEFORE,YDSP)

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

!     Modifications.
!     --------------
!        Original : 31-Jul-2012 from PRESPFPOS
!        J Hague  : Sep-2013  optional YDSP added
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NSTOP    ,NFPOS    ,LFPART2 ,LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMINI   , ONLY : LDFI
USE YOMSP    , ONLY : SPA3     ,SPA2
USE SURFACE_FIELDS_MIX  , ONLY : SURF_STORE, SURF_RESTORE, YSP_RRD
USE YOMDIMF  , ONLY : LVOR
USE YOMMP0   , ONLY :  MYPROC
USE YOMFPC   , ONLY : LFPPACKING

USE SPECTRAL_FIELDS_DATA , ONLY : SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE
LOGICAL  ,INTENT(IN)    :: LDBEFORE
TYPE(SPECTRAL_FIELD),OPTIONAL ,INTENT(INOUT)  :: YDSP

!     ------------------------------------------------------------------

LOGICAL :: LLKEEP,LLPACKING_ACTIVE,LLAFTER,LLVOR_SAVE
LOGICAL :: LJPRNT=.FALSE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "rdspec.intfb.h"
#include "wrspec.intfb.h"
#include "prespfpos.intfb.h"
#include "stepo.intfb.h"
#include "stepo_oops.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

LJPRNT=(MYPROC==1 .and. LJPRNT)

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
  CALL WRSPEC
! And surface temperature
  IF (YSP_RRD%NUMFLDS > 0) THEN
    CALL SURF_STORE
  ENDIF

!        2.2 Pack input I/O data

  IF (LLPACKING_ACTIVE) THEN  
    CALL PRESPFPOS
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
    IF(PRESENT(YDSP)) THEN
      if(ljprnt) write(0,*) "JJJ PREDYNFPOS Call STEPO_OOPS: CDCONF=0AA000000"
      CALL STEPO_OOPS('0AA000000',YDSP)
    ELSE
      if(ljprnt) write(0,*) "JJJ PREDYNFPOS Call STEPO: CDCONF=0AA000000"
      CALL STEPO('0AA000000')
    ENDIF
    LVOR=LLVOR_SAVE 
  ENDIF

  IF (.NOT.(NSTOP > 0 .OR. LDFI)) THEN
    ! write(0,*) "JJJ PREDYNFPOS Deallocate SPA3",ASSOCIATED(SPA3)
    IF (ASSOCIATED(SPA3)) THEN
      DEALLOCATE(SPA3)
      NULLIFY (SPA3)
    ENDIF
    IF (ASSOCIATED(SPA2)) THEN
      DEALLOCATE(SPA2)
      NULLIFY (SPA2)
    ENDIF
    IF (LALLOPR) THEN
      WRITE(NULOUT,*) 'SPA3 DEALLOCATED'
      WRITE(NULOUT,*) 'SPA2 DEALLOCATED'
    ENDIF
  ENDIF
ENDIF

!*       4.    READ BACK MODEL DATE AFTER POST-PROCESSING
!              ------------------------------------------

IF (LLAFTER .AND. LLPACKING_ACTIVE) THEN

! Read back model spectral arrays
  CALL RDSPEC(LLKEEP)
! And surface temperature
  IF (YSP_RRD%NUMFLDS > 0) THEN
    CALL SURF_RESTORE
  ENDIF

ENDIF

CALL GSTATS(1776,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREDYNFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREDYNFPOS
