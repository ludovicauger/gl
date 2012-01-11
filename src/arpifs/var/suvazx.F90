SUBROUTINE SUVAZX

!**** *SUVAZX*  - Initialize the control variable

!     Purpose.
!     --------
!           Initialize the control variable (first step of the descent).

!**   Interface.
!     ----------
!        *CALL* *SUVAZX

!     Method.
!     -------
!        We need to set up :
!       * all the model fields to define the trajectory, 
!       * and YVAZX as initial control variable for the minimizer.

!        We can reconstruct the model fields from a YVAZX file, or the
!        other way around, or read both.

!        There is no longer a simple correspondence between YVAZX (which may 
!        contain more than model fields) and the model fields (which may
!        require surface fields, clouds, etc, that are not in the control
!        variable).

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*  87-10-15

!     Modifications.
!     --------------
!      M. Fisher  : 01-02-07 - Combine GETMINC and GETMINI
!      Y.Tremolet   02-08-06 - Use control_vectors.
!      P.Smolikova: 02-09-30 - Interface to SUSPEC for d4 in NH
!      M.Janiskova: 03-05    - call for sugridu when LENCLD2
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      Y.Tremolet    18-Mar-2004 Model error
!      G. Radnoti    08-Dec-2006 Model error, 4d-state-vector==> YVAZX%MODERR=0
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFD2D
USE YOMSP    , ONLY : SPA3     ,SPA2 ,SPA1
USE YOMCT0   , ONLY : NCONF    ,LSIMOB   ,LELAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMVAR   , ONLY : NUPTRA   ,LTOVSCV  ,LMODERR  ,LTSCV
USE YOMCVA   , ONLY : NVAPARAM, YVAZX, YVAZ0
USE YOMJG    , ONLY : JB_STRUCT ! LCTLFG
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPSP
USE YOMIOMI  , ONLY : LREADSP
USE YOMTVRAD , ONLY : TOVSCVX
USE YOMTS    , ONLY : TSCVX
USE CONTROL_VECTORS

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "getmini.intfb.h"
#include "suinif.intfb.h"

!      ----------------------------------------------------------------

!*       1.    Preinitializations.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUVAZX',0,ZHOOK_HANDLE)

! Spectral arrays are preset to zero.
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  SPA2(:,1:NFD2D)=0.0_JPRB
ELSE
  SPA2(:,:)=-99999._JPRB
ENDIF
SPA3(:,:,:)=0.0_JPRB
IF (LELAM) SPA1(:,:)=0.0_JPRB
IF (LTOVSCV) TOVSCVX(:,:)=0.0_JPRB
IF (LTSCV) TSCVX(:)=0.0_JPRB

! The control variable is preset to zero. (constant VARBC keeps YVAZX%PARAMS)
YVAZX=0.0_JPRB

!      ----------------------------------------------------------------
IF (.NOT.LECMWF .OR. (NCONF /= 131) ) THEN
! The non-analysed fields are read as in suinif, from ICMGGVAxxIMIN/IMIUA files.
! They usually contain the background, but they could be an analysis.
  WRITE(NULOUT,*) 'MODEL FIELDS ARE INITIALIZED BY SUVAZX'
  CALL SUINIF(1,LDRDGRIDSP=LNOEXTZ)
ENDIF

!*       2.    Setup of non-minimization jobs.

IF (NCONF /= 131) THEN

  WRITE(NULOUT,*) 'SUVAZX: call CHAVAR to fill YVAZX using spa3'
  CALL CHAVAR (YVAZX)

!      ----------------------------------------------------------------

ELSE
  IF (LSIMOB) CALL ABOR1('SUVAZX: LSIMOB no longer supported in conf 131.')

!*       4.    Setup of warm minimization jobs.

  IF (NUPTRA>0) THEN
    WRITE(NULOUT,*) 'SUVAZX: set up YVAZX from binary files'
    CALL GETMINI(YVAZX)
    IF (.NOT.LREADSP) THEN
      WRITE(NULOUT,*)'SUVAZX: set up spa3 from YVAZX using CHAVARIN'
      CALL CHAVARIN(YVAZX)
    ENDIF
  ENDIF

! Parameter increments initially set to zero unless constant VARBC is used

  IF (NVAPARAM>0) THEN
    CALL GSTATS(1936,0)
    YVAZX%PARAMS(:) = 0.0_JPRB
    WRITE(NULOUT,*) 'SUVAZX: Parameter section of cv set to zero'
    CALL GSTATS(1936,1)
  ENDIF

  YVAZ0=YVAZX
  IF (JB_STRUCT%CONFIG%LCTLFG) YVAZX=0.0_JPRB 
  IF (LMODERR) YVAZX%MODERR(:)=0.0_JPRB 
ENDIF

IF (LHOOK) CALL DR_HOOK('SUVAZX',1,ZHOOK_HANDLE)
END SUBROUTINE SUVAZX
