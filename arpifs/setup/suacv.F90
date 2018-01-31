SUBROUTINE SUACV(KULOUT)

!**** *SUACV*   - Initialize constants and control for the augmented controkl variable

!     Purpose.
!     --------
!           Initialize YOMACV
!
!**   Interface.
!     ----------
!        *CALL* *SUACV(KULOUT)
!
!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output
!
!        Implicit arguments :
!        --------------------
!        COMMON YOMACV
!
!     Method.
!     -------
!        See documentation
!
!     Externals.
!     ----------
!
!     Called by SU0YOMA.
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Sebastien Massart ECMWF  2017-10-05

!     Modifications.
!     --------------
!     End Modifications
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMLUN  , ONLY : NULNAM
USE YOMGRIB , ONLY : NGRBQ, NGRBVO, NGRBD, NGRBT, NGRBLNSP, NGRBO3, NGRBALPHA
USE YOMACV  , ONLY : LJB_ACV, LTAPER_ACV_WEIGHT, LACV_FILTER_ALPHA, &
 & LACV_LOC_LAP_LNSP, LACV_LOC_LAP_VOD, NACV, NACV_FILTER_EXP, NACV_LOC_VSCALE, &
 & RTAPER_ACV_BOTTOM, RACV_FILTER_SCALE, RTAPER_ACV_TOP, RACVS, MGRBACV, MHYBRIDVAR


!     -----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)    :: KULOUT

INTEGER(KIND=JPIM) :: IACV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "namacv.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUACV',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

LJB_ACV = .FALSE. 
NACV = 1_JPIM
LTAPER_ACV_WEIGHT = .FALSE. 
RTAPER_ACV_BOTTOM = 25000._JPRB
RTAPER_ACV_TOP = 100._JPRB
LACV_FILTER_ALPHA = .FALSE. 
LACV_LOC_LAP_LNSP = .FALSE.
LACV_LOC_LAP_VOD = .FALSE.
NACV_FILTER_EXP = 4_JPIM
RACV_FILTER_SCALE = 1._JPRB
NACV_LOC_VSCALE = 0_JPIM
RACVS = 1._JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.

CALL POSNAM(NULNAM,'NAMACV')
READ(NULNAM,NAMACV)

!*       2.2   Additional settings

ALLOCATE(MGRBACV(NACV))
MGRBACV(:) = -99_JPIM
IF (LJB_ACV) THEN 
  MGRBACV(:) = (/ (NGRBALPHA + IACV - 1_JPIM, IACV = 1, NACV) /)
ENDIF

ALLOCATE(MHYBRIDVAR(6))
MHYBRIDVAR = (/NGRBLNSP,NGRBQ,NGRBT,NGRBD,NGRBVO,NGRBO3/)

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' LJB_ACV = '',L2)') LJB_ACV
WRITE(UNIT=KULOUT,FMT='('' NACV = '',I3)') NACV
WRITE(UNIT=KULOUT,FMT='('' LTAPER_ACV_WEIGHT = '',L2)') LTAPER_ACV_WEIGHT
WRITE(UNIT=KULOUT,FMT='('' RTAPER_ACV_BOTTOM = '',E10.4)') RTAPER_ACV_BOTTOM
WRITE(UNIT=KULOUT,FMT='('' RTAPER_ACV_TOP = '',E10.4)') RTAPER_ACV_TOP
WRITE(UNIT=KULOUT,FMT='('' LACV_FILTER_ALPHA = '',L2)') LACV_FILTER_ALPHA
WRITE(UNIT=KULOUT,FMT='('' LACV_LOC_LAP_LNSP = '',L2)') LACV_LOC_LAP_LNSP
WRITE(UNIT=KULOUT,FMT='('' LACV_LOC_LAP_VOD = '',L2)') LACV_LOC_LAP_VOD
WRITE(UNIT=KULOUT,FMT='('' RACV_FILTER_SCALE = '',E10.4)') RACV_FILTER_SCALE
WRITE(UNIT=KULOUT,FMT='('' NACV_FILTER_EXP = '',I3)') NACV_FILTER_EXP
WRITE(UNIT=KULOUT,FMT='('' NACV_LOC_VSCALE = '',I3)') NACV_LOC_VSCALE
WRITE(UNIT=KULOUT,FMT='('' RACVS = '',E10.4)') RACVS

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUACV',1,ZHOOK_HANDLE)

END SUBROUTINE SUACV
