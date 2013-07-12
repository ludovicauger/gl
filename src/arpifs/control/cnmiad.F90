SUBROUTINE CNMIAD

!**** *CNMIAD*  - CONTROL NORMAL MODE INITIALIZATION - ADJOINT

!     Purpose.
!     --------

!        To control the normal mode initialization- Adjoint.

!**   Interface.
!     ----------
!        *CALL* *CNMIAD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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
!      Florence Rabier *METEO FRANCE*
!      Original : 91-09-09

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      K.Yessad   : Sep 2010 : in-line CMACAD.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : LNMI     ,LNLNMI
USE YOMLUN   , ONLY : NULOUT
USE YOMCT1   , ONLY : N1SDI

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "nnmi2ad.intfb.h"
#include "nnmi3ad.intfb.h"
#include "spnorm.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNMIAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    SET SWITCHES FOR INITIALIZATION.
!              --------------------------------

LINITER = .TRUE.

!     ------------------------------------------------------------------

!*       3.    NON-LINEAR NORMAL MODE INITIALIZATION.
!              --------------------------------------

IF (LNLNMI) THEN

  IF (NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN
    CALL NNMI2AD(2)
  ELSEIF (NCONF == 1.OR.NCONF == 131.OR.NCONF == 302 &
    & .OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801) THEN
    CALL NNMI3AD
  ELSE
    WRITE (NULOUT,*) 'LNLNMI == .TRUE. INCOMPATIBLE WITH NCONF'
    CALL ABOR1('CNMIAD 3: ABOR1 CALLED')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    LINEAR NORMAL MODE INITIALIZATION.
!              ----------------------------------

IF (LNMI) THEN
  WRITE(UNIT=NULOUT,FMT='('' LINEAR NORMAL MODE INITIALISATION ADJOINT '')')
  IF (N1SDI == 1) CALL SPNORM(0)
  IF (NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN
    CALL NNMI2AD(1)
  ELSE
    WRITE (NULOUT,*) 'LNMI == .TRUE. IS INCOMPATIBLE WITH NCONF'
    CALL ABOR1('CNMIAD 2: ABOR1 CALLED')
  ENDIF
  IF (N1SDI == 1) CALL SPNORM(0)
ENDIF

!     ------------------------------------------------------------------

!*       4.    RESET MODEL SWITCHES TO ORIGINAL SETTINGS.
!              ------------------------------------------

LINITER = .FALSE.

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNMIAD',1,ZHOOK_HANDLE)
END SUBROUTINE CNMIAD
