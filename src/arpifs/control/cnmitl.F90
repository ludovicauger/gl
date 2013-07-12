SUBROUTINE CNMITL

!**** *CNMITL*  - CONTROL NORMAL MODE INITIALIZATION- Tangent linear.

!     Purpose.
!     --------

!        To control the normal mode initialization- Tangent linear.

!**   Interface.
!     ----------
!        *CALL* *CNMITL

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
!      F. Rabier    *Meteo France*
!      Original : 91-08-30

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      K.Yessad   : Sep 2010 : in-line CMACTL.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : LNMI     ,LNLNMI
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "nnmi2tl.intfb.h"
#include "nnmi3tl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNMITL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    SET SWITCHES FOR INITIALIZATION.
!              --------------------------------

LINITER = .TRUE.

!     ------------------------------------------------------------------

!*       2.    LINEAR NORMAL MODE INITIALIZATION.
!              ----------------------------------

IF (LNMI) THEN
  IF (NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN  
    ! option 1 of NNMI2 : linear initialisation (MOPRJ with KMO=1)
    CALL NNMI2TL(1)
  ELSE
    WRITE (NULOUT,*) 'LNMI == .TRUE. IS INCOMPATIBLE WITH NCONF'
    CALL ABOR1('CNMITL 2: ABOR1 CALLED')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    NON-LINEAR NORMAL MODE INITIALIZATION.
!              --------------------------------------

IF (LNLNMI) THEN
  IF (NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN
    ! option 2 of NNMI2 : NITNMI iterations of 2D NMI sheme
    CALL NNMI2TL(2)
  ELSEIF (NCONF == 1.OR.NCONF == 131.OR.NCONF == 302 &
    & .OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801) THEN
    CALL NNMI3TL
  ELSE
    WRITE (NULOUT,*) 'LNLNMI == .TRUE. INCOMPATIBLE WITH NCONF'
    CALL ABOR1('CNMITL 3: ABOR1 CALLED')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    RESET MODEL SWITCHES TO ORIGINAL SETTINGS.
!              ------------------------------------------

LINITER = .FALSE.

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNMITL',1,ZHOOK_HANDLE)
END SUBROUTINE CNMITL
