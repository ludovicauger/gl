SUBROUTINE CNMI(LDRESET)

!**** *CNMI*  - CONTROL NORMAL MODE INITIALIZATION

!     Purpose.
!     --------

!        To control the normal mode initialization.

!**   Interface.
!     ----------
!        *CALL* *CNMI

!        Explicit arguments :
!        --------------------
!        LDRESET   : T/F do/cancel resetting of some keys      (optional input)
!                    if F, CNMI = the former CMAC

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
!      Bill Heckley  *ECMWF*
!      Original : 90-04-11

!     Modifications.
!     --------------
!      M.Hamrud   : 03-02-02 Remove diabatic initialization
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28 Cleaning
!      K.Yessad   : Sep 2010 : in-line CMAC.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : LSTDNMI  ,LNMI     ,LNLNMI
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE
LOGICAL,OPTIONAL,INTENT(IN) :: LDRESET

!     ------------------------------------------------------------------

LOGICAL :: LLRESET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "nnmi2.intfb.h"
#include "nnmi3.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNMI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    SET SWITCHES FOR INITIALIZATION.
!              --------------------------------

IF (PRESENT(LDRESET)) THEN
  LLRESET=LDRESET
ELSE
  LLRESET=.TRUE.
ENDIF

IF (LLRESET) LINITER = .TRUE.

!     ------------------------------------------------------------------

!*       2.    LINEAR NORMAL MODE INITIALIZATION.
!              ----------------------------------

IF (LNMI) THEN
  IF (NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN  
    ! option 1 of NNMI2 : linear initialisation (MOPRJ with KMO=1)
    CALL NNMI2(1)
  ELSE
    WRITE (NULOUT,*) 'LNMI == .TRUE. IS INCOMPATIBLE WITH NCONF'
    CALL ABOR1('CNMI 2: ABOR1 CALLED')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    NON-LINEAR NORMAL MODE INITIALIZATION.
!              --------------------------------------

IF (LNLNMI) THEN
  IF (NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN
    ! option 2 of NNMI2 : NITNMI iterations of 2D NMI sheme
    CALL NNMI2(2)
  ELSEIF (NCONF == 1.OR.NCONF == 131.OR.NCONF == 302 &
    & .OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801) THEN
    ! NNMI3 : NITNMI iterations of 3D NMI sheme
    CALL NNMI3
  ELSE
    WRITE (NULOUT,*) 'LNLNMI == .TRUE. INCOMPATIBLE WITH NCONF'
    CALL ABOR1('CNMI 3: ABOR1 CALLED')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    RESET MODEL SWITCHES TO ORIGINAL SETTINGS.
!              ------------------------------------------

IF (LLRESET) THEN
  LINITER = .FALSE.
  LSTDNMI = .FALSE.
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CNMI',1,ZHOOK_HANDLE)
END SUBROUTINE CNMI
