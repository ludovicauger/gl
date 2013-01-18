SUBROUTINE WRMLPP(CDCONF)

!**** *WRMLPP*  - writes out the model level fields of the model

!     Purpose.
!     --------
!     Write out the model level fields of the model

!**   Interface.
!     ----------
!        *CALL* *WRMLPP(...)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-02

!     Modifications.
!     --------------
!      R. El Khatib 02-03-19 lagged Fourier diffusion before writing out
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Dec 2003): cleaning of horizontal diffusion.
!      M.Hamrud      01-DEC-2003 CY28R1 Cleaning
!      H.Varella     15-Nov-2011 Including the option LAVCGL for GRIB OUTPUT
!      R. El Khatib : 01-Mar-2012 LFPOS => LECFPOS
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LGRBOP   ,LECFPOS
USE YOMVAR   , ONLY : LAVCGL

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "wrmlppa.intfb.h"
#include "wrmlppg.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    CALL APPROPRIATE OUTPUT ROUTINE
!              -------------------------------

!*       1.1   GRIB OUTPUT

IF((LGRBOP.AND.(.NOT.LECFPOS)).OR.LAVCGL) THEN
  CALL WRMLPPG
ENDIF

!*       1.2   ARPEGE FILE OUTPUT

IF((.NOT.LGRBOP).AND.(.NOT.LAVCGL)) THEN
  CALL WRMLPPA(CDCONF)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPP',1,ZHOOK_HANDLE)
END SUBROUTINE WRMLPP
