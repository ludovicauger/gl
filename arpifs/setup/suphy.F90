SUBROUTINE SUPHY(KULOUT)

USE YOMCT0   , ONLY : NCONF

!**** *SUPHY*   - Calls physic specific set-up routines

!     Purpose.
!     --------
!           Calls set-up routines specific to the different physics
!           packages that can be used in the IFS/ARPEGE model

!**   Interface.
!     ----------
!        *CALL* *SUPHY(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY, YOEPHY

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     SUPHEC
!     SUPHMF
!     SUPHYFL

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        or

!        Documentation ARPEGE (depending on which physics will be used)

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*
!        J.-F. Geleyn for the ARPEGE rewriting.

!     Modifications.
!     --------------
!        Original : 87-10-15
!        ARPEGE extension 90-9-1
!        ARPEGE modification 90-11-24
!        Modified by M. Deque 91-02-28 (key for Ozone)
!        Modified by M. Deque 91-03-18 (key for Negative humidity)
!        Modified by M. Deque 91-04-01 (keys for cloudiness and wavedrag)
!        Modified by J.-F. Geleyn 91-06-15 (call to SUPHMF and SUPHEC)
!        Modified by J.-J. Morcrette 91-11-12
!        Modified by K. YESSAD (MAY 2000): remove call to EC physics setup
!         in a 2D model because some dimensionings are inconsistent and
!         generate aborts, and because 2D models are purely adiabatic ones.
!     ------------------------------------------------------------------



#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT

!     LOCAL LOGICAL
LOGICAL :: LLSHW, LLVEQ, LLGRW, LL2D

!     ------------------------------------------------------------------

!*       0.    Set-up LL2D (2D model switch).
!              ------------------------------

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
 &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
 &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
 &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
 &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623
LL2D=LLSHW.OR.LLVEQ.OR.LLGRW

!     ------------------------------------------------------------------

!*       1.    Call initialization of specific physics' commons.
!              -------------------------------------------------


!*       1.1   Meteo-France Physics
!              --------------------


CALL SUPHMF(KULOUT)


!*       1.2   ECMWF Physics
!              -------------


IF (.NOT.LL2D) THEN
  CALL SUPHEC(KULOUT)
ENDIF

!     ------------------------------------------------------------------

!*       2.    Initialize physics' flags commons.
!              ----------------------------------

CALL SUPHYFL

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUPHY
