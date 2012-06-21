SUBROUTINE SUGEM


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF

#ifdef DOC

!**** *SUGEM*  - Initialize geometry parameters - first part
!                and Legendre polynomials

!     Purpose.
!     --------
!           Initialize geometry and Legendre polynomials

!**   Interface.
!     ----------
!        *CALL* *SUGEM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!              COMMON YOMCT0

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                   SULEG  -  initialize Legendre polynomials
!                   SUGEM1 -  Initialize geometry parameters - first part
!                   SULEG2 -  write Legendre polynomials on workfile or LFI file
!                   Called by SU0YOMB.
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad el Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-02-03
!    R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       1.    Initialize Legendre polynomials
!              -------------------------------

IF (NCONF /= 911.AND.NCONF /= 912) CALL SULEG

!     ------------------------------------------------------------------

!*       2.    Initialize geometry parameters - first part - b
!              -----------------------------------------------

CALL SUGEM1B

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGEM
