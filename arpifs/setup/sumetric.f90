SUBROUTINE SUMETRIC(KSMAX,PMET,PMETDER,PMETKE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX
USE YOMLAP   , ONLY : RLAPDI   ,RLAPIN

#ifdef DOC

!**** *SUMETRIC* - Compute metric for spectral norms computation.

!     Purpose.
!     --------
!        To compute the metric used for spectral norms computation, 
!        and to initialise the zonal truncation.

!**   Interface.
!     ----------
!        *CALL* *SUMETRIC(KINDPP)

!        Explicit arguments :
!        --------------------
!          KSMAX   : zonal truncation
!          PMET    : metric for basic fields
!          PMETDER : metric for derivatives
!          PMETKE  : metric for kinetic energy


!        Implicit arguments :  See modules above
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------
!        Original : 99-02-08 from SPNORM
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(OUT) :: KSMAX
REAL_B,    INTENT(OUT) :: PMET(0:NSMAX)
REAL_B,    INTENT(OUT) :: PMETDER(0:NSMAX), PMETKE(0:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JM


!     ------------------------------------------------------------------

!*       1.    ZONAL TRUNCATION
!              ----------------

KSMAX=NSMAX

!*       2.    METRIC
!              ------

DO JM=0,NSMAX
  PMET   (JM) = _ONE_
  PMETDER(JM) = -RLAPDI(JM)
  PMETKE (JM) = -RLAPIN(JM)
ENDDO

RETURN
END SUBROUTINE SUMETRIC
