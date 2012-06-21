SUBROUTINE SUEMETRIC(KSMAX,PMET,PMETDER,PMETKE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPECG
USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM  ,NESM0    ,NPME

#ifdef DOC

!**** *SUEMETRIC* - Compute metric for spectral norms computation - Aladin.

!     Purpose.
!     --------
!        To compute the metric used for spectral norms computation,
!        and to initialise the zonal truncation. - ALADIN.

!**   Interface.
!     ----------
!        *CALL* *SUEMETRIC(KINDPP)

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
!        Original : 99-02-08 from SPNORMSM
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(OUT) :: KSMAX
REAL_B,    INTENT(OUT) :: PMET(NSPECG)
REAL_B,    INTENT(OUT) :: PMETDER(NSPECG), PMETKE(NSPECG)

INTEGER_M :: ISMMAX(0:NSMAX),ISNMAX(0:NMSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, ISPE, JM, JN


!     ------------------------------------------------------------------

!*       1.    ZONAL TRUNCATION
!              ----------------

KSMAX=NMSMAX

!*       2.    METRIC
!              ------

CALL ELLIPS(NSMAX,NMSMAX,ISNMAX,ISMMAX)
DO JM=0,NMSMAX
  IN = ISNMAX(JM)
  DO JN=0,IN
    ISPE=NPME(JM)+JN
    PMET   (ISPE)=_ONE_
    PMETDER(ISPE)=-RLEPDIM(ISPE)
    PMETKE (ISPE)=-RLEPINM(ISPE)
  ENDDO
ENDDO

RETURN
END SUBROUTINE SUEMETRIC
