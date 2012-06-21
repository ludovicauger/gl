SUBROUTINE READGRIB (CDFILE,KNVARS,KFIELDS,KNLEVS,PA,PB,PGRID)

!***  *READGRIB*     - Read and decode GRIB format Forecast error file
!                      as produced by the OI analysis.

!     Purpose.
!     --------
!        The first-guess forecast error file from the OI has been
!        archived by MARS in GRIB format. This has to be read and decoded
!        for use within the IFS.

!**   Interface .
!     ----------

!        CALL READGRIB (CDFILE,KFIELDS,KNLEVS,PA,PB,PGRID)

!        Explicit arguments:
!        -------------------

!    Inputs:

!     *CDFILE*  - Name of file to be read.
!     *KNVARS*  - Number of variables (field codes) to be read.
!     *KFIELDS* - List of field codes to be read.
!     *KNLEVS*  - Number of levels to be read.
!     *PA, PB*  - Parameters defining levels to be read.

!    Output:

!     *PGRID* - Gridpoint data

!        Implicit arguments:
!        -------------------

!     Method.
!     -------

!     Externals.
!     ----------
!              GRIBEX   - Expand GRIB data (MARS utility routine).

!     Reference.
!     ----------
!        ECMWF Research Department Documentation of the IFS.

!     Author.
!     -------
!        Mike Fisher ECMWF

!     Modifications.
!     --------------
!     Original: 16:04:96

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : VBH      ,VAH
USE YOMDYN   , ONLY : SIPR
USE YOMCT0   , ONLY : LALLOPR
USE YOMGRB   , ONLY : NGRBTBT
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE


CHARACTER (*),           INTENT(IN)  :: CDFILE
INTEGER_M,                 INTENT(IN)  :: KNVARS
INTEGER_M, DIMENSION(:),   INTENT(IN)  :: KFIELDS,KNLEVS
REAL_B, DIMENSION(:,:),    INTENT(IN)  :: PA,PB
REAL_B, DIMENSION(:,:),    INTENT(INOUT) :: PGRID



END SUBROUTINE READGRIB
