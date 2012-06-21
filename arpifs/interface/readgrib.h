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

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMDYN   , ONLY : SIPR
      USE YOMCT0   , ONLY : LALLOPR
      USE YOMGRB   , ONLY : NGRBTBT

      IMPLICIT LOGICAL(L)

      CHARACTER (*),           INTENT(IN)  :: CDFILE
      INTEGER,                 INTENT(IN)  :: KNVARS
      INTEGER, DIMENSION(:),   INTENT(IN)  :: KFIELDS,KNLEVS
      REAL, DIMENSION(:,:),    INTENT(IN)  :: PA,PB
      REAL, DIMENSION(:,:),    INTENT(OUT) :: PGRID
      END SUBROUTINE READGRIB
