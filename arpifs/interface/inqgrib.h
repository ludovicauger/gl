      SUBROUTINE INQGRIB (CDFILE,KDATE,KTIME,KNROWS,KLONE,PLON0E,PLATE,
     &                    KNVARS,KFIELDS,KLEVTYP,KNLEVS,PA,PB)

!***  *INQGRIB*      - Return a description of a file of gridpoint GRIB
!                      data.

!     Purpose.
!     --------
!                      Return a description of a file of gridpoint GRIB
!                      data. Used for background errors.

!**   Interface .
!     ----------

!     CALL INQGRIB (CDFILE,KDATE,KTIME,KNROWS,KLONE,PLON0E,PLATE,
!    +              KNVARS,KFIELDS,KLEVTYP,KNLEVS,PA,PB)

!        Explicit arguments:
!        -------------------

!    Input:

!     *CDFILE* - Name of file containing GRIB data.

!    Outputs:

!      *KDATE*   - date of data (yyyymmdd)
!      *KTIME*   - time of data (hhmmss)
!      *KNROWS*  - numer of latitude rows
!      *KLONE*   - number of longitudes for each row of the grid
!      *PLON0E*  - 'zeroth' longitude (radians) of each row of the grid
!      *PLATE*   - latitude (radians) of each row of the grid
!      *KNVARS*  - number of variables (i.e. distinct GRIB field codes)
!      *KFIELDS* - GRIB field code of each variable.
!      *KLEVTYP* - type of level:
!                        100 = pressure levels
!                        109 = eta levels
!      *KNLEVS*  - number of levels for each variable
!      *PA, PB*  - pressure on level ilev for variable ivar is given by
!                  p = PA(ilev,ivar) + PS*PB(ilev,ivar) where ps is
!                  surface pressure

!      Note: KDATE,KTIME,KNROWS,KLONE,PLON0E,PLATE and KLEVTYP are
!            determined from the first GRIB field in the file, and are
!            assumed to be the same for all fields in the file.



!     Method.
!     -------
!      Call GRIBEX and then decypher the GRIB headers.

!     Externals.
!     ----------
!              GRIBEX   - Expand GRIB data (MARS utility routine).
!              GRPRS1   - | MARS utility routines to print information
!              GRPRS2   - | from GRIB code information blocks.
!              M01DAF   - NAG sorting routine

!     Reference.
!     ----------
!        ECMWF Research Department Documentation of the IFS.

!     Author.
!     -------
!     M. Fisher  *ECMWF*    Based on SUGRBFE (Bill Heckley), which was
!                           based in turn on CONAER (Jan Hasler).

!     Modifications.
!     --------------
!     Original: 96/04/96

!-----------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMCST   , ONLY : RPI      ,R
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMDYN   , ONLY : SIPR
      USE YOMCT0   , ONLY : LALLOPR  ,NPRINTLEV
      USE YOMGRB   , ONLY : NGRBTBT

      IMPLICIT LOGICAL(L)

      CHARACTER (*),           INTENT(IN)  :: CDFILE
      INTEGER,                 INTENT(OUT) :: KDATE,KTIME,KNROWS,
     &                                        KNVARS,KLEVTYP
      INTEGER, DIMENSION(:),   INTENT(OUT) :: KLONE,KFIELDS,KNLEVS
      REAL,    DIMENSION(:),   INTENT(OUT) :: PLATE,PLON0E
      REAL,    DIMENSION(:,:), INTENT(OUT) :: PA,PB
      END SUBROUTINE INQGRIB
