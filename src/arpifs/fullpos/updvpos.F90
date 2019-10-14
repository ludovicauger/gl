SUBROUTINE UPDVPOS(YDRQDYN,KFPCONF,CDVER,CDHOR)

!**** *UPDVPOS*  - UPDATE COMMON YOMVPOS

!     PURPOSE.
!     --------
!        Update common YOMVPOS which contains control variables
!        for vertical post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *UPDVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!     KFPCONF : configuration of the post-processing :
!               0 : vertical interpolation only (<CFPFMT='MODEL'>)
!               1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!               2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)
!     CDVER : configuration for surface-independent 2D fields
!     CDHOR : configuration for surface-dependent 2D fields


!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-09 configuration for bi-dimensional fields revisited
!      R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 22-Aug-2012 cfpfmt=model replaced by nfpos
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 09-Aug-2013 Bugfix
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 03-Mar-2015 Bugfix for the cases when only 2D fields are requested
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOM4FPOS, ONLY : TRQFPDYN

IMPLICIT NONE

TYPE(TRQFPDYN),    INTENT(IN)  :: YDRQDYN
INTEGER(KIND=JPIM),INTENT(IN)  :: KFPCONF
CHARACTER(LEN=1)  ,INTENT(OUT)  :: CDVER
CHARACTER(LEN=1)  ,INTENT(OUT)  :: CDHOR


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    SELECT SCAN FOR SURFACE FIELDS
!              ------------------------------

IF (LHOOK) CALL DR_HOOK('UPDVPOS',0,ZHOOK_HANDLE)
ASSOCIATE(NFP3P=>YDRQDYN%YPR%NPXLEV, NFP3H=>YDRQDYN%YHO%NPXLEV, NFP3TH=>YDRQDYN%YTH%NPXLEV, &
 & NFP3PV=>YDRQDYN%YPV%NPXLEV, NFP3S=>YDRQDYN%YES%NPXLEV, NFP3F=>YDRQDYN%YFL%NPXLEV, &
 & NFP3I=>YDRQDYN%YIT%NPXLEV)

! The purpose of this piece of code is to attribute the 2D fields to a 3D pp step in
! order to save computational time ; otherwise we would need 2 supplementary pp
! steps : one for 2D surface-independent fields (like msl pressure) and one for the 2D
! surface-dependent fields (like surface pressure).
! The trick (yes it is tricky) is to "guess" if the pp request is for a change
! of geometry (then we prefer the pp on eta levels) or for backend
! post-processing (then we prefer the pp on pressure levels).
IF (KFPCONF /=1) THEN
  IF (NFP3S > 0) THEN
    CDVER='S'
  ELSEIF(NFP3H > 0) THEN
    CDVER='H'
  ELSEIF(NFP3F > 0) THEN
    CDVER='F'
  ELSEIF (NFP3P > 0 .OR. (NFP3TH == 0 .AND. NFP3PV == 0 .AND. NFP3I == 0)) THEN
    CDVER='B'
  ELSEIF(NFP3TH > 0) THEN
    CDVER='T'
  ELSEIF(NFP3PV > 0) THEN
    CDVER='V'
  ELSEIF(NFP3I > 0) THEN
    CDVER='K'
  ELSE ! no upper air pp => arbitrary scan type
    CDVER='S'
  ENDIF
  CDHOR=CDVER
ELSE
  IF (NFP3P > 0 .OR. (NFP3TH == 0 .AND. NFP3PV == 0 .AND. NFP3I == 0) ) THEN
    CDVER='B'
  ELSEIF(NFP3TH > 0) THEN
    CDVER='T'
  ELSEIF(NFP3PV > 0) THEN
    CDVER='V'
  ELSEIF(NFP3I > 0) THEN
    CDVER='K'
  ELSEIF(NFP3H > 0) THEN
    CDVER='H'
  ELSEIF (NFP3S > 0) THEN
    CDVER='S'
  ELSEIF (NFP3F > 0) THEN
    CDVER='F'
  ELSE ! no upper air pp => arbitrary scan type
    CDVER='B'
  ENDIF
  IF(NFP3H > 0) THEN
    CDHOR='H'
  ELSEIF (NFP3S > 0) THEN
    CDHOR='S'
  ELSEIF (NFP3F > 0) THEN
    CDHOR='F'
  ELSEIF(NFP3I > 0) THEN
    CDHOR='K'
  ELSE ! no upper air pp => arbitrary scan type
    CDHOR='H'
  ENDIF
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPDVPOS',1,ZHOOK_HANDLE)
END SUBROUTINE UPDVPOS
