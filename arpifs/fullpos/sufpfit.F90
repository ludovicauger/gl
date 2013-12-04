SUBROUTINE SUFPFIT(CDCONF,KFIT,KSFPPLEV)

!**** *SUFPFIT*  - Setup spectral behavior for a given post-processing step

!     PURPOSE.
!     --------
!        For a given post-processing step : define whether fit is active or not,
!        etc

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPFIT*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work (input)
!        KFIT   : spectral fit indicator (output) :
!                 0 = no spectral fit
!                 1 = spectral fit in input geometry
!                 2 = spectral fit in output geometry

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
!      ORIGINAL : 28-Aug-2012

!     MODIFICATIONS.
!     --------------
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!     ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFITP    ,NFITT    ,NFITV    ,NFITI    ,NFITH    ,NFITS &
 & ,NFITF
USE YOMFPF   , ONLY : NSPFILP  ,NSPFILT  ,NSPFILV  ,NSPFILI  ,NSPFILH  ,NSPFILS &
 & ,NSPFILF

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)   :: CDCONF
INTEGER(KIND=JPIM),INTENT(OUT)  :: KFIT
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)  :: KSFPPLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPFIT',0,ZHOOK_HANDLE)

SELECT CASE (CDCONF)
CASE ('B')
! Pressure levels
  KFIT=NFITP
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILP
CASE ('T')
! Isentropic levels
  KFIT=NFITT
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILT
CASE ('V')
! Iso-PV levels
  KFIT=NFITV
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILV
CASE ('K','D')
! Isothermic levels
  KFIT=NFITI
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILI
CASE ('F','L')
! Flight levels
  KFIT=NFITF
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILF
CASE ('H','Z')
! height levels
  KFIT=NFITH
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILH
CASE ('S','E')
! Eta levels
  KFIT=NFITS
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=NSPFILS
CASE DEFAULT
  KFIT=0
  IF(PRESENT(KSFPPLEV)) KSFPPLEV=0
END SELECT

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPFIT',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPFIT
