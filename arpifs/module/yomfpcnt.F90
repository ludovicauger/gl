MODULE YOMFPCNT

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! High level control of post-processing management

! NFPCONF : configuration of the post-processing :
!           0 : vertical interpolation only (<CFPFMT='MODEL'>)
!           1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!           2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)

! LFPCNT ! control varying output variables according to time step
! LFPNAMELIST ! .TRUE. if concatenated pp namelist file exists.

! NFPFILMAX : maximum filter level (according to the configuration)
!             1 : spectral fit only
!             2 : gaussian filter in spectral space
!             3 : low-pass filter in spectral space

! NSFXPRE_CNT ! number of Surfex PREP fields to remember

TYPE TFPCNT

INTEGER(KIND=JPIM) :: NFPCONF

LOGICAL :: LFPCNT
LOGICAL :: LFPNAMELIST

INTEGER(KIND=JPIM) :: NFPFILMAX

INTEGER(KIND=JPIM) :: NSFXPRE_CNT

END TYPE TFPCNT

!     ------------------------------------------------------------------
END MODULE YOMFPCNT

