MODULE YOMFPF

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral filter

! NFMAX  : maximum truncation of the output subdomains.
!          If negative : means no filter at all.

! LFPFIL : .TRUE. if the filter for dilated fields is active (arpege only) for
!          the corresponding (sub)domain
! RFPFIL : value of the filter for each zonal wavenumber and each subdomain
! RFPMAT : filtering matrixes

! LFPBED :  .TRUE. to use the old "THX" filter on the homogenous resolution
!           space (arpege only) ; else the new 
!           gaussian filter is used.
! RFPBED : coefficient of the exponential function in the old "THX" filter.
! RFPLTF : coefficient of the exponential function in the new gaussian filter
!          Also used for the current exponential function in aladin when fields
!          are post-processed on a surface to be filtered.
! RFPFIL : Filtering function per wave number in the homogenous resolution 
!          spectrum
! LFPMAT : .TRUE. if filtering matrix in the homogenous resolution space must be computed
! RFPMAT : Filtering matrix in the homogenous resolution space

LOGICAL :: LFPBED
LOGICAL :: LFPMAT
LOGICAL, ALLOCATABLE :: LFPFIL(:)

INTEGER(KIND=JPIM) :: NFMAX(JPOSDOM)

REAL(KIND=JPRB) :: RFPLTF
REAL(KIND=JPRB) :: RFPBED
REAL(KIND=JPRB), ALLOCATABLE :: RFPFIL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RFPMAT(:,:)

!     ------------------------------------------------------------------
END MODULE YOMFPF
