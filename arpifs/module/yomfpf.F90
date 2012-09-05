MODULE YOMFPF

USE PARKIND1, ONLY : JPIM, JPRB
USE PARFPOS,  ONLY : JPOSDOM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral filter

! NFMAX    : maximum truncation of the output subdomains.
!            If negative : means no filter at all.
! NFPCMAX  : maximum truncation in the homogenous resolution of the input model

! LFPFIL   : .TRUE. if the filter for dilated fields is active (arpege only) for
!            the corresponding (sub)domain
! RFPEXPC  : list of the spectrum coefficients to use in the exponent for the
!            gaussian filter
! RFPFIL   : value of the filter for each zonal wavenumber and each subdomain

! LFPBED   : .TRUE. to use the "THX" filter on the homogenous resolution
!            space (arpege only); otherwise the gaussian filter is used.
! RFPBED   : coefficient of the exponential function in the "THX" filter.
! RFPLTF   : coefficient of the exponential function in the gaussian filter
!            Also used for the current exponential function in aladin when fields
!            are post-processed on a surface to be filtered.
! RFPSEL   : controls the selectivity of the THX filter; always > 0.
!            increasing (resp. decreasing) RFPSEL: less (resp. more) selective THX filter.
! LFPMAT   : .TRUE. if filtering matrix in the homogenous resolution space must be computed
! RFPMAT   : Filtering matrix in the homogenous resolution space (ARPEGE only)

! LFPWRFIL : Write out filtering matrixes on files
! LFPRDFIL : Read filtering matrixes from files
! NFPGLFI  : granularity factor for LFI filtering matrixes
! LNEWFPUF : activates new filtering designed for stretched global geometry,
!            which do not use external matrices.
! LSTRFPF  : says that the departure geometry is a stretched global one.
! NEXPMFPSF: exponent to use for mapping factor if LNEWFPUF=T

! NSPFIL*  : kind of generic spectral filter on post-processing levels
!          =1 : no filter
!          =2 : classic (gaussian filter)
!          =3 : for stretched geometry (applied one the spectrum of homogenous resolution
! NSPFILP  : P levels
! NSPFILT  : THETA levels
! NSPFILV  : PV levels
! NSPFILI  : T levels
! NSPFILH  : height levels
! NSPFILS  : eta levels

LOGICAL :: LFPBED
LOGICAL :: LFPMAT
LOGICAL :: LFPWRFIL
LOGICAL :: LFPRDFIL
LOGICAL, ALLOCATABLE :: LFPFIL(:)
LOGICAL :: LNEWFPUF
LOGICAL :: LSTRFPF

INTEGER(KIND=JPIM) :: NFPGLFI
INTEGER(KIND=JPIM) :: NFPCMAX
INTEGER(KIND=JPIM) :: NFMAX(JPOSDOM)

INTEGER(KIND=JPIM) :: NSPFILP
INTEGER(KIND=JPIM) :: NSPFILT
INTEGER(KIND=JPIM) :: NSPFILV
INTEGER(KIND=JPIM) :: NSPFILI
INTEGER(KIND=JPIM) :: NSPFILH
INTEGER(KIND=JPIM) :: NSPFILS

INTEGER(KIND=JPIM) :: NEXPMFPSF(JPOSDOM)
REAL(KIND=JPRB) :: RFPLTF
REAL(KIND=JPRB) :: RFPBED
REAL(KIND=JPRB) :: RFPSEL(JPOSDOM)
REAL(KIND=JPRB), ALLOCATABLE :: RFPEXPC(:)
REAL(KIND=JPRB), ALLOCATABLE :: RFPFIL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RFPMAT(:,:)

!     ------------------------------------------------------------------
END MODULE YOMFPF
