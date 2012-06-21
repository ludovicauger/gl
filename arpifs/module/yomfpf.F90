MODULE YOMFPF

#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral filter

! NFMAX  : maximum truncation of the output subdomains

! LFPFIL : .TRUE. if "THX" filter for dilated fields is active
! RFPFIL : value of the filter for each zonal wavenumber and each subdomain
! RFPMAT : filtering matrixes

! LFPBEL : .TRUE. if "bell-shape" filter is active for other fields than
!           geopotential, temperature or medium sea level pressure
! RFPBEL : coefficient of the exponential function in the "bell-shape" filter
!          for other fields than geopotential, temperature or msl pressure

! LFPBEG : .TRUE. if "bell-shape" filter is active for geopotential
! RFPBEG : coefficient of the exponential function in the "bell-shape" filter
!          for geopotential

! LFPBET : .TRUE. if "bell-shape" filter is active for temperature
! RFPBET : coefficient of the exponential function in the "bell-shape" filter
!          for temperature

! LFPBEP : .TRUE. if "bell-shape" filter is active for msl pressure
! RFPBEP : coefficient of the exponential function in the "bell-shape" filter
!          for msl pressure

! LFPBEH : .TRUE. if "bell-shape" filter is active for relative moisture
! RFPBEH : coefficient of the exponential function in the "bell-shape" filter
!          for relative moisture

! LFPBED :  .TRUE. if "bell-shape" or "THX" filter is active for "derivatives"
! RFPBED : coefficient of the exponential function in the "bell-shape" or "THX" filter
!          for "derivatives"

! LFPBE  : .TRUE. if any of LFPBEx

INTEGER_M :: NFMAX(JPOSDOM)
REAL_B,ALLOCATABLE:: RFPFIL(:,:)
REAL_B,ALLOCATABLE:: RFPMAT(:,:)

REAL_B :: RFPBEL
REAL_B :: RFPBEG
REAL_B :: RFPBET
REAL_B :: RFPBEP
REAL_B :: RFPBEH
REAL_B :: RFPBED
LOGICAL LFPBEL
LOGICAL LFPBEG
LOGICAL LFPBET
LOGICAL LFPBEP
LOGICAL LFPBEH
LOGICAL LFPBED
LOGICAL LFPBE
LOGICAL LFPFIL

!     ------------------------------------------------------------------
END MODULE YOMFPF
