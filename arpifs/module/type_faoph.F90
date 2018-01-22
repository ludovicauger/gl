MODULE TYPE_FAOPH

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!========== HANDLING OF OUTPUT FIELDS IN FA FILES  ======

! CFPCA : names of output FA frames
! NHEADMAX : maximum size of the header of a record
! NGPSIZPK : size of a gridpoint field in FA file
! NSPSIZPK : size of a spectral field in FA file
! NVGRIB   : level of GRIB coding
!             0 : no packing at all
!             1 : standard GRIB-0 encoding
!             2 : modified GRIB-0 encoding
!             3 : standard GRIB-1 encoding
!             4 : hollow fields GRIB-1 encoding
!           181 : GRIB-2 encoding

TYPE TFAOPH

CHARACTER(LEN=16)  :: CFPCA
INTEGER(KIND=JPIM) :: NHEADMAX
INTEGER(KIND=JPIM) :: NGPSIZPK
INTEGER(KIND=JPIM) :: NSPSIZPK
INTEGER(KIND=JPIM) :: NVGRIB

END TYPE TFAOPH

!     ------------------------------------------------------------------
END MODULE TYPE_FAOPH
