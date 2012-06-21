      MODULE YOMDIF

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

! CFIELD : name of field
! CXREF  : prefixe of field
! NNIVO  : level of field
! NRETGP : 1 if return in grid point space
! LEQUAL : .TRUE. to check that 2 fields are identical
! LWIND  : .TRUE. (default) if we replace Khi, Psi by the wind
! NNORM  : normalization of adjoint gridpoint fields :
!            1 : (default) canonical norm
!            2 : density on each surface of the model
!            3 : volumic density

      INTEGER, PARAMETER :: JPMAXFI=300 
      CHARACTER*16 CFIELD(JPMAXFI) 
      CHARACTER*8 CXREF(JPMAXFI) 
      INTEGER NNIVO(JPMAXFI) 
      INTEGER NRETGP 
      INTEGER NNORM 
      LOGICAL LEQUAL 
      LOGICAL LWIND 

!     ------------------------------------------------------------------
      END MODULE YOMDIF
