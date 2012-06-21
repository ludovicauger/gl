      MODULE PTRFPB2

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Auxilary 'surface' grid point fields used for horizontal post-processing

!     NFPVT0 : Number of Auxilary 'surface' grid point fields
!     MATS0  : Pointer for output surface temperature
!     MATSI  : Pointer for interpolated surface temperature
!     MAHS0  : Pointer for output surface relative moisture
!     MASDO  : Pointer for Standart deviation of orography (times g)
!     MADOU  : Pointer for zonal component of topography pricipal axis
!     MADOV  : Pointer for meridian component of topography pricipal axis
!     MADOV  : Pointer for Anisotropy coefficient of topography

      INTEGER NFPVT0 



      INTEGER MATS0 
      INTEGER MAHS0 
      INTEGER MATSI 
      INTEGER MASDO 
      INTEGER MADOU 
      INTEGER MADOV 
      INTEGER MAACT 

!     ------------------------------------------------------------------
      END MODULE PTRFPB2
