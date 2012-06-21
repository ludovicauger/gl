MODULE YOM_SSMI

!     1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     -----------------------------------------------------------------
!*    ** *YOM_PTR_SSMI* - POINTERS IN ONEDVAR OUTPUT ARRAYS
!     -----------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ANG_GP(:)

REAL(KIND=JPRB), ALLOCATABLE :: RAIN_1D_GP(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RAIN_2DLEV_GP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RAIN_2DCHAN_GP(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MID_GP(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MIT_GP(:)

END MODULE YOM_SSMI

