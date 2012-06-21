      MODULE YOMCVA

      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!      YOMCVA


! IN THE FOLLOWING ARRAYS, IF THE VALUE IS 1, THE FIELD IS IN THE
! CONTROL VARIABLE, IF THERE IT IS 0 IT IS NOT.

! NVA3D (NS3D)       : 3-D FIELDS
! NVA2D (NS2D)       : 2-D FIELDS
! NVATRU             : TRUNCATION OF THE CONTROL VARIABLE
! NVAFIE             : SUM(NVA3D)*NFLEVG+NVA2D
! NVAFRE             : NUMBER OF DEGREES OF FREEDOM FOR 1 2-D FIELD
! NVADIM             : DIMENSION OF THE CONTROL VARIABLE

!CC
!CC -----------------------------------
!*    Arrays and parameters needed for the Kalman filter
!CC -----------------------------------
!CC     NOBPAC: max size of one observation pack
!CC
!CC     VKAH  : Observation operator matrix H for one pack
!CC     VKAR  : Obs error covariance matrix R within one pack
!CC     VKAZ  : Pack of observation values
!CC     VKWEI : Gain matrix=Innovation matrix=Weight matrix for analysis
!CC _________________________________________________________________

      INTEGER NVATRU 
      INTEGER NVAFIE 
      INTEGER NVAFRE 
      INTEGER NVADIM 
      INTEGER NOBPAC 

      INTEGER,ALLOCATABLE:: NVA3D(:) 
      INTEGER,ALLOCATABLE:: NVA2D(:) 

      TYPE (DISTRIBUTED_VECTOR) :: VAZX
      TYPE (DISTRIBUTED_VECTOR) :: VAZG
      REAL,ALLOCATABLE :: VBZX(:)
      REAL,ALLOCATABLE :: VBZG(:)

      REAL,ALLOCATABLE:: RCOVK(:,:) 

      REAL,ALLOCATABLE:: VKAH(:,:) 
      REAL,ALLOCATABLE:: VKAR(:,:) 
      REAL,ALLOCATABLE:: VKAZ(:) 
      REAL,ALLOCATABLE:: VKWEI(:,:) 

      TYPE (DISTRIBUTED_VECTOR) :: SCALP_DV
      TYPE (DISTRIBUTED_VECTOR) :: SCALPSQRT_DV
      REAL,ALLOCATABLE :: SCALP(:)
      REAL,ALLOCATABLE :: SCALPSQRT(:)

      TYPE (DISTRIBUTED_VECTOR) :: WORK_CVS




!     ------------------------------------------------------------------
      END MODULE YOMCVA
