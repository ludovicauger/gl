MODULE YOM_PLL_RECF
  !     ------------------------------------------------------------------
  USE PARKIND1 , ONLY : JPIM, JPRB
  IMPLICIT NONE
  !     ------------------------------------------------------------------
  SAVE
  PRIVATE
  PUBLIC :: TYPE_DOMAIN_DECOMPOSITION,MPI3D,MPI2D,INORDER,INPASSES
  !* ------------------------------------------------------------
  !* Structure for LAM domain decomposition in lat/lon bands
  !* ------------------------------------------------------------
  TYPE TYPE_DOMAIN_DECOMPOSITION
     !* number/sizes of bands on each proc + index
     INTEGER(KIND=JPIM), ALLOCATABLE    :: NDLON_FS(:),NLENGLON(:)
     INTEGER(KIND=JPIM), ALLOCATABLE    :: NDLAT_FS(:),NLENGLAT(:)
     !* counts and displ of buffers for MPI_ALLTOALLV
     INTEGER(KIND=JPIM), ALLOCATABLE :: JSENDCOUNTS(:)
     INTEGER(KIND=JPIM), ALLOCATABLE :: JRECVCOUNTS(:)
     INTEGER(KIND=JPIM), ALLOCATABLE :: JSENDDISPL(:)
     INTEGER(KIND=JPIM), ALLOCATABLE :: JRECVDISPL(:)
  END TYPE TYPE_DOMAIN_DECOMPOSITION
  !* ------------------------------------------------------------
  !* Default structure
  !* ------------------------------------------------------------
  TYPE(TYPE_DOMAIN_DECOMPOSITION) :: MPI3D,MPI2D
  INTEGER(KIND=JPIM), PARAMETER :: INORDER=1
  INTEGER(KIND=JPIM), PARAMETER :: INPASSES=3
  !     ------------------------------------------------------------------
END MODULE YOM_PLL_RECF
