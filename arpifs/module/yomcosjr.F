      MODULE YOMCOSJR

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Cost function management for a reference (for data assimilation)

! FALTSEL  :  1 IF VALUE TO BE CONSIDERED FOR THE MINIMIZATION
!                    0 IF NOT
! FSURSEL  :  AS FALTSEL

! - Cost function splitted by wave number.

! FSPALT(.,.,JM)  :  VALUE OF THE COST-FUNCTION (BY LOCAL WAVE NUMBER)
! FSPSUR(.,JM)    :  AS FSPALT BUT FOR SURFACE FIELDS

!     REAL FALTSEL(NFLEVG,NF3D)
!     REAL FSURSEL(NFD2D)

!     REAL FSPALT(NFLEVL,NF3D,NUMP)
!     REAL FSPSUR(NFD2D,NUMP)

      REAL,ALLOCATABLE:: FALTSEL(:,:) 
      REAL,ALLOCATABLE:: FSURSEL(:) 

      REAL,ALLOCATABLE:: FSPALT(:,:,:) 
      REAL,ALLOCATABLE:: FSPSUR(:,:) 





!     ------------------------------------------------------------------
      END MODULE YOMCOSJR
