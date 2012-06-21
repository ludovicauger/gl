MODULE TRAJ_DATA

!     Purpose.
!     --------
!       Variables to control trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2002-12-03

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM

USE grib_header_def
USE SPECTRAL_FIELDS

IMPLICIT NONE
SAVE
PUBLIC

LOGICAL :: LTRAJHR
LOGICAL :: LTRAJGP
LOGICAL :: LTRAJSAVE = .false.
LOGICAL :: LTRAJSAVE_SLAG = .false.
LOGICAL :: LTRAJSAVE_PHYS = .false.
LOGICAL :: LTRAJSAVE_CST  = .false.
LOGICAL :: LTRAJALLOC = .false.

REAL(KIND=JPRB) :: TSTEP_TRAJ
INTEGER(KIND=JPIM) :: NSMAX_TRAJ

INTEGER(KIND=JPIM) :: NSPTRAJ, NGPTRAJ, NTRAJP, NGP5, NTRAJ_CST
INTEGER(KIND=JPIM) :: NSTEPTRAJ, NSTEPTRAJ_SPEC, MSTART
INTEGER(KIND=JPIM) :: NTRAJSL3D, NTRAJSL2D, NTRAJSL
INTEGER(KIND=JPIM), ALLOCATABLE :: MSTEPTRAJW(:), MSTEPTRAJR(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MIOTRAJMAIN(:)
INTEGER(KIND=JPIM), PARAMETER :: MKINDTRAJ = JPRM

! For no packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRB
! For packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRM

REAL(KIND=JPRB), ALLOCATABLE :: TRAJ_BUF(:,:,:) ! Because GRIBEX cannot handle more
                                       ! than one type of REAL and thus cannot
                                       ! accept MKINDTRAJ arrays

!-----------------------------------------------------------------------
! These arrays contain the actual trajectory

TYPE(SPECTRAL_FIELD), ALLOCATABLE :: TRAJ_SPEC(:)
TYPE(SPECTRAL_FIELD) :: TRAJ_SPEC_TMP0
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_SRFC(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_CST(:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_SLAG(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_PHYS(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GMV(:,:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GMVS(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GFL(:,:,:,:,:)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: MTRAJSFC(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MTRAJCST(:)

TYPE(GRIB_HEADER) :: traj_grib
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_surf_traj(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_slag_traj(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_phys_traj(:)

LOGICAL :: LTRAJCUBIC = .false.

!-----------------------------------------------------------------------

END MODULE TRAJ_DATA
