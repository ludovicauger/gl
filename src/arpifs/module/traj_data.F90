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
!        Y.Tremolet: 14-01-04 Rename a few things and add comments
!        Y.Tremolet    18-Mar-2004 Add lprttraj option for diagnostics
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE grib_header_def
USE SPECTRAL_FIELDS

IMPLICIT NONE
SAVE
PUBLIC

LOGICAL :: LTRAJHR              ! Use interpolated trajectory
LOGICAL :: LTRAJHR_ALTI         ! Use interpolated trajectory (upper air flds)
LOGICAL :: LTRAJHR_SURF         ! Use interpolated trajectory (surface flds)
LOGICAL :: LTRAJGP              ! Store trajectory in grid-point space
LOGICAL :: LTRAJSAVE = .false.  ! Saving trajectory
LOGICAL :: LTRAJSLAG = .false.  ! Semi-Lagrangian trajectory is used
LOGICAL :: LTRAJPHYS = .false.  ! Physics trajectory is used
LOGICAL :: LTRAJCST  = .false.  ! Constants in trajectory (needs tidying-up)
LOGICAL :: LTRAJALLOC= .false.  ! Trajectory storage is allocated
LOGICAL :: LPRTTRAJ  = .false.  ! Prints more info from trajectory routines
LOGICAL :: LTRAJRESET= .false.  ! Recomputing and changing trajectory

REAL(KIND=JPRB) :: TSTEP_TRAJ       ! Time interval between saved trajectory steps
INTEGER(KIND=JPIM) :: NSMAX_TRAJ    ! Spectral truncation for trajectory
INTEGER(KIND=JPIM) :: NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, &
                    & NSMAX_BACKGR03 ! Spectral truncation for background state for the various inner loops
LOGICAL :: LREADGPTRAJ           ! Write/read main trajectory in grid-point space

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
TYPE(SPECTRAL_FIELD), ALLOCATABLE :: BCKG_SPEC(:) 
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_SRFC(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_CST(:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_SLAG(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_PHYS(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_ZERO(:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GMV(:,:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GMVS(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GFL(:,:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: BCKG_GMV(:,:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: BCKG_GMVS(:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: BCKG_GFL(:,:,:,:)
TYPE(SPECTRAL_FIELD) :: TRAJ_SPEC_TMP0

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: MTRAJSFC(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MTRAJCST(:)

TYPE(GRIB_HEADER) :: traj_grib
TYPE(GRIB_HEADER) :: main_grib
TYPE(GRIB_HEADER), ALLOCATABLE  :: backgr_grib(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_surf_traj(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_slag_traj(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_phys_traj(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_main3_traj(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: mtype_main2_traj(:)

!-----------------------------------------------------------------------

END MODULE TRAJ_DATA
