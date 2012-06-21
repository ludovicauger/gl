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

#include "tsmbkind.h"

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

REAL_B :: TSTEP_TRAJ
INTEGER_M :: NSMAX_TRAJ

INTEGER_M :: NSPTRAJ, NGPTRAJ, NTRAJP, NGP5, NTRAJ_CST
INTEGER_M :: NSTEPTRAJ, NSTEPTRAJ_SPEC, MSTART
INTEGER_M :: NTRAJSL3D, NTRAJSL2D, NTRAJSL
INTEGER_M, ALLOCATABLE :: MSTEPTRAJW(:), MSTEPTRAJR(:)
INTEGER_M, ALLOCATABLE :: MIOTRAJMAIN(:)
INTEGER, PARAMETER :: MKINDTRAJ = JPRM

! For no packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRB
! For packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRM

REAL_B, ALLOCATABLE :: TRAJ_BUF(:,:,:) ! Because GRIBEX cannot handle more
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

INTEGER_M, ALLOCATABLE :: MTRAJSFC(:)
INTEGER_M, ALLOCATABLE :: MTRAJCST(:)

TYPE(GRIB_HEADER) :: traj_grib
INTEGER_M, ALLOCATABLE :: mtype_surf_traj(:)
INTEGER_M, ALLOCATABLE :: mtype_slag_traj(:)
INTEGER_M, ALLOCATABLE :: mtype_phys_traj(:)

LOGICAL :: LTRAJCUBIC = .false.

!-----------------------------------------------------------------------

END MODULE TRAJ_DATA
