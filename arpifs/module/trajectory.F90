MODULE TRAJECTORY

!     Purpose.
!     --------
!       Manage trajectory for TL and AD runs in a unified way.

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-08-04
!        Modified : 02-05-06 C. Fischer - ltrajsave=false when deallocate

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULOUT

USE TRAJ_UTILITY
USE TRAJ_MAIN
USE TRAJ_PHYSICS
USE TRAJ_SURFACE
USE TRAJ_SEMILAG

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC LTRAJSAVE, LTRAJGP, LTRAJHR, &
     & ALLOCATE_TRAJECTORY, DEALLOCATE_TRAJECTORY, &
     & READ_TRAJECTORY, &
     & STORE_TRAJ_MAIN, GET_TRAJ_SPEC, GET_TRAJ_GRID, &
     & STORE_TRAJ_SFC, GET_TRAJ_SFC, &
     & STORE_TRAJ_PHYS, GET_TRAJ_PHYS, &
     & STORE_TRAJ_SLAG, GET_TRAJ_SLAG, &
     & NGP5, MTRAJSFC, TSTEP_TRAJ, NSMAX_TRAJ, NTRAJ_CST

CONTAINS

!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJECTORY

! Initialize controls for the trajectory
! --------------------------------------

CALL INIT_TRAJECTORY

! Allocate trajectory
! -------------------

CALL ALLOCATE_TRAJ_MAIN
CALL ALLOCATE_TRAJ_SFC
CALL ALLOCATE_TRAJ_PHYS
CALL ALLOCATE_TRAJ_SLAG

LTRAJSAVE = .TRUE.

! Initialize GRIB parameters
! --------------------------
IF (ltrajhr) CALL INIT_GRIB_TRAJ

RETURN
END SUBROUTINE ALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJECTORY

CALL DEALLOCATE_TRAJ_MAIN
CALL DEALLOCATE_TRAJ_SFC
CALL DEALLOCATE_TRAJ_PHYS
CALL DEALLOCATE_TRAJ_SLAG

LTRAJSAVE = .FALSE.

RETURN
END SUBROUTINE DEALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJECTORY

USE YOPHNC, ONLY : LETRAJP
USE YOMCT0, ONLY : LSLAG
IMPLICIT NONE

CALL read_traj_main
CALL read_traj_sfc
IF (letrajp) CALL read_traj_phys
IF (lslag) CALL read_traj_slag

END SUBROUTINE READ_TRAJECTORY

!-----------------------------------------------------------------------

END MODULE TRAJECTORY
