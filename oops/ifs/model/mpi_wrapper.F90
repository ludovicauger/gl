!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Interfaces to be called from C++ for MPI initialize/finalize

! ------------------------------------------------------------------------------

subroutine mpi_setup_c() bind(c,name='mpi_setup_f90')
use iso_c_binding
USE MPL_MODULE, ONLY  : MPLUSERCOMM, LMPLUSERCOMM
use ostats_mod, only : ostats
implicit none
include "mpif.h"

integer :: NP, ME, IER

call ostats(66,0,CC='mpi_setup_c')
CALL MPI_INIT(MPI_COMM_WORLD,IER)
CALL MPI_COMM_SIZE(MPI_COMM_WORLD,NP,IER)
CALL MPI_COMM_RANk(MPI_COMM_WORLD,ME,IER)
write(0,*) "MPI_SETUP_F90: me,np=",me,np
call ostats(66,1)

LMPLUSERCOMM = .TRUE.
MPLUSERCOMM = MPI_COMM_WORLD
write(0,*) "MPI_SETUP_F90: MPLUSERCOMM=",MPLUSERCOMM

end subroutine mpi_setup_c

! ------------------------------------------------------------------------------

subroutine mpi_finalize_c() bind(c,name='mpi_finalize_f90')
use iso_c_binding
use ostats_mod, only : ostats
implicit none
include "mpif.h"

integer :: IER
logical :: LL

call ostats(99,3)

CALL MPI_FINALIZED(LL,IER)
IF (.not.LL) THEN
  write(0,*) "MPI_FINALIZE_F90: Finalizing MPI"
  CALL MPI_FINALIZE(IER)
  write(0,*) "MPI_FINALIZE_F90: MPI Finalized"
ENDIF

end subroutine mpi_finalize_c

! ------------------------------------------------------------------------------
