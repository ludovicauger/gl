
!> Interfaces to be called from C++ for MPI initialize/finalize

! ------------------------------------------------------------------------------

subroutine mpi_init_c() bind(c,name='mpi_init_f90')
use iso_c_binding
use mpl_module
implicit none
call mpl_init()
end subroutine mpi_init_c

! ------------------------------------------------------------------------------

subroutine mpi_finalize_c() bind(c,name='mpi_finalize_f90')
use iso_c_binding
use mpl_module
use yommp0 , only : NOUTTYPE
USE IOSTREAM_MIX    , ONLY : CLOSE_IOSTREAM, Y_IOSTREAM_FDB, IOSTREAM_STATS
implicit none
!YT include "mpif.h"
!YT 
!YT integer :: IER
!YT logical :: LL
!YT 
!YT CALL MPI_FINALIZED(LL,IER)
!YT IF (.not.LL) THEN
!YT   write(0,*) "MPI_FINALIZE_F90: Finalizing MPI"
!YT   CALL MPI_FINALIZE(IER)
!YT   write(0,*) "MPI_FINALIZE_F90: MPI Finalized"
!YT ENDIF
!YT 
IF (NOUTTYPE==2) THEN
  CALL CLOSE_IOSTREAM(Y_IOSTREAM_FDB)
ENDIF
CALL IOSTREAM_STATS

call mpl_barrier(CDSTRING='mpi_finalize_c')
call mpl_end()
end subroutine mpi_finalize_c

! ------------------------------------------------------------------------------
