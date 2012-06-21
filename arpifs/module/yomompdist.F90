MODULE YOMOMPDIST


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------
!*    OpenMP distributed variables (per MPI process)
!
!     If LOMPGLOB is true then distributed arrays (per MPI process)
!     will be allocated higher in the call tree to minimise allocation 
!     overheads on distributed-shared memory systems
!
!     GPP         : Grid point array in scan2mdm
!     GTF         : Fourier array in ftinvh
!     GT1F        : Fourier array in ftdirh
!     SLBUF1      : Semi-Lagrangian buffer
!
!     LOMPDIST    : .T. distributed arrays (per mpi process) will be
!                 :     allocated higher in the call tree to minimise
!                 :     memory allocation overheads
!
REAL_B, ALLOCATABLE :: GPP(:,:,:)
REAL_B, ALLOCATABLE :: GT5(:,:,:)
REAL_B, ALLOCATABLE :: GT1(:,:,:)
REAL_B, ALLOCATABLE :: GTF(:,:)
REAL_B, ALLOCATABLE :: GT1F(:,:)
REAL_B, ALLOCATABLE :: SLBUF1(:,:)

LOGICAL LOMPDIST

!     ------------------------------------------------------------------
END MODULE YOMOMPDIST
