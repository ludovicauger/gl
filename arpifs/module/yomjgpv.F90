MODULE yomjgpv
#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! Extra definitions for PV Jb formulation



LOGICAL LBALPV   !   Use PV formulation if TRUE
LOGICAL LBALVOR   !   Only compute balanced (not total) vorticity if TRUE
REAL_B,ALLOCATABLE:: DMAT(:,:)   ! Coefficients for PV formulation
REAL_B,ALLOCATABLE:: QMAT(:,:)
REAL_B,ALLOCATABLE:: QUMAT(:,:)
REAL_B,ALLOCATABLE:: O3MAT(:,:)
REAL_B,ALLOCATABLE:: OUMAT(:,:)

      END
