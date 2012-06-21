MODULE yomwt

#include "tsmbkind.h"

USE parconst


IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

character(len=80) CWTLABEL   ! Name of the weighting applied (just a name)
INTEGER_M :: NWTMETHOD            ! Weighting method ( >= 0 )
INTEGER_M :: NWTPARAM             ! # of parameters per weight
INTEGER_M :: NWT                  ! # of weights
REAL_B ::    WTSCALING            ! Scaling factor applied to WTLIST real part
REAL_B ::    WTLIST(MAXWT)        ! List of parameters
INTEGER_M :: NWTELEMS             ! Not in NAMELIST: NWT x NWTPARAM
INTEGER_M :: NWT1                 ! Method specific lengths
INTEGER_M :: NWT2                 ! Note that it must be NWT1 + NWT2 = NWTPARAM
logical LWTMETH(0:MAXWTMETH) ! Lookup truthtable of applicable w.t. methods
logical LWTINDEP             ! Triggers independent sort per obstype if .TRUE.
logical LWTREMAP             ! Remaps observations with modulo-NPROC basis
! after the actual sorting was already performed
! after the actual sorting was already performed

INTEGER_M, allocatable :: wt1(:,:) ! size NWT1 x NWT
REAL_B,    allocatable :: wt2(:,:) ! size NWT2 x NWT

END MODULE yomwt
