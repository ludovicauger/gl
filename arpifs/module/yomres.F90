MODULE YOMRES


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the restart control

! NFRRES  : frequency of restart write_ups (time-steps)
! NRESTS  : array containing restart write-up steps

! NUMRFS  :  maximum number of concurrent restart files

! NFLREST :  flag set non-zero by signal to indicate that
!            restart files should be written

! NFLSTOP :  flag set non-zero by signal to indicate that
!            execution should stop after writing restart files

! LSDHM   :  .TRUE. if time stamp is written as 'ddddhhmm' ;
!            otherwise time stamp is controled by LINC

! LFASTRES:  .TRUE. if each MPI process reads/writes its own set of restart files

INTEGER_M, PARAMETER :: JPNWST=40
INTEGER_M, PARAMETER :: JPNRF=4
INTEGER_M :: NRESTS(0:JPNWST)

CHARACTER*8 CRFTIME(JPNRF)
CHARACTER*14 CTIME
CHARACTER*8 CSTEP
LOGICAL LRSTEP
INTEGER_M :: NUMRFS
INTEGER_M :: N1RFS
INTEGER_M :: N2RFS
INTEGER_M :: NFRRES
INTEGER_M :: NFLSTOP
INTEGER_M :: NFLREST
LOGICAL LSDHM
LOGICAL LFASTRES

END MODULE YOMRES
