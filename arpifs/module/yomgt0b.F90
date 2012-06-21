MODULE YOMGT0B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t

! NLENGT0B : length of buffer
! GT0BUF   : buffer
! GPDEPART : Gridpoint departures (used to run 4dVar without the model in
!            the truncated Newton minimization scheme).
! NSTAGT0B : start adresses for segments within buffer (according to
!            to processors to whom data is gonna be sent)
! NSTAGT1B : start adresses for segments within buffer - same as NSTAGT0B
! NLTSGTB  : length of segments within buffer (for GT1BUF - which is
!            actually smaller than GT0BUF) - the lengths for GT0BUF
!            can be extracted from NSTAGT0B
! NFLDSGT0 : number of fields in GT0BUF
! NFLDSGT1 : number of fields in GT1BUF
! NLENGT0B1: length of GT0BUF for 1 field (for speree, reespe, speuv)
! NLENGT1B1: length of GT1BUF for 1 field (for speree, reespe, speuv)

INTEGER_M :: NLENGT0B
INTEGER_M :: NLENGT1B
INTEGER_M :: NFLDSGT0
INTEGER_M :: NFLDSGT1
INTEGER_M :: NLENGT0B1
INTEGER_M :: NLENGT1B1

REAL_B,ALLOCATABLE:: GT0BUF(:), GPDEPART(:,:,:)
INTEGER_M,ALLOCATABLE:: NSTAGT0B(:)
INTEGER_M,ALLOCATABLE:: NSTAGT1B(:)
INTEGER_M,ALLOCATABLE:: NLTSGTB(:)
INTEGER_M,ALLOCATABLE:: NLTSFTB(:)

!      containing pointers


!     common containing auxiliary pointers to handle GT0BUF

INTEGER_M,ALLOCATABLE:: MSTABF(:)
INTEGER_M,ALLOCATABLE:: NLENGB(:,:)
INTEGER_M,ALLOCATABLE:: NPNTGTB0(:,:)
INTEGER_M,ALLOCATABLE:: NPNTGTB1(:,:)

!     ------------------------------------------------------------------
END MODULE YOMGT0B
