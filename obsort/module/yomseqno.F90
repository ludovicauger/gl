MODULE yomseqno


#include "tsmbkind.h"

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

INTEGER_M, parameter :: dim2_CMP_SEQNO_LIST = 4

logical L_CMP_SEQNO_LIST
INTEGER_M :: NUM_CMP_SEQNO_LIST
INTEGER_M, allocatable :: CMP_SEQNO_LIST(:,:)

INTEGER_M, allocatable :: NSEQNO_OBSORT(:)

END MODULE yomseqno
