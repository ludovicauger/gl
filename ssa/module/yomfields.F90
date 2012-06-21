MODULE YOMFIELDS


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M :: nlen_one_field
INTEGER_M :: nlen_one_superfield
INTEGER_M :: nlen_fields
INTEGER_M :: num_fields
REAL_B,ALLOCATABLE:: fields(:)
INTEGER_M,ALLOCATABLE:: nfield_len(:)
INTEGER_M,ALLOCATABLE:: nfield_code(:)
INTEGER_M,ALLOCATABLE:: nfield_date(:)
INTEGER_M,ALLOCATABLE:: nfield_time(:)
INTEGER_M,ALLOCATABLE:: nfield_file(:)
END MODULE YOMFIELDS
