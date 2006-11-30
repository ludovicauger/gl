MODULE filedump

 USE types, ONLY : gribhead

 IMPLICIT NONE

 TYPE(gribhead), ALLOCATABLE :: dump(:)

END MODULE filedump
