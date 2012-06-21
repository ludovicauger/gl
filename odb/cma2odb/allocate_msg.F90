!OPTIONS NOOPT
SUBROUTINE allocate_msg(log_io,array_name,its_bytelen,its_size,its_shape)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMPARALLEL, ONLY : MYPROC
USE YOMSTDIN , ONLY : NULOUT


IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)       :: log_io
character*(*), intent(in) :: array_name
INTEGER(KIND=JPIM)      , intent(in) :: its_bytelen
INTEGER(KIND=JPIM)      , intent(in) :: its_size
INTEGER(KIND=JPIM)      , intent(in) :: its_shape(:)

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "memory_usage.h"
END INTERFACE

character(len=1 + size(its_shape) * (12 + 3)) s
INTEGER(KIND=JPIM) :: n, j, lt, k
character(len=8) fmt

n = size(its_shape)

if (n > 0) then
  write(s,'(i12)') its_shape(1)
else
  s = '#'
endif

s = adjustl(s)

do j=2,n
  lt = len_trim(s)
  if (its_shape(j) == 0) then
    k = 1
  else
    k = log10(dble(abs(its_shape(j)))) + 1
    if (its_shape(j) < 0) k = k + 1
  endif
  fmt='(a3,ixx)'
  if (k<10) then
    write(fmt(6:7),'(i1,1x)') k
  else
    write(fmt(6:7),'(i2)') k
  endif
  write(s(lt+1:),fmt=fmt)' x ',its_shape(j)
enddo

if (its_bytelen > 0) then
  write(NULOUT,1000) myproc,array_name,its_bytelen,its_size,trim(s)

  write(log_io,1001) array_name,its_bytelen,its_size,trim(s)
else
  write(NULOUT,2000) myproc,array_name,its_size,trim(s)

  write(log_io,2001) array_name,its_size,trim(s)
endif

call memory_usage(log_io,array_name,its_size,its_bytelen)
!--      call flush(log_io)

1000 format(i5,': ',a24,'(a''',i2,' bytes)',i12,' = ',a)
2000 format(i5,': ',a24,'(pointer)   ',i12,' = ',a)
1001 format(2x,a24,'(a''',i2,' bytes)',i12,' = ',a)
2001 format(2x,a24,'(pointer)   ',i12,' = ',a)

END SUBROUTINE allocate_msg



