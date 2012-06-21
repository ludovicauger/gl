SUBROUTINE print_report(KOUT, KREPNO, PREPORT,&
     &KREPLEN, KHDRLEN, KBODYLEN, KBODIES)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT, KREPNO, KREPLEN
INTEGER_M, intent(in) :: KHDRLEN, KBODYLEN, KBODIES
REAL_B, intent(in)    :: PREPORT(:)
! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, jb, jj
logical LL_raw
character(len=2) CL

1000 format(2(1x,i6,' : ',g30.15))
1100 format((a,i6,' : ',g30.15))
1200 format(1x,a,i8,a,i6)

write(KOUT,1200)'PRINT_REPORT: Report #',KREPNO,' : Length=',KREPLEN

LL_raw = (KHDRLEN == -1.or. KBODYLEN == -1.or. KBODIES == -1)
LL_raw = LL_raw .or. (KREPLEN < KHDRLEN + KBODYLEN * KBODIES)

if (LL_raw) then
  write(KOUT,1000) (j, PREPORT(j), j=1,KREPLEN)
else
  write(KOUT,1100) (' Header: ',j, PREPORT(j), j=1,KHDRLEN)

  j = KHDRLEN
  do jb=1,KBODIES
    write(KOUT,*)'*** Body #',jb,' ***'
    if (mod(jb,2) == 0) then
      CL='>>'
    else
      CL='  '
    endif
    write(KOUT,1100) (CL//' Body: ',jj, PREPORT(j+jj), jj=1,KBODYLEN)
    j = j + KBODYLEN
  enddo
endif

write(KOUT,*)'PRINT_REPORT: End.'

END SUBROUTINE print_report



