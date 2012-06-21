SUBROUTINE create_iomap(khandle, kfirst_call, kmaxpools, &
                        kpoff, kfblk, cdfile, kgrpsize, &
                        ktblno, cdtbl, &
                        kpoolno, kfileno, koffset, klength, krows, kcols, &
                        kret)
#include "tsmbkind.h"
use odb_module
implicit none
INTEGER_M, intent(in)  :: khandle, kfblk, kpoff, kgrpsize, krows, kcols
INTEGER_M, intent(in)  :: kfirst_call, kmaxpools
INTEGER_M, intent(in)  :: ktblno, kpoolno, kfileno, koffset, klength
INTEGER_M, intent(out) :: kret
character(len=*), intent(in) :: cdfile, cdtbl
INTEGER_M itblno, ipoolno, ntables, jt, j
logical has_at, LL_first
character(len=maxvarlen), POINTER :: cltable(:)
INTEGER_M, POINTER :: ioaid(:,:,:) ! Shorthand

kret = 0

if (ODBMP_myproc /= 1)      return
if (.NOT.db(khandle)%inuse) return
if (db(khandle)%naid == 0)  return
if (kfblk <= 0)             return

LL_first = (kfirst_call == 1)

if (LL_first .AND. kfblk > db(khandle)%nfileblocks) then
  db(khandle)%ciomap(kfblk) = cdfile
  db(khandle)%grpsize(kfblk) = kgrpsize
  db(khandle)%nfileblocks = max(db(khandle)%nfileblocks, kfblk)
  if (kfblk == 1) then ! Enforce db(khandle)%ctables(1:ntables) into the cache
    ntables = ODB_getnames(khandle, '*', 'table')
    allocate(cltable(ntables))
    ntables = ODB_getnames(khandle, '*', 'table', cltable)
    deallocate(cltable)
    nullify(cltable)
  endif
endif

cltable => db(khandle)%ctables
ntables = size(cltable)

has_at = .FALSE.
if (len(cdtbl) > 0) then
  has_at = (cdtbl(1:1) == '@')
endif

itblno = -1
if (ktblno >= 1 .AND. ktblno <= ntables) then
  if ((has_at .AND. cltable(ktblno)     == cdtbl) .OR. &
                    cltable(ktblno)(2:) == cdtbl) then
    itblno = ktblno
  endif
endif

if (itblno == -1) then ! search ...
  LOOP: do jt=1,ntables
    if ((has_at .AND. cltable(jt)     == cdtbl) .OR. &
                      cltable(jt)(2:) == cdtbl) then
      itblno = jt
      exit LOOP
    endif
  enddo LOOP
endif

nullify(cltable)

if (itblno == -1) then
  CALL ODB_abort('CREATE_IOMAP()', 'Unable to locate table="'//trim(cdtbl)//'"', ktblno)
endif

ioaid => db(khandle)%ioaid

if (LL_first) then ! Supply sane initial settings for ALL tables in the pool-range
  ioaid(kpoff+1:kpoff+kmaxpools, :, IOAID_FBLOCK)  = kfblk
  ioaid(kpoff+1:kpoff+kmaxpools, :, IOAID_GRPSIZE) = kgrpsize
  do j=1,kmaxpools
    ipoolno = kpoff + j
    ioaid(ipoolno, :, IOAID_POOLNO) = j
  enddo
endif

ipoolno = kpoff + kpoolno
ioaid(ipoolno, itblno, IOAID_POOLNO)  = kpoolno ! A possible override
ioaid(ipoolno, itblno, IOAID_FILENO)  = kfileno
ioaid(ipoolno, itblno, IOAID_OFFSET)  = koffset
ioaid(ipoolno, itblno, IOAID_LENGTH)  = klength
ioaid(ipoolno, itblno, IOAID_NROWS)   = krows
ioaid(ipoolno, itblno, IOAID_NCOLS)   = kcols

nullify(ioaid)

END SUBROUTINE create_iomap
