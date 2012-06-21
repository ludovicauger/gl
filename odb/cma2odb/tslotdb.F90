SUBROUTINE tslotdb(&
           KREP, KDATE, KTIME, KTSLOT, KNUMTSL, KTSL, flag60sec)
#include "tsmbkind.h"

USE odbsort, ONLY : keysort
USE odbutil, ONLY : ODB_tdiff, ODB_twindow
USE yomdb, ONLY : L_debug

implicit none
INTEGER_M, intent(in)  :: KREP, KNUMTSL
INTEGER_M, intent(in)  :: KDATE(KREP), KTIME(KREP), KTSL(0:KNUMTSL,2)
INTEGER_M, intent(out) :: KTSLOT(KREP)
logical  , intent(in)  :: flag60sec(KREP)

INTEGER_M :: idate(0:KNUMTSL), itime(0:KNUMTSL), idiff(KNUMTSL)
INTEGER_M :: isort(KREP), isave(KREP,2), ikey(2)

INTEGER_M :: k, j, jj, jt, iidiff, isign, iss, ihh, imm
INTEGER_M :: iidate, iitime, itsl, inside, iret

logical, save :: first_time = .TRUE.

!-- 1 sec resolution : The correct coding, but not consistent with the old OBSORT
!INTEGER_M, parameter :: itsl_resol_default = 1 ! units == seconds
!-- 1 min resolution : An intentional "bug" to maintain compatibility with the old OBSORT
INTEGER_M, parameter :: itsl_resol_default = 60 ! units == seconds
INTEGER_M, save :: itsl_resol

KTSLOT(:) = 0
if (KNUMTSL <= 0) return

if (first_time) then
  CALL util_igetenv('ODB_TIMESLOT_RESOLUTION', itsl_resol_default, itsl_resol)
  first_time = .FALSE.
endif

do jt=0,KNUMTSL
  idate(jt) = KTSL(jt,1)
  itime(jt) = KTSL(jt,2)
enddo

do jt=1,KNUMTSL
  iidiff = ODB_tdiff(idate(jt),itime(jt),idate(0),itime(0))
  isign = 1
  if (iidiff < 0) isign = -1
  iidiff = abs(iidiff)
  iss = mod(iidiff,60)
  ihh = iidiff/3600
  imm = iidiff/60 - ihh * 60
  if (jt == KNUMTSL .and. iss == 0) then
!--   Upper bound: 59 seconds over the nominal end time (if last timeslot)
    iss = 59
  endif
  iidiff = 10000 * ihh + 100 * imm + iss
  idiff(jt) = isign * iidiff
enddo

if (L_debug) then
   do jt=1,KNUMTSL
      write(0,&
      &'(i4,2(2x,i8.8,2x,i6.6)," : ",i10.6)') &
      &jt, idate(0), itime(0), &
      &idate(jt), itime(jt),&
      &idiff(jt)
   enddo
endif

if (itsl_resol < 60) then
!-- 1 sec resolution (new, more precise mode)
  do j=1,KREP
    isave(j,1) = KDATE(j)
    isave(j,2) = KTIME(j)
  enddo
else
!-- 1 min resolution (compatibility mode)
  do j=1,KREP
    isave(j,1) = KDATE(j)
!-- Chop off seconds
    isave(j,2) = (KTIME(j)/100) * 100
  enddo
!-- Adjust time by -1 minute for the already corrected 60sec "timers"
  do j=1,KREP
    if (flag60sec(j)) then
      iitime = isave(j,2)
      ihh = iitime/10000
      imm = mod(iitime/100,100)
      iss = 0
      if (imm == 0) then
        imm = 59
        ihh = ihh - 1
      else
        imm = imm - 1
      endif
      iitime = ihh * 10000 + imm * 100 + iss
      isave(j,2) = iitime
    endif
  enddo
endif

ikey(1) = 1
ikey(2) = 2
CALL keysort(iret, isave, KREP, index=isort, init=.TRUE., multikey=ikey)

k = 1
do jj=1,KREP
  j = isort(jj)
  iidate = isave(j,1)
  iitime = isave(j,2)
  itsl = 0
  do jt=k,KNUMTSL
     inside = ODB_twindow(&
        &iidate, iitime,&
        &idate(0), itime(0),&
!--   Lower bound: One minute over the nominal start time
        &000100, idiff(jt))
     if (inside == 1) then
        itsl = jt
        exit
     endif
  enddo
  if (itsl > 0) k = itsl
  KTSLOT(j) = k
enddo

END SUBROUTINE tslotdb
