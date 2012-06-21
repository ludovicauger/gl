SUBROUTINE OISET(KDEP_OBS, PDIST, KDEP_OBS_len, ksetmax)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(inout)    :: PDIST(:)
INTEGER_M, intent(inout) :: KDEP_OBS(:), KDEP_OBS_len
INTEGER_M, intent(in)    :: ksetmax

! === END OF INTERFACE BLOCK ===
if ( KDEP_OBS_len <= ksetmax .or. ksetmax < 0 ) return

CALL MAKE_OISET(kdep_obs_len)

contains

subroutine MAKE_OISET(n)
USE ecsort, only : keysort

INTEGER_M, intent(inout) :: n

REAL_B :: ztable(n,2)
INTEGER_M :: j, irc

do j=1,n
  ztable(j,1) = KDEP_OBS(j)
  ztable(j,2) = PDIST(j)
enddo

call KEYSORT(irc, ztable, n, key=2)

do j=1,ksetmax
  KDEP_OBS(j) = ztable(j,1)
  PDIST(j)    = ztable(j,2)
enddo

n = ksetmax

END SUBROUTINE MAKE_OISET

END SUBROUTINE OISET



