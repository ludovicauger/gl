SUBROUTINE calc_distance(PTRIG, pscan,&
     &PCOSLAT, PSINLAT, PCOSLON, PSINLON,&
     &KSOUTH, KNORTH,&
     &K_GRID_LSMASK, K_OBS_LSMASK, LD_ignore_lsmask,&
     &KDEP_OBS, PDIST,&
     &KDEP_OBS_len)


#include "tsmbkind.h"

USE COMPHY   , ONLY : R_REARTH ,R_REARTH
use yomnumc


IMPLICIT NONE


!--   Create subset of obs. in concern


REAL_B, intent(in)     :: PTRIG(:,:)
INTEGER_M, intent(in)  :: KSOUTH, KNORTH
REAL_B, intent(in)     :: pscan
REAL_B, intent(in)     :: PCOSLAT, PSINLAT
REAL_B, intent(in)     :: PCOSLON, PSINLON
REAL_B, intent(out)    :: PDIST(:)
logical, intent(in)  :: LD_ignore_lsmask
INTEGER_M, intent(in)  :: K_GRID_LSMASK, K_OBS_LSMASK(:)
INTEGER_M, intent(out) :: KDEP_OBS(:), KDEP_OBS_len


! === END OF INTERFACE BLOCK ===
REAL_B :: zdist, ZCOSLAT, ZCOSLON, ZSINLAT, ZSINLON
INTEGER_M :: j, jj

#include "stmfunc.h"

jj = 0

if (LD_ignore_lsmask) then

  do j=KSOUTH, KNORTH
    ZCOSLAT = PTRIG(j,1)
    ZSINLAT = PTRIG(j,2)
    ZCOSLON = PTRIG(j,3)
    ZSINLON = PTRIG(j,4)

    zdist = distance_angle(&
     &PCOSLAT, PSINLAT, PCOSLON, PSINLON,&
     &ZCOSLAT, ZSINLAT, ZCOSLON, ZSINLON)

    if ( zdist <= pscan ) then
      jj = jj + 1
      KDEP_OBS(jj) = j
      PDIST(jj)    = r_REARTH * zdist
    endif
  enddo

else
!--   Pick only those obs. which are within the scan radius of a grid pnt
!     AND both obs. and grid pnts are on the same surface (land or sea).
!     The latter restriction can be relaxed if LD_ignore_lsmask is .TRUE.

  do j=KSOUTH, KNORTH
    if (K_GRID_LSMASK == K_OBS_LSMASK(j) ) then
      ZCOSLAT = PTRIG(j,1)
      ZSINLAT = PTRIG(j,2)
      ZCOSLON = PTRIG(j,3)
      ZSINLON = PTRIG(j,4)

      zdist = distance_angle(&
       &PCOSLAT, PSINLAT, PCOSLON, PSINLON,&
       &ZCOSLAT, ZSINLAT, ZCOSLON, ZSINLON)

      if ( zdist <= pscan ) then
        jj = jj + 1
        KDEP_OBS(jj) = j
        PDIST(jj)    = r_REARTH * zdist
      endif
    endif
  enddo

endif

KDEP_OBS_len = jj

END SUBROUTINE calc_distance
