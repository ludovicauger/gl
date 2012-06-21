SUBROUTINE land_obs

#include "tsmbkind.h"

USE YOMARRAYS, ONLY : RLSMASK_ADJ,ALAT
USE COMRES   , ONLY : NDGL     ,NLAT_PTR ,ARESOL
USE PAROBS
USE COMOBS   , ONLY : NRAW_OBS ,OBS_RAWTABLE
USE LIMITS   , ONLY : RSLECL
use yomiod, only : nout
use yomnumc
USE ecsort, only : keysort


IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
REAL_B, parameter :: z1 = _ONE_
INTEGER_M :: j, irc
INTEGER_M :: igridp(4)
REAL_B ::    wt(4)
INTEGER_M :: jlatN,  jlatS
INTEGER_M :: jlonNW, jlonSW
INTEGER_M :: ILANDFLAG, icount
REAL_B :: RLS, V1, V2, V3, V4
REAL_B :: zN, zS, zalpha_A, zalpha_B, zbeta

!--   Arrays des automatiques
INTEGER_M :: jlatitude(nraw_obs)
REAL_B ::    ZOBSLAT(nraw_obs)
REAL_B ::    ZOBSLON(nraw_obs)
INTEGER_M :: index(nraw_obs)


#include "stmfunc.h"


!**   Get observations sorted by reference coordinate (with LAT as the major)


call KEYSORT(irc, OBS_RAWTABLE, nraw_obs,&
     &key=jpraw_refcoord, &
     &index=index, init=.TRUE.,&
     &transposed=.TRUE.)


!**   Initialize arrays des automatiques !


do j=1,nraw_obs
  ZOBSLAT(j) = OBS_RAWTABLE(jpraw_lat,index(j))
  ZOBSLON(j) = mod(OBS_RAWTABLE(jpraw_lon,index(j)) + 360D0, 360D0)
enddo


!**   Calculate latitudal NW-pivot values for each observation (i.e. point#1)


jlatN = NDGL + 1
do j=1,nraw_obs
  WHILE_LOOP: do while (jlatN > 0.and. ZOBSLAT(j) > ALAT(jlatN))
    jlatN = jlatN - 1
  enddo WHILE_LOOP
  jlatitude(j) = jlatN
enddo

!--      write(NOUT,1000) 'jlatitude(1:',nraw_obs,')=',jlatitude(:)
!-- 1000 format(1x,a,i5,a,/,(16i5))


!**   Calculate 


!     (jlatN, jlonNW)                (jlatN, jlonNE)

!               1 ---------------A------ 2
!              /                          \
!             /                  o  <---------------- obs. location j
!            /                              \
!           /                                \
!          3 --------------------B----------- 4

!    (jlatS, jlonSW)                      (jlatS, jlonSE)


!     Interpolation formula:

!     Vj = V1 * [ beta * (1 - alpha_A) ] +
!          V2 * [ beta * alpha_A ] +
!          V3 * [ (1 - beta) * (1 - alpha_B) ] +
!          V4 * [ (1 - beta) * alpha_B ]

!     where: Vj is the value to be interpolated at obs. location j
!            Vi's are the four nearest grid points
!            alpha_A is point A's relative distance from point 1 in line 1 -> 2
!            alpha_B is point B's relative distance from point 3 in line 3 -> 4
!            beta is obs. location's relative distance from line 3 -> 4 



!**   Calculate land/sea mask on the obs. point
!     If it's less or equal than ( <= ) 0.5, then obs. is on the sea.


icount = 0

do j=1,nraw_obs
  jlatN = jlatitude(j)

  zN = ZOBSLON(j)/aresol(jlatN)
  jlonNW = 1 + int(zN)
  igridp(1) = NLAT_PTR(jlatN) + jlonNW
  igridp(2) = igridp(1) + 1

  jlatS = jlatN + 1
  zS = ZOBSLON(j)/aresol(jlatS)
  jlonSW = 1 + int(zS)

  igridp(3) = NLAT_PTR(jlatS) + jlonSW
  igridp(4) = igridp(3) + 1

  zalpha_A = zN - int(zN)
  zalpha_B = zS - int(zS)
  zbeta = (ZOBSLAT(j) - ALAT(jlatS))/(ALAT(jlatN) - ALAT(jlatS))

  wt(1) = zbeta * (1 - zalpha_A)
  wt(2) = zbeta * zalpha_A
  wt(3) = (1 - zbeta) * (1 - zalpha_B)
  wt(4) = (1 - zbeta) * zalpha_B

  V1 = min(z1,RLSMASK_ADJ(igridp(1)))
  V2 = min(z1,RLSMASK_ADJ(igridp(2)))
  V3 = min(z1,RLSMASK_ADJ(igridp(3)))
  V4 = min(z1,RLSMASK_ADJ(igridp(4)))
  RLS = (wt(1) * V1 + wt(2) * V2 + wt(3) * V3 + wt(4) * V4)

  if (RLS <= RSLECL) then
!--   Sea point
    ILANDFLAG = 0
    icount = icount + 1
  else
!--   Land point
    ILANDFLAG = 1
  endif

  OBS_RAWTABLE(jpraw_rdbflags, index(j)) =&
   &RSET_LANDOBS( ILANDFLAG, &
   &OBS_RAWTABLE(jpraw_rdbflags, index(j)) )
enddo

write(NOUT,*) 'LAND_OBS: ',&
     &icount,         '  sea points out of ',&
     &nraw_obs,' observations.'
write(NOUT,*) '          ',nraw_obs-icount,' land points.'

END SUBROUTINE land_obs
