SUBROUTINE biasrms(POBS, KLEN, PFIELD,&
     &pbias, pstdev, prms, &
     &pmindep, pmaxdep,&
     &pminfg, pmaxfg,&
     &pmedian,&
     &kobs)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_SNOW_ANALYSIS,L_SNOW_ANALYSIS
USE PAROBS
USE YOMARRAYS, ONLY : LSMASK_ADJ,ALAT     ,OROGRAPHY
USE COMRES   , ONLY : NDGL     ,NLAT_PTR ,ARESOL
USE YOMSUR   , ONLY : RMXHSG
use yomiod, only : nout
use yomnumc
use ecsort, only : keysort


IMPLICIT NONE

REAL_B, intent(inout)  :: POBS(:,:)
INTEGER_M, intent(in)  :: KLEN
REAL_B, intent(in)     :: PFIELD(:)
REAL_B, intent(out)    :: pbias, pstdev, prms
REAL_B, intent(out)    :: pmindep, pmaxdep
REAL_B, intent(out)    :: pminfg, pmaxfg
REAL_B, intent(out)    :: pmedian
INTEGER_M, intent(out) :: kobs

! === END OF INTERFACE BLOCK ===
REAL_B, parameter :: z1 = _ONE_
INTEGER_M :: i, j, j1, j2, jls
INTEGER_M :: jj, irc
INTEGER_M :: igridp(4,KLEN)
REAL_B ::    wt(4,KLEN)
INTEGER_M :: jlatN,  jlatS
INTEGER_M :: jlonNW, jlonSW
REAL_B :: V1, V2, V3, V4
REAL_B :: zFG, zmin_FG, zmax_FG, zoutflags,zrmse
REAL_B :: zN, zS, zalpha_A, zalpha_B, zbeta
REAL_B :: zwsum, zwsuminv, ZDEPAR(KLEN)
INTEGER_M :: i_count
INTEGER_M :: jlatitude(KLEN)
logical LLMASK(KLEN,4)
REAL_B ::    ZOBSLAT(KLEN), ZOBSLON(KLEN), ZOBSFG(KLEN)
REAL_B :: ZOBSFG_saved(KLEN)
REAL_B ::  ZALT, ZOBSVAL, ZMODOR, ZLAT, ZLON
logical Lland_obs, LLcompat(KLEN)
REAL_B, allocatable :: zdep_sorted(:)
INTEGER_M :: index(KLEN)

#include "stmfunc.h"


!**   Make sure that the POBS(:,1:KLEN) has been sorted with respect to latitude


call KEYSORT(irc, POBS, KLEN,&
     &key=jpraw_lat,&
     &index=index, init=.TRUE.,&
     &transposed=.TRUE.)


!**   (Lat, Lon) of observations


do jj=1,KLEN
  j = index(jj)
  ZOBSLAT(j) = POBS(jpraw_lat,j)
  ZOBSLON(j) = mod(POBS(jpraw_lon,j) + 360D0, 360D0)
enddo


!**   Calculate latitudinal NW-pivot values for each observation (i.e. point#1)


jlatN = NDGL + 1
do j=1,KLEN
  WHILE_LOOP: do while (jlatN > 0.and. ZOBSLAT(j) > ALAT(jlatN))
    jlatN = jlatN - 1
  enddo WHILE_LOOP
  jlatitude(j) = jlatN
enddo


!--   Initialize land/sea case

if (L_snow_analysis) then
  j1 = 1
  j2 = 1
else
  j1 = 0
  j2 = 1
endif

ZDEPAR(:) = RMDI
ZOBSFG_saved(:) = RMDI

do jls=j1,j2


!**   Bilinear interpolation


!     (jlatN, jlonNW)                (jlatN, jlonNE)

!               1 ---------------A------ 2
!              /                          \
!             /                  O  <---------------- obs. location j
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
!            Vi's are the function values at the four nearest grid points
!            alpha_A is point A's relative distance from point 1 in line 1 -> 2
!            alpha_B is point B's relative distance from point 3 in line 3 -> 4
!            beta is obs. location's (point O) relative distance from line 3 -> 4 



!**   Initialize pointers (igridp(X,:)) and 
!     calculate non-adjusted weights (wt(X,:))


  do j=1,KLEN
    jlatN = jlatitude(j)

    zN = ZOBSLON(j)/aresol(jlatN)
    jlonNW = 1 + int(zN)
    igridp(1,j) = NLAT_PTR(jlatN) + jlonNW
    igridp(2,j) = igridp(1,j) + 1

    jlatS = jlatN + 1
    zS = ZOBSLON(j)/aresol(jlatS)
    jlonSW = 1 + int(zS)

    igridp(3,j) = NLAT_PTR(jlatS) + jlonSW
    igridp(4,j) = igridp(3,j) + 1

    zalpha_A = zN - int(zN)
    zalpha_B = zS - int(zS)
    zbeta = (ZOBSLAT(j) - ALAT(jlatS))/(ALAT(jlatN) - ALAT(jlatS))

    wt(1,j) = zbeta * (1 - zalpha_A)
    wt(2,j) = zbeta * zalpha_A
    wt(3,j) = (1 - zbeta) * (1 - zalpha_B)
    wt(4,j) = (1 - zbeta) * zalpha_B
  enddo


!**   Adjust weights due to the sea/land points 

!     - If one or more of the four nearest points reside on the sea/land,
!       their (sum of) weights will be evenly distributed across the
!       the remaining land/sea points

!     - No adjustment of weights if both land & sea points are honoured


  if (jls == 1.or. jls == 0) then

    if (jls == 1) then
!--   Honour land points only
      do j=1,KLEN
        LLMASK(j,1) = LSMASK_ADJ(igridp(1,j))
        LLMASK(j,2) = LSMASK_ADJ(igridp(2,j))
        LLMASK(j,3) = LSMASK_ADJ(igridp(3,j))
        LLMASK(j,4) = LSMASK_ADJ(igridp(4,j))
      enddo
    else if (jls == 0) then
!--   Honour sea points only
      do j=1,KLEN
        LLMASK(j,1) = .not.LSMASK_ADJ(igridp(1,j))
        LLMASK(j,2) = .not.LSMASK_ADJ(igridp(2,j))
        LLMASK(j,3) = .not.LSMASK_ADJ(igridp(3,j))
        LLMASK(j,4) = .not.LSMASK_ADJ(igridp(4,j))
      enddo
    endif

    do j=1,KLEN
      zwsum = 0
      i_count = 0
      if (.not.LLMASK(j,1)) then
        zwsum = zwsum + wt(1,j)
        wt(1,j) = 0
        i_count = i_count + 1
      endif
      if (.not.LLMASK(j,2)) then
        zwsum = zwsum + wt(2,j)
        wt(2,j) = 0
        i_count = i_count + 1
      endif
      if (.not.LLMASK(j,3)) then
        zwsum = zwsum + wt(3,j)
        wt(3,j) = 0
        i_count = i_count + 1
      endif
      if (.not.LLMASK(j,4)) then
        zwsum = zwsum + wt(4,j)
        wt(4,j) = 0
        i_count = i_count + 1
      endif

      if (i_count > 0.and. i_count < 4) then
        zwsum = zwsum / dble(4 - i_count)

        if (LLMASK(j,1)) wt(1,j) = wt(1,j) + zwsum
        if (LLMASK(j,2)) wt(2,j) = wt(2,j) + zwsum
        if (LLMASK(j,3)) wt(3,j) = wt(3,j) + zwsum
        if (LLMASK(j,4)) wt(4,j) = wt(4,j) + zwsum
      endif
    enddo

  else
!--   All points (land & sea) at the same time are treated equally 
!     and there is no need to adjust weights 
!     Do nothing

    continue

  endif


!**   Adjust weights due to vertical variation

!     - If nearest grid points are too far away from
!       observation point (in vertical direction), then
!       corresponding weight is set to zero.



  do jj=1,KLEN
    j = index(jj)
    ZALT = POBS(jpraw_alt,j)
    if (abs(ZALT - OROGRAPHY(igridp(1,j))) > RMXHSG) wt(1,j) = 0
    if (abs(ZALT - OROGRAPHY(igridp(2,j))) > RMXHSG) wt(2,j) = 0
    if (abs(ZALT - OROGRAPHY(igridp(3,j))) > RMXHSG) wt(3,j) = 0
    if (abs(ZALT - OROGRAPHY(igridp(4,j))) > RMXHSG) wt(4,j) = 0
  enddo


!**   Scale weights to be between 0 and 1 to avoid division by zwsum later


  do j=1,KLEN
    zwsum = wt(1,j) + wt(2,j) + wt(3,j) + wt(4,j)
    if (zwsum > 0) then
      zwsuminv = 1/zwsum
      wt(1,j) = wt(1,j) * zwsuminv
      wt(2,j) = wt(2,j) * zwsuminv
      wt(3,j) = wt(3,j) * zwsuminv
      wt(4,j) = wt(4,j) * zwsuminv
    else
      wt(1,j) = 0
      wt(2,j) = 0
      wt(3,j) = 0
      wt(4,j) = 0
    endif
  enddo


!**   Weight adjustment is now complete. Therefore we are ready to
!     form a compatibility truth table in order to reject correct
!     observations depending on whether 

!     1) We are NOT performing snow analysis (L_snow_analysis == FALSE) and
!     1.1) We are supposed to look at land obs., but jls == 0
!     1.2) We are supposed to look at  sea obs., but jls == 1

!     2) We are performing snow analysis (L_snow_analysis == TRUE) and
!     2.1) Observation resides on the sea (although INITIAL_REJECTION()
!          should have cleaned these obs. off already)

!     3) We are supposed to look at all obs. regardless of their
!        "surface" state

!     This enhancement prevents us from rejecting sea observations
!     only because they happen to reside on the sea, or
!     prevents us from rejecting land obs. only because they happen 
!     to reside on the sea

!     These apply especially well in the non-Snow case.

!     >> As result, is LLcompat(j) gets value of .TRUE., then
!     the program is allowed to reject observation, if that
!     comes from the decision making below.


  if (L_snow_analysis) then
!--   A bit faster since all obs. are already checked to be 
!     on the land in case of Snow Analysis
    LLcompat(:) = .TRUE.
  else
    do jj=1,KLEN
      j = index(jj)
      Lland_obs = LGET_IS_LANDOBS(POBS(jpraw_rdbflags, j))

      LLcompat(j) =&
       &(jls /= 0.and. jls /= 1) .or.&
       &(Lland_obs .and. (jls == 1)) .or.&
       &(.not. Lland_obs .and. (jls == 0))
    enddo
  endif


!**   Calculate departure


  do j=1,KLEN
    zwsum = wt(1,j) + wt(2,j) + wt(3,j) + wt(4,j)
    if (zwsum > 0) then
      V1 = PFIELD(igridp(1,j))
      V2 = PFIELD(igridp(2,j))
      V3 = PFIELD(igridp(3,j))
      V4 = PFIELD(igridp(4,j))
      zFG = (wt(1,j) * V1 + wt(2,j) * V2 + wt(3,j) * V3 + wt(4,j) * V4)
    else
      zFG = RMDI
    endif
    ZOBSFG(j) = zFG
  enddo


!**   Calculate departure


  do jj=1,KLEN
    j = index(jj)
    zFG = ZOBSFG(j)
    if (LLcompat(j) .and. zFG /= RMDI) then
      ZOBSVAL = POBS(jpraw_var1,j)
      ZDEPAR(j) = ZOBSVAL - zFG
      ZOBSFG_saved(j) = zFG
    endif
  enddo

enddo                     ! do jls=j1,j2


!**   Calculate quantities required 
!     There are "kobs" in the active set


kobs = 0
pbias = 0
pstdev = 0
prms = 0
zrmse = 0

pmindep = +huge(z1)
pmaxdep = -huge(z1)
pminfg = +huge(z1)
pmaxfg = -huge(z1)

do j=1,KLEN
  if (ZDEPAR(j) /= RMDI) then
    pbias = pbias + ZDEPAR(j)
    pmindep = min(pmindep,ZDEPAR(j))
    pmaxdep = max(pmaxdep,ZDEPAR(j))
    pminfg = min(pminfg,ZOBSFG_saved(j))
    pmaxfg = max(pmaxfg,ZOBSFG_saved(j))
    kobs = kobs + 1
  endif
enddo

if (kobs > 1) then
  pbias = pbias / kobs
  pstdev = 0
  prms  = 0
  zrmse  = 0

  do j=1,KLEN
    if (ZDEPAR(j) /= RMDI) then
      prms = prms + ZDEPAR(j) ** 2
      zrmse = zrmse + (ZDEPAR(j)-pbias) ** 2
    endif
  enddo

  pstdev = sqrt(zrmse/(kobs-1))

  prms = sqrt(prms/kobs)

!--   Calculate median
  allocate(zdep_sorted(kobs))

  i = 0
  do j=1,KLEN
    if (ZDEPAR(j) /= RMDI) then
      i = i + 1
      zdep_sorted(i) = ZDEPAR(j)
    endif
  enddo

  call KEYSORT(irc, zdep_sorted, kobs)

  if (mod(kobs,2) /= 0) then
    pmedian = zdep_sorted((kobs+1)/2)
  else
    pmedian = _HALF_ * (zdep_sorted(kobs/2) + zdep_sorted(kobs/2+1))
  endif

  deallocate(zdep_sorted)
else if (kobs == 1) then
  prms = pbias
  pmedian = pbias
else
  kobs  = -kobs
  pbias = RMDI
  pstdev = RMDI
  prms  = RMDI
  pmindep = RMDI
  pmaxdep = RMDI
  pminfg = RMDI
  pmaxfg = RMDI
  pmedian = RMDI
endif

END SUBROUTINE biasrms
