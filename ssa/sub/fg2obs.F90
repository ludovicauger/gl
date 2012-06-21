SUBROUTINE fg2obs(k_rejected,&
     &klandsea, kpdep, kplat,kplon,kpvar1,kpfguess,&
     &LD_update_orog, LD_reject,&
     &POBS, KLEN, PFIELD)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_FIELD_PRINT,L_SNOW_ANALYSIS,&
            &L_T2M_ANALYSIS,L_RH2M_ANALYSIS,L_SST_ANALYSIS,&
            &L_SNOW_DEPTH_ANA,&
            &RH2M_MAX, sigmaB, sigmaO, Tol_T, Tol_RH
USE PAROBS
USE YOMARRAYS, ONLY : LSMASK_ADJ,RLSMASK_ADJ,ALAT,OROGRAPHY
USE COMRES   , ONLY : NDGL,NLAT_PTR,ARESOL
USE YOMSUR   , ONLY : RMXHSG
USE COMPHY   , ONLY : G
USE YOMOBSSTAT, ONLY : M_ACTIVE_OBS,M_REJECTED_OBS
use yomiod, only : nout
use yomnumc
use ecsort, only : keysort


IMPLICIT NONE

INTEGER_M, intent(out) :: k_rejected
REAL_B, intent(inout)  :: POBS(:,:)
INTEGER_M, intent(in)  :: KLEN, klandsea, kpdep,kplat,kplon,kpvar1,kpfguess
REAL_B, intent(in)     :: PFIELD(:)
logical, intent(in)  :: LD_update_orog, LD_reject

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "print_infl_fields.h"
END INTERFACE

REAL_B, parameter :: z1 = _ONE_
INTEGER_M :: i, j
INTEGER_M :: irc, jj
INTEGER_M :: igridp(4,KLEN)
REAL_B ::    wt(4,KLEN)
INTEGER_M :: jlatN,  jlatS
INTEGER_M :: jlonNW, jlonSW
REAL_B :: V1, V2, V3, V4
REAL_B :: zFG, zmin_FG, zmax_FG, zoutflags
REAL_B :: zN, zS, zalpha_A, zalpha_B, zbeta
REAL_B :: zwsum, zwsuminv, ZDEPAR
REAL_B :: zmin_DEP, zmax_DEP, zavg_DEP, zrms_DEP
INTEGER_M :: i_count, ilimit
INTEGER_M :: i_codetype, i_obstype
INTEGER_M :: jlatitude(KLEN), iflag(KLEN)
logical LLMASK(KLEN,4)
REAL_B ::    ZOBSLAT(KLEN), ZOBSLON(KLEN), ZOBSFG(KLEN)
REAL_B ::  ZALT, ZOBSVAL, ZMODOR, ZLAT, ZLON, zlsmask(KLEN),zdens
logical Lland_obs, LLcompat(KLEN)
INTEGER_M :: index(KLEN)
character*6 cls

#include "stmfunc.h"

if (LD_reject) then
  cls = 'FG2OBS'
else
  cls = 'AN2OBS'
endif

!--   Inform about the type of interpolation

if (klandsea == 1) then
  write(NOUT,*)cls//': Only land observations will be considered'
else if (klandsea == 0) then
  write(NOUT,*)cls//': Only sea observations will be considered'
else
  write(NOUT,*)cls//': Land & sea obs. will be considered together'
endif

!--   Initialize no. of rejected obs.

k_rejected = 0


!**   Make sure that the POBS(:,1:KLEN) has been sorted with respect to latitude


if(.not.l_sst_analysis) then
  call KEYSORT(irc, POBS, KLEN,&
   &key=kplat,&
   &index=index, init=.TRUE.,&
   &transposed=.TRUE.)
else
  do j=1,klen
    index(j)=j
  enddo
endif


!**   (Lat, Lon) of observations


do jj=1,KLEN
  j = index(jj)
  iflag(j) = 0
  ZOBSLAT(j) = POBS(kplat,j)
  ZOBSLON(j) = mod(POBS(kplon,j) + 360.0_JPRB, 360.0_JPRB)
enddo


!**   Calculate latitudinal NW-pivot values for each observation (i.e. point#1)


jlatN = NDGL + 1
do j=1,KLEN
  WHILE_LOOP: do while (jlatN > 0.and. ZOBSLAT(j) > ALAT(jlatN))
    jlatN = jlatN - 1
  enddo WHILE_LOOP
  jlatitude(j) = jlatN
enddo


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


!**   Calculate effective LSMASK prior to scaling(s) of the weights


if (L_field_print) then
  do j=1,KLEN
    zwsum = wt(1,j) + wt(2,j) + wt(3,j) + wt(4,j)
    zwsuminv = 1/zwsum
    V1 = min(z1,RLSMASK_ADJ(igridp(1,j)))
    V2 = min(z1,RLSMASK_ADJ(igridp(2,j)))
    V3 = min(z1,RLSMASK_ADJ(igridp(3,j)))
    V4 = min(z1,RLSMASK_ADJ(igridp(4,j)))
    zlsmask(j) = (wt(1,j) * V1 + wt(2,j) * V2 +&
     &wt(3,j) * V3 + wt(4,j) * V4) * zwsuminv
  enddo
endif


!**   Adjust weights due to the sea/land points 

!     - If one or more of the four nearest points reside on the sea/land,
!       their (sum of) weights will be evenly distributed across the
!       the remaining land/sea points

!     - No adjustment of weights if both land & sea points are honoured


if (klandsea == 1.or. klandsea == 0) then

  if (klandsea == 1) then
!--   Honour land points only
    do j=1,KLEN
      LLMASK(j,1) = LSMASK_ADJ(igridp(1,j))
      LLMASK(j,2) = LSMASK_ADJ(igridp(2,j))
      LLMASK(j,3) = LSMASK_ADJ(igridp(3,j))
      LLMASK(j,4) = LSMASK_ADJ(igridp(4,j))
    enddo
  else if (klandsea == 0) then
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
    else if (i_count == 4) then
      iflag(j) = 1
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



if(.not.l_sst_analysis) then
  do jj=1,KLEN
    j = index(jj)
    ZALT = POBS(jpraw_alt,j)
    if (abs(ZALT - OROGRAPHY(igridp(1,j))) > RMXHSG) wt(1,j) = 0
    if (abs(ZALT - OROGRAPHY(igridp(2,j))) > RMXHSG) wt(2,j) = 0
    if (abs(ZALT - OROGRAPHY(igridp(3,j))) > RMXHSG) wt(3,j) = 0
    if (abs(ZALT - OROGRAPHY(igridp(4,j))) > RMXHSG) wt(4,j) = 0
  enddo
endif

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
!     1.1) We are supposed to look at land obs., but klandsea == 0
!     1.2) We are supposed to look at  sea obs., but klandsea == 1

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


if (L_snow_analysis .or. l_sst_analysis) then
!--   A bit faster since all obs. are already checked to be 
!     on the land in case of Snow Analysis
  LLcompat(:) = .TRUE.
else
  do jj=1,KLEN
    j = index(jj)
    Lland_obs = LGET_IS_LANDOBS(POBS(jpraw_rdbflags, j))

    LLcompat(j) =&
     &(klandsea /= 0.and. klandsea /= 1) .or.&
     &(Lland_obs .and. (klandsea == 1)) .or.&
     &(.not. Lland_obs .and. (klandsea == 0))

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
    iflag(j) = iflag(j) + 2
    zFG = RMDI
  endif
  ZOBSFG(j) = zFG
enddo


!**   Calculate minimum and maximum first guess (that is not an RMDI)


if (KLEN > 0) then
  zmin_FG =  huge(RMDI)
  zmax_FG = -huge(RMDI)

  do j=1,KLEN
    zFG = ZOBSFG(j)
    if (zFG /= RMDI) then
      zmin_FG = min(zmin_FG, zFG)
      zmax_FG = max(zmax_FG, zFG)
    endif
  enddo
else
  zmin_FG = 0
  zmax_FG = 0
endif

WRITE(NOUT,*)cls//': min & max first guess: ',zmin_FG,zmax_FG


!**   Calculate departure

!     - Check also whether departure > 125mm i.e. 50cm or 0.5m times 250 
!     - Calculate minimum and maximum departures and how many of them
!       has absolute value > 125mm (these two: snow only)

!     - Calculate overall average (non-absolute) departure of the accepted points
!     - Calculate 


zmin_DEP =  huge(RMDI)
zmax_DEP = -huge(RMDI)
ilimit = 0
zavg_DEP = 0
zrms_DEP = 0

if (.not. LD_reject) then
  do jj=1,KLEN
    j = index(jj)
    if (LLcompat(j) .and. (iflag(j) == 0)) then
      ZOBSVAL = POBS(kpvar1,j)
      zFG     = ZOBSFG(j)
      ZDEPAR  = ZOBSVAL - zFG
      zmin_DEP = min(zmin_DEP, ZDEPAR)
      zmax_DEP = max(zmax_DEP, ZDEPAR)
      zavg_DEP = zavg_DEP + ZDEPAR
      zrms_DEP = zrms_DEP + ZDEPAR*ZDEPAR
      POBS(kpdep,j) = ZDEPAR
    endif
  enddo
else
  do jj=1,KLEN
    j = index(jj)
    if (LLcompat(j) .and. (iflag(j) == 0)) then
      ZOBSVAL = POBS(kpvar1,j)
      zFG     = ZOBSFG(j)
      ZDEPAR  = ZOBSVAL - zFG
      if (L_SNOW_DEPTH_ANA) then
        zdens = 1000._JPRB
      else
        zdens = 250._JPRB
      endif
      if ( L_snow_analysis .and. abs(ZDEPAR) > _HALF_ * zdens ) then
        iflag(j) = iflag(j) + 4
        ilimit = ilimit + 1
      else if (L_t2m_analysis .and.&
       &abs(ZDEPAR) > Tol_T*sqrt(sigmaB**2 + sigmaO**2)) &
       &then
        iflag(j) = iflag(j) + 4
        ilimit = ilimit + 1
      else if (L_rh2m_analysis .and.&
       &abs(ZDEPAR) > Tol_RH*sqrt(sigmaB**2 + sigmaO**2))&
       &then
        iflag(j) = iflag(j) + 4
        ilimit = ilimit + 1
      else if (L_rh2m_analysis .and.(zFG < 0.or. zFG > RH2M_MAX) ) then
        iflag(j) = iflag(j) + 4
        ilimit = ilimit + 1
      else
        zmin_DEP = min(zmin_DEP, ZDEPAR)
        zmax_DEP = max(zmax_DEP, ZDEPAR)
        zavg_DEP = zavg_DEP + ZDEPAR
        zrms_DEP = zrms_DEP + ZDEPAR*ZDEPAR
      endif
    else
      ZDEPAR = RMDI
    endif
!--   Can we update due to the compatibility problems ?
    if (LLcompat(j)) then
      POBS(kpdep,j) = ZDEPAR
      POBS(kpfguess,j) = zFG
    endif
  enddo
endif                     ! if (.not. LD_reject) then

WRITE(NOUT,*)cls//': min & max departure: ',zmin_DEP,zmax_DEP

if (L_snow_analysis) then
  WRITE(NOUT,*)'        > abs(125mm) -limit: ',ilimit
else if (L_t2m_analysis) then
  WRITE(NOUT,*)'          > abs(30C) -limit: ',ilimit
else if (L_rh2m_analysis) then
  WRITE(NOUT,*)'          > abs(50%) -limit or'
  WRITE(NOUT,*)'    F.G. out of valid range: ',ilimit
endif

if ((KLEN - k_rejected) > 0) then
  zavg_DEP = zavg_DEP/(KLEN - k_rejected)
  zrms_DEP = SQRT(zrms_DEP/(KLEN - k_rejected))
else
  zavg_DEP = 0
  zrms_DEP = 0
endif

if (LD_reject) then
  do jj=1,KLEN
    j = index(jj)
    ZDEPAR = POBS(kpdep,j)

!--   Can we update due to the compatibility problems ?
    if (LLcompat(j) .and. ((ZDEPAR == RMDI) .or. (iflag(j) > 0)) ) then
      k_rejected = k_rejected + 1

      i_codetype = IGET_CODETYPE(POBS(jpraw_var_no,j))
      i_obstype  = IGET_OBSTYPE (POBS(jpraw_var_no,j))

      m_rejected_obs(i_codetype,i_obstype) =&
       &m_rejected_obs(i_codetype,i_obstype) + 1
      m_active_obs(i_codetype,i_obstype) =&
       &m_active_obs(i_codetype,i_obstype)   - 1

      zoutflags = POBS(jpraw_output_flags,j) + iflag(j)
      POBS(jpraw_output_flags,j) = zoutflags
      POBS(jpraw_refcoord,j) = INVALID_REFCOORD
    endif
  enddo
endif

WRITE(NOUT,*)'       Average departure of accepted obs. :',zavg_DEP
WRITE(NOUT,*)'           RMS departure of accepted obs. :',zrms_DEP
WRITE(NOUT,*)'                       # of accepted obs. :',KLEN - k_rejected
WRITE(NOUT,*)'                       # of rejected obs. :',k_rejected


!**   Calculate and update model orography at obs. point


if (LD_update_orog .and. LD_reject) then

  do jj=1,KLEN
    j = index(jj)
    zwsum = wt(1,j) + wt(2,j) + wt(3,j) + wt(4,j)
    if (zwsum > 0) then
      V1 = OROGRAPHY(igridp(1,j))
      V2 = OROGRAPHY(igridp(2,j))
      V3 = OROGRAPHY(igridp(3,j))
      V4 = OROGRAPHY(igridp(4,j))
      ZMODOR = (wt(1,j) * V1 + wt(2,j) * V2 + wt(3,j) * V3 + wt(4,j) * V4)
    else
      ZMODOR = RMDI
    endif

!--   Can we update due to the compatibility problems ?
    if (LLcompat(j)) POBS(jpraw_modor,j) = ZMODOR
  enddo

endif


!**   Print information about influencing grid points values 
!     over calculated first guess and departure


if (L_field_print) then
  do jj=1,KLEN
    j = index(jj)
    if (LLcompat(j) .and. (iflag(j) == 0)) then
      ZOBSVAL = POBS(jpraw_var1,j)
      zFG     = ZOBSFG(j)
      ZDEPAR  = POBS(kpdep,j)
      ZMODOR  = POBS(jpraw_modor,j)
      ZLAT    = ZOBSLAT(j)
      ZLON    = ZOBSLON(j)
      ZALT    = POBS(jpraw_alt,j)

      call PRINT_INFL_FIELDS(NOUT, klandsea, zlsmask(j),&
       &pfield, ZOBSVAL, zFG, ZDEPAR, ZMODOR,&
       &ZLAT, ZLON, ZALT,&
       &size(igridp,dim=1), igridp(:,j), wt(:,j))

    endif
  enddo
endif


!**   Finally, sort with respect to reference coordinate

if(.not.l_sst_analysis) then
  call KEYSORT(irc, POBS, KLEN,key=jpraw_refcoord,transposed=.TRUE.)
endif

END SUBROUTINE fg2obs




