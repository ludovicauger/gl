SUBROUTINE scan_obs(cdname, pfield,klandsea, kpdep,LD_update_orog, LD_reject)

#include "tsmbkind.h"

USE PAROBS
USE COMOBS   , ONLY : NRAW_OBS_ORIGINAL,NRAW_OBS ,N_SDEPTH ,&
            &N_SFALL  ,N_T2M    ,N_RH2M   ,&
            &OBS_RAWTABLE,OBS_SDEPTH,OBS_SFALL,OBS_T2M  ,OBS_RH2M
USE YOMARRAYS, ONLY : T2M      ,RH2M
USE NMBRING  , ONLY : NVNUMB
USE YOMSSA   , ONLY : L_USE_SDEPTH_OBS,L_USE_SFALL_OBS,&
            &L_USE_T2M_OBS,L_USE_RH2M_OBS,L_USE_OBS,&
            &L_SNOW_ANALYSIS,L_T2M_ANALYSIS,L_RH2M_ANALYSIS
use yomiod, only : nout, nstderr
USE ecsort, only : keysort


IMPLICIT NONE

character(len=*), intent(in) :: cdname
REAL_B,    intent(in), optional, TARGET :: pfield(:)
INTEGER_M, intent(in), optional :: klandsea, kpdep
logical, intent(in), optional :: LD_update_orog, LD_reject

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "initial_rejection.h"
#include "redundant_obs.h"
#include "fg2obs.h"
#include "alloc_mem.h"
#include "print_obs_stat.h"
#include "print_rawobs.h"
#include "land_obs.h"
END INTERFACE

INTEGER_M :: j, i_rejected, i_newlen, irc
INTEGER_M :: itmp1, itmp2
REAL_B, pointer :: zobs(:,:), zfield(:)
INTEGER_M, pointer :: ipval
character(len=4) clname
logical LL_error, LL_snowfall_done, LL_t2m_done


!     Input flagging:
!     ----------------

!     Eight decimal positions from left to right:

!      1: Observation falls into the land (=1), sea (=0), 
!                                    ice (=2, N/A), reserved choices [3..9]
!      2: Variable (primary) flagged between [0..3].
!      3: Variable (secondary) flagged between [0..3].
!      4: Latitude flagged between [0..3].
!      5: Longitude flagged between [0..3].
!      6: Date flagged between [0..3].
!      7: Time flagged between [0..3].
!      8: Altitude flagged between [0..3].


!     Output flagging:
!     ----------------

!     Ten decimal positions from left to right:

!      1: Flag set 1, if a sea (not a land) point,
!                  8, if time duplicate and far away from analysis time.
!      2: Variable (primary) flagged between [0..3].
!      3: Variable (secondary) flagged between [0..3].
!      4: Latitude flagged between [0..3].
!      5: Longitude flagged between [0..3].
!      6: Date flagged between [0..3] or set to 4 by SCAN_CMA()
!      7: Time flagged between [0..3] or set to 4 by SCAN_CMA()
!      8: Altitude flagged between [0..3].
!      For 2 to 8: Perform the RMDI-test only, if flag was initially = 0. 
!         If value was RMDI, then flag set to 9.
!      9: Primary (=1) or secondary (=2) or both (=4) values are inconsistent
!         with each other, but none of them are RMDI.
!         A sum of reasons is also possible.
!     10: Vertical interpolation procedure deactivated the observation.
!         The reason is a sum of the following "sub"-reasons:
!         - Closest grid points were all sea points (=1),
!         - Vertical variation with respect to closest grid point too large (=2),
!         - Absolute departure too large (f.e. > 125mm i.e 50 cm * 250) (=4).
!         Thus, values are between [0..7]


i_newlen = nraw_obs

LL_snowfall_done = .FALSE.
LL_t2m_done = .FALSE.
nullify(zobs)
nullify(zfield)
nullify(ipval)

write(NOUT,*)'SCAN_OBS: For "'//cdname//'" ...'

if (cdname == 'INITIAL_REJECTION')   goto 100
if (cdname == 'INTERPOLATION')       goto 200

write(nstderr,*)'SCAN_OBS: Invalid CDNAME="'//cdname//'"'
call ENDRUN


!**   Deactivate inconsistent observations


100 continue
write(NOUT,*)'SCAN_OBS: Total no. of obs. (nraw_obs)=',nraw_obs

!--   Mark land observations (based on the model resolution in concern)
call LAND_OBS

i_rejected = 0
call INITIAL_REJECTION(NOUT, i_rejected)

write(NOUT,*)&
&'SCAN_OBS: # of rejected obs. after initial rejection :',&
     &i_rejected

i_newlen = i_newlen - i_rejected

call PRINT_RAWOBS(NOUT,'ALL')


!**   Reduce active obs. set once again


call KEYSORT(irc, OBS_RAWTABLE, nraw_obs,&
     &key=jpraw_refcoord, transposed=.TRUE.)

nraw_obs = i_newlen

!--   Cross check
LL_error = (L_snow_analysis.and.(nraw_obs /= n_sdepth + n_sfall))
LL_error = LL_error .or.(L_t2m_analysis .and. nraw_obs /= n_t2m)
LL_error = LL_error .or.(L_rh2m_analysis .and. (nraw_obs /= n_rh2m + n_t2m))

call KEYSORT(irc, OBS_RAWTABLE, nraw_obs,key=jpraw_var_no, transposed=.TRUE.)

call ALLOC_MEM('OBS_DATA')

!=======================================================================
if (L_snow_analysis) then
!=======================================================================

!--   Snow depth

  zobs => OBS_SDEPTH
  ipval => n_sdepth
  clname = 'SD'
  LL_snowfall_done = .FALSE.

!=======================================================================
else if (L_t2m_analysis) then
!=======================================================================

  zobs => OBS_T2M
  ipval => n_t2m
  clname = 'T2M'

!=======================================================================
else if (L_rh2m_analysis) then
!=======================================================================

  zobs => OBS_RH2M
  ipval => n_rh2m
  clname = 'RH2M'

!=======================================================================
endif


!**   In case of multiple observations, retain only the latest one


150 continue
if (associated(zobs)) then
  i_rejected = 0
  call REDUNDANT_OBS(i_rejected, zobs, ipval)
  write(NOUT,*)&
   &'SCAN_OBS: # of rejected obs. after '//&
   &trim(adjustl(clname))//'/redundant obs. removal :',&
   &i_rejected

  i_newlen = i_newlen - i_rejected

  ipval = ipval - i_rejected
  nraw_obs = nraw_obs - i_rejected

  if (L_snow_analysis .and. .not. LL_snowfall_done) then
!--   Snow fall
    zobs => OBS_SFALL
    ipval => n_sfall
    clname = 'SF'
    LL_snowfall_done = .TRUE.
    goto 150
  else if (L_rh2m_analysis .and. .not. LL_t2m_done) then
!--   T2m in RH2M analysis
    zobs => OBS_T2M
    ipval => n_t2m
    clname = 'T2M'
    LL_t2m_done = .TRUE.
    goto 150
  endif
endif

goto 999


!**   Calculate departures and rejection of variables due to excessive
!     or otherwise inconsistent values


200 continue

!=======================================================================
if (L_snow_analysis) then
!=======================================================================

  zobs => OBS_SDEPTH
  zfield => pfield
  ipval => n_sdepth

!=======================================================================
else if (L_t2m_analysis) then
!=======================================================================

  zobs => OBS_T2M
  zfield => pfield
  ipval => n_t2m

!=======================================================================
else if (L_rh2m_analysis) then
!=======================================================================

  zobs => OBS_RH2M
  zfield => pfield
  ipval => n_rh2m

!=======================================================================
endif

if (associated(zobs)) then
  i_rejected = 0

  if (klandsea < 0) then
!--   Sea points
    itmp1 = 0
    call FG2OBS(itmp1, 0, kpdep,jpraw_lat,jpraw_lon,jpraw_var1,jpraw_fguess,&
     &LD_update_orog, LD_reject,&
     &zobs, ipval, zfield)
    if (LD_reject) then
      write(NOUT,*)&
       &'SCAN_OBS: # of rej. obs. due to interpol. (sea)   :',&
       &itmp1
    endif
    ipval = ipval - itmp1
!--   Land points
    itmp2 = 0
    call FG2OBS(itmp2, 1, kpdep,jpraw_lat,jpraw_lon,jpraw_var1,jpraw_fguess,&
     &LD_update_orog, LD_reject,&
     &zobs, ipval, zfield)
    if (LD_reject) then
      write(NOUT,*)&
       &'SCAN_OBS: # of rej. obs. due to interpol. (land)  :',&
       &itmp2
    endif
    ipval = ipval - itmp2
    i_rejected = itmp1 + itmp2
  else
    call FG2OBS(i_rejected, klandsea, kpdep,&
     &jpraw_lat,jpraw_lon,jpraw_var1,jpraw_fguess,&
     &LD_update_orog, LD_reject,&
     &zobs, ipval, zfield)
    ipval = ipval - i_rejected
  endif

  if (LD_reject) then
    write(NOUT,*)&
     &'SCAN_OBS: # of rejected obs. due to interpolation :',&
     &i_rejected
    i_newlen = i_newlen - i_rejected
    nraw_obs = nraw_obs - i_rejected
  endif
endif

if (LD_reject) goto 999
return


!**   Print statistics


999 continue

call PRINT_OBS_STAT

write(NOUT,*)'SCAN_OBS: # of active obs. remaining  :',i_newlen, nraw_obs
write(NOUT,*)'          # of active obs. originally :',nraw_obs_original

!=======================================================================
if (L_snow_analysis) then
!=======================================================================

  L_use_sdepth_obs = ((n_sdepth > 0) .and. L_use_sdepth_obs)
  L_use_sfall_obs  = ((n_sfall  > 0) .and. L_use_sfall_obs )

  if (.not. L_use_sdepth_obs) NVNUMB(25) = -abs(NVNUMB(25))
  if (.not. L_use_sfall_obs ) NVNUMB(46) = -abs(NVNUMB(46))
  L_use_obs = (L_use_obs .and. (L_use_sdepth_obs .or. L_use_sfall_obs))

  call PRINT_RAWOBS(NOUT,'SDEPTH')

  call PRINT_RAWOBS(NOUT,'SFALL')

!=======================================================================
else if (L_t2m_analysis) then
!=======================================================================

  L_use_t2m_obs = ((n_t2m > 0) .and. L_use_t2m_obs)

  if (.not. L_use_t2m_obs) NVNUMB(10) = -abs(NVNUMB(10))
  L_use_obs = L_use_obs .and. L_use_t2m_obs

  call PRINT_RAWOBS(NOUT,'T2M')

!=======================================================================
else if (L_rh2m_analysis) then
!=======================================================================

  L_use_rh2m_obs = ((n_rh2m > 0) .and. L_use_rh2m_obs)

  if (.not. L_use_rh2m_obs) NVNUMB(7) = -abs(NVNUMB(7))
  L_use_obs = L_use_obs .and. L_use_rh2m_obs

  call PRINT_RAWOBS(NOUT,'RH2M')

!=======================================================================
endif

END SUBROUTINE scan_obs
