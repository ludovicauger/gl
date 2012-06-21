SUBROUTINE redundant_obs(k_rejected, POBS, KLEN)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_SNOW_ANALYSIS,L_SNOW_ANALYSIS
USE YOMOBSSTAT, ONLY : M_ACTIVE_OBS,M_REJECTED_OBS,M_ACTIVE_OBS,&
            &M_REJECTED_OBS
USE PAROBS
USE COMPHY   , ONLY : RDIANS   ,R_REARTH ,R_REARTH
USE YOMNUMC
use yomiod, only : nout
use ecsort, only : keysort


IMPLICIT NONE

INTEGER_M, intent(out) :: k_rejected
REAL_B, intent(inout)  :: POBS(:,:)
INTEGER_M, intent(in)  :: KLEN

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "calc_trigs.h"
#include "print_rawobs.h"
END INTERFACE

INTEGER_M :: j, jj, jcount, jloc, irc
REAL_B :: z_refcoord, zz_refcoord
REAL_B :: z_statid, zz_statid
INTEGER_M ::   j_refcoord, jj_refcoord
INTEGER_M :: ilen, istatrej, inonstatrej
REAL_B, allocatable :: ZTRIG(:,:)
logical LL_reject(KLEN)
REAL_B ::  ZCOSLAT,  ZCOSLON,  ZSINLAT,  ZSINLON
REAL_B :: ZZCOSLAT, ZZCOSLON, ZZSINLAT, ZZSINLON
REAL_B :: zscan, zdist

#include "stmfunc.h"

write(NOUT,'(1x,a)')&
&'REDUNDANT_OBS: Retaining observations closest '//&
&'(and most recent) to the analysis time'

k_rejected = 0

istatrej = 0
inonstatrej = 0

100 continue
!--   Stationary obs. first
write(NOUT,'(1x,a)')'                 *** Scanning for stationary obs.'

ilen = KLEN

call KEYSORT(irc, POBS, ilen,key=jpraw_refcoord,transposed=.TRUE.)

!--   Assume all POBS have the same variable number (see SCAN_OBS())

LL_reject(:) = .FALSE.

j = 0
OUTER_LOOP_1: do
  j = j + 1
  if (j > ilen) exit OUTER_LOOP_1

!--   Target observation
  z_refcoord = POBS(jpraw_refcoord,j)
  j_refcoord = int(z_refcoord)

!--   Find all observations that have the same location (reference coord.)
!     Reference coordinate contains unique sequence number >= 1,
!     that identifies (obstype,codetype) -combination w/o looking
!     (obstype,codetype) themselves. See ihash_table() in SCAN_CMA.

  jcount = 1
  if (.not. L_snow_analysis) then
!--   (a) Non-snow (we have precedence over manual stations)
    INNER_LOOP_NOSNOW: do jj=j+1,ilen
      jj_refcoord = int(POBS(jpraw_refcoord,jj))
      if (jj_refcoord /= j_refcoord) exit INNER_LOOP_NOSNOW
      jcount = jcount + 1
    enddo INNER_LOOP_NOSNOW
  else
!--   (b) Snow analysis: We accept only particular stations with 
!         exactly the SAME (obstype,codetype)'s as in the master
    INNER_LOOP_SNOW: do jj=j+1,ilen
      zz_refcoord = POBS(jpraw_refcoord,jj)
      if (zz_refcoord /= z_refcoord) exit INNER_LOOP_SNOW
      jcount = jcount + 1
    enddo INNER_LOOP_SNOW
  endif

!--   If no more than target itself found, go to next observation straight away
  if (jcount == 1) cycle OUTER_LOOP_1

!--   Found, thus retain only the closest and most recent in time
!     It will be found (and marked) at location "jloc"
!     If there are two or more found at exactly the same date & time,
!     then the one with lowest (obstype,codetype)-combination is 
!     retained since they are probably non-automatic stations

  call closest2antime(POBS(:,j:j+jcount-1), jloc)
  jloc = jloc + (j - 1)

!--   Reject all observations but the one at location "jloc"
  do jj=j,j+jcount-1
    LL_reject(jj) = (jj /= jloc)
  enddo

!--   Skip already handled (and possibly also rejected) observations
  j = j + (jcount - 1)
enddo OUTER_LOOP_1

do j=1,ilen
  if (LL_reject(j)) then
    istatrej = istatrej + 1
    call reject_redundant(POBS(:,j))
  endif
enddo

!--   Reduce active set

call KEYSORT(irc, POBS, ilen,key=jpraw_refcoord,transposed=.TRUE.)

200 continue
!--   Drifting buyos or ships are considered here that are within 1-degree
!     radius of each other (approximately 111 km) will be made redundant

if (L_snow_analysis) goto 9999 ! Snow hasn't got moving platforms

write(NOUT,'(1x,a)')'                 *** Scanning for non-stationary obs.'

zscan = 1
write(NOUT,'(1x,a,f10.3,a)',advance='no')&
&'                     Radius =',zscan,' degrees'

zscan = zscan * RDIANS

write(NOUT,'(a,f10.3,a)',advance='no')' (',zscan,' radians)'

write(NOUT,'(a,f10.3,a)') ', i.e. ',r_REARTH * zscan,' meters'

ilen = KLEN - istatrej

call KEYSORT(irc, POBS, ilen,key=jpraw_statid,transposed=.TRUE.)

allocate(ZTRIG(ilen, 4))

call CALC_TRIGS(POBS, ZTRIG, ilen)

!--   Search for STATID-groups that have the same STATID, obstype, codetype


LL_reject(:) = .FALSE.

j = 0
OUTER_LOOP_2: do
  j = j + 1
  if (j > ilen) exit OUTER_LOOP_2

  z_statid = POBS(jpraw_statid, j)

  jcount = 1

!--   Scan for similar station ID
  INNER_LOOP_2: do jj=j+1,ilen
    zz_statid = POBS(jpraw_statid, jj)
    if (zz_statid /= z_statid) exit INNER_LOOP_2
    jcount = jcount + 1
  enddo INNER_LOOP_2

!--   If no more than target itself found, go to next observation straight away
  if (jcount == 1) cycle OUTER_LOOP_2

!--   Now we have got a group of observations with the same STATID.
!     However, the (obstype,codetype) -combination may differ.
!     We don't care about this, but select observation closest
!     and most recent to the analysis time.
!--   This differs from the stationary approach in the way that
!     now we don't care about the actual (LAT,LON) coordinate yet.
!--   Once closest and most recent observation is found, it is marked
!     as a pivot point, i.e. center of ca. R=111km circle in concern

  call closest2antime(POBS(:,j:j+jcount-1), jloc)
  jloc = jloc + (j - 1)

!--   Now calculate distance to the pivot point within a group

  ZCOSLAT = ZTRIG(jloc,1)
  ZSINLAT = ZTRIG(jloc,2)
  ZCOSLON = ZTRIG(jloc,3)
  ZSINLON = ZTRIG(jloc,4)

!--   Reject all those who *ARE* within the circle (except the pivot itself!)
  do jj=j,j+jcount-1
    if (jj /= jloc) then
      ZZCOSLAT = ZTRIG(jj,1)
      ZZSINLAT = ZTRIG(jj,2)
      ZZCOSLON = ZTRIG(jj,3)
      ZZSINLON = ZTRIG(jj,4)
      zdist = distance_angle(&
       &ZCOSLAT,  ZSINLAT,  ZCOSLON,  ZSINLON,&
       &ZZCOSLAT, ZZSINLAT, ZZCOSLON, ZZSINLON)
      LL_reject(jj) = (zdist <= zscan)
    endif
  enddo

!--   Skip already handled (and possibly also rejected) observations
  j = j + (jcount - 1)
enddo OUTER_LOOP_2

do j=1,ilen
  if (LL_reject(j)) then
    inonstatrej = inonstatrej + 1
    call reject_redundant(POBS(:,j))
  endif
enddo

deallocate(ZTRIG)

!--   Reduce active set

call KEYSORT(irc, POBS, ilen,key=jpraw_refcoord,transposed=.TRUE.)

9999 continue
write(NOUT,*) 'REDUNDANT_OBS: ',istatrej, ' stationary obs. were rejected'
write(NOUT,*) '               ',inonstatrej,&
     &' non-stationary obs. were rejected'

k_rejected = istatrej + inonstatrej

CONTAINS

SUBROUTINE closest2antime(p_obs, kloc)


REAL_B, intent(in)     :: p_obs(:,:)
INTEGER_M, intent(out) :: kloc
REAL_B :: zabstime, zabstmin, ztime, ztrecent
INTEGER_M ::  itarget
INTEGER_M ::  i_codetype, i_obstype, i_obscode
INTEGER_M ::  i, icount

icount = size(p_obs, dim=2)

!--   Find out the smallest difference to the analysis date & time in concern
zabstmin =  huge(RMDI)
do i=1,icount
  ztime    = p_obs(jpraw_reftime,i)
  zabstime = abs(ztime)
  if (zabstime <= zabstmin) zabstmin = zabstime
enddo

!--   Take only those into consideration that have exactly the same diff.,
!     and if the timedifference sign if positive, the better 
!     (most recent -condition is met better).
!--   Pick also lowest (obstype,codetype) -combination

kloc = 1
itarget = huge(kloc)
ztrecent = -huge(RMDI)
do i=1,icount
  ztime    = p_obs(jpraw_reftime,i)
  zabstime = abs(ztime)
  if (zabstime == zabstmin) then
    if (ztime >= ztrecent) then
      ztrecent = ztime
      i_obstype  = IGET_OBSTYPE(p_obs(jpraw_var_no,i))
      i_codetype = IGET_CODETYPE(p_obs(jpraw_var_no,i))
      i_obscode  = IFORM_VOC(0, i_obstype, i_codetype)
      if (i_obscode <= itarget) then
        itarget  = i_obscode
        kloc = i
      endif
    endif
  endif
enddo

END SUBROUTINE closest2antime

SUBROUTINE reject_redundant(p_obs)

REAL_B, intent(inout) :: p_obs(:)
REAL_B :: zoutflags
INTEGER_M ::  i_codetype, i_obstype

zoutflags = p_obs(jpraw_output_flags)

i_obstype  = IGET_OBSTYPE (p_obs(jpraw_var_no))
i_codetype = IGET_CODETYPE(p_obs(jpraw_var_no))

m_rejected_obs(i_codetype,i_obstype) =&
&m_rejected_obs(i_codetype,i_obstype) + 1
m_active_obs(i_codetype,i_obstype) =&
&m_active_obs(i_codetype,i_obstype)   - 1    

zoutflags = zoutflags + 2000000000

p_obs(jpraw_output_flags) = zoutflags
p_obs(jpraw_refcoord) = INVALID_REFCOORD

END SUBROUTINE reject_redundant

END SUBROUTINE redundant_obs









