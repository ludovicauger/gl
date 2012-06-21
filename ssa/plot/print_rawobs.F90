SUBROUTINE print_rawobs(KOUT, cdname, POBS)

#include "tsmbkind.h"

USE PAROBS
USE COMOBS   , ONLY : NRAW_OBS ,N_SDEPTH ,N_SFALL  ,N_T2M    ,&
            &N_RH2M   ,OBS_RAWTABLE,OBS_SDEPTH,OBS_SFALL,OBS_T2M  ,&
            &OBS_RH2M
USE YOMSSA   , ONLY : L_DEBUG  ,L_SNOW_ANALYSIS,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS
USE NMBRING  , ONLY : NVNUMB
USE YOMNUMC
use yomiod, only : nstderr
USE ecsort, only : keysort


IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT
character*(*), intent(in) :: cdname
REAL_B, intent(in), optional, TARGET :: POBS(:,:)

! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, i_start, i_end, i_active
character clmode*1, cl_statid*8
REAL_B :: zrefcoord, zstatid
REAL_B, pointer :: z(:,:)
logical LL_rejected_only, LL_header
INTEGER_M :: irc, keys(6), n, jj
INTEGER_M, allocatable :: index(:)

#include "stmfunc.h"

LL_rejected_only = .FALSE.
LL_header = .TRUE.

if ( .not. present(POBS) .and.&
     &cdname /= 'REJECTED OBS' .and. &
     &cdname /= 'PLOT' ) then
  if (.not. L_debug) return
endif

if (present(POBS)) then
  z => POBS
  i_active = size(POBS, dim=2)
  LL_header = .FALSE.
else if (cdname == 'ALL')    then
  z => OBS_RAWTABLE
  i_active = nraw_obs
else if (cdname == 'SDEPTH') then
  z => OBS_SDEPTH
  i_active = n_sdepth
else if (cdname == 'SFALL')  then
  z => OBS_SFALL
  i_active = n_sfall
else if (cdname == 'T2M')  then
  z => OBS_T2M
  i_active = n_t2m
else if (cdname == 'RH2M')  then
  z => OBS_RH2M
  i_active = n_rh2m
else if (cdname == 'REJECTED OBS') then
  z => OBS_RAWTABLE
  i_active = 0
  LL_rejected_only = .TRUE.
else if (cdname == 'PLOT')    then
  z => OBS_RAWTABLE
  i_active = size(z, dim=2)
else
  write(nstderr,*)'PRINT_RAWOBS: Unknown "'//cdname//'"'
  call ENDRUN
endif

i_start = 1
i_end   = size(z, dim=2)
n = i_end - i_start + 1

1001 format(1x,a,i7,a,i7,a,i7)

if (LL_header) then
  write(KOUT,*)'PRINT_RAWOBS: For "'//cdname//'"'
  write(KOUT,1001)&
   &'              From ',i_start,' to ',i_end,'. Active=',i_active
endif

if (n <= 0) goto 9999

allocate(index(n))

keys(1) = jpraw_statid
keys(2) = jpraw_var_no
keys(3) = jpraw_reftime
keys(4) = jpraw_refcoord
keys(5) = jpraw_lat
keys(6) = jpraw_lon

call KEYSORT(irc, z(:,i_start:i_end), n,&
     &multikey=keys, &
     &index=index, init=.TRUE.,&
     &transposed=.TRUE.)

if (LL_header) then
  if (L_snow_analysis) then
    write(KOUT,*) '>> Variable#',NVNUMB(25),' denotes Snow Depth'
    write(KOUT,*) '>> Variable#',NVNUMB(46),' denotes Snow Fall'
  else if (L_t2m_analysis) then
    write(KOUT,*) '>> Variable#',NVNUMB(10),' denotes 2m Temp.'
  else if (L_rh2m_analysis) then
    write(KOUT,*) '>> Variable#',NVNUMB( 7),' denotes 2m RelHum.'
    write(KOUT,*) '>> Variable#',NVNUMB(10),' denotes 2m Temp.'
  endif
endif

if (LL_header) then
  write(KOUT,fmt=CPraw_output_fmt_head)&
   &'STATID',&
   &'SortCoordinate',&
   &'Delta',&
   &'  Date   Time  ',&
   &'LAT',&
   &'LON',&
   &'ALTITUDE',&
   &'IN-flags',&
   &'  #',&
   &'OT',&
   &'CDT',&
   &'VARIAB-1',&
   &'VARIAB-2',&
   &'Departure',&
   &'OUT-flags',&
   &'CMA-file',&
   &'Model_Orog',&
   &'Analys_Dep',&
   &' FG_at_obs'

  write(KOUT,fmt='('//CPraw_output_fmt_head//')')&
   &' ', ' ', ' ', ' ', ' ', ' ', ' ',&
   &'LVVLLDTA' , ' ', ' ', ' ', ' ', ' ',' ',&
   &'SVVLLDTAII', 'Pointer    ', ' ',' ',' ',&
   &' ', ' ', ' ', ' ', ' ', ' ', ' ',&
   &'aaaaoail' , ' ', ' ', ' ', ' ', ' ',' ',&
   &'Raaaoailnn', 'Body #', ' ',' ',' ',&
   &' ', ' ', ' ', ' ', ' ', ' ', ' ',&
   &'nrrtntmt' , ' ', ' ', ' ', ' ', ' ',' ',&
   &'errtntmtcp', ' ', ' ',' ',' ',&
   &' ', ' ', ' ', ' ', ' ', ' ', ' ',&
   &'d12  ee ' , ' ', ' ', ' ', ' ', ' ',' ',&
   &'d12  ee ol', ' ', ' ', ' ', ' '
endif

do jj=1, n
  j = index(jj) + i_start - 1

  cl_statid = 'NeverUsd'
  zstatid = Z(jpraw_statid,j)
  if (zstatid /= RMDI) cl_statid = transfer(zstatid, cl_statid)

  clmode = ' '
  zrefcoord = Z(jpraw_refcoord,j)
  if (int(zrefcoord) == INVALID_REFCOORD) clmode = 'R'
  if (LL_rejected_only .and. clmode /= 'R') cycle
  write(KOUT,fmt='('//CPraw_output_fmt//')')&
   &cl_statid,&
   &Z(jpraw_refcoord,j), int(Z(jpraw_reftime,j)),&
   &Z(jpraw_obstime,j),&
   &Z(jpraw_lat,j), Z(jpraw_lon,j), Z(jpraw_alt,j),&
   &int(Z(jpraw_rdbflags,j)),&
   &IGET_VARNO(Z(jpraw_var_no,j)),     &! Variable#
   &IGET_OBSTYPE(Z(jpraw_var_no,j)),    &! obstype
   &IGET_CODETYPE(Z(jpraw_var_no,j)),   &! codetype
   &Z(jpraw_var1,j), Z(jpraw_var2,j),&
   &Z(jpraw_departure,j),&
   &int(Z(jpraw_output_flags,j)),&
   &clmode,&
   &int(Z(jpraw_robhdr,j)),    &! Hdr #
   &int(Z(jpraw_robody,j)),    &! Body #
   &Z(jpraw_modor,j), Z(jpraw_an_depar,j),&
   &Z(jpraw_fguess,j)
enddo

deallocate(index)

9999 continue
nullify(z)

END SUBROUTINE print_rawobs
