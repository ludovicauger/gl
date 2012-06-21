SUBROUTINE print_obs_stat


#include "tsmbkind.h"

USE YOMOBSSTAT, ONLY : JP_MAX_OBSTYPE,JP_MAX_CDTYP,&
            &L_ENCOUNTERED_TYPE,L_ENCOUNTERED_TYPE,M_PROCESSED_OBS,&
            &M_ACTIVE_OBS,M_REJECTED_OBS
USE PAROBS
USE COMOBS   , ONLY : NRAW_OBS ,N_SDEPTH ,N_SFALL  ,N_T2M    ,&
            &N_RH2M   ,OBS_SDEPTH,OBS_SFALL,OBS_T2M  ,OBS_RH2M
USE NMBRING  , ONLY : NVNUMB
USE YOMSSA   , ONLY : L_DEBUG  ,L_SNOW_ANALYSIS,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS
use yomiod, only : nout


IMPLICIT NONE


!#include "parcma.h"


! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, jj
REAL_B :: zlat, zlon, ztime, zalt, zvalue
INTEGER_M :: itime, ivarnum, ihour, iminute
logical, save :: LL_print_non_existent_msg = .TRUE.
character*15 clstr
INTEGER_M :: i_max, j1, j2
REAL_B, pointer :: z(:,:)

1001 format(/,1x,a)
1002 format(1x,a,i4,5x,a)
1003 format(1x,a,i4,3i10)
1005 format(1x,a,4x,3a10)

write(NOUT,1001) 'PRINT_OBS_STAT: Processed/Active/Rejected by OBSTYPE :'
write(NOUT,*)'                # of obs. ,    total: nraw_obs=',nraw_obs

if (L_snow_analysis) then
  write(NOUT,*)'                # of snow depth obs.: n_sdepth=',n_sdepth
  write(NOUT,*)'                # of snowfall   obs.: n_sfall =',n_sfall
else if (L_t2m_analysis) then
  write(NOUT,*)'                # of T2m        obs.: n_t2m   =',n_t2m
else if (L_rh2m_analysis) then
  write(NOUT,*)'                # of RH2m (gen) obs.: n_rh2m  =',n_rh2m
  write(NOUT,*)'                # of T2m        obs.: n_t2m   =',n_t2m
endif

write(NOUT,1005)'                     ','Processed', 'Active', 'Rejected'

do j=1,JP_MAX_OBSTYPE
  if (L_encountered_type(j)) then
    write(NOUT,1003)&
     &'--- OBSERVATION TYPE*',j,&
     &sum(m_processed_obs(:,j)),&
     &sum(m_active_obs(:,j)),&
     &sum(m_rejected_obs(:,j))

    do jj=0,JP_MAX_CDTYP
      if ( m_processed_obs(jj,j) > 0 ) then
        write(NOUT,1003)&
         &'           CODE TYPE ',jj,&
         &m_processed_obs(jj,j),&
         &m_active_obs(jj,j),&
         &m_rejected_obs(jj,j)
      endif
    enddo

  else if (LL_print_non_existent_msg) then
    write(NOUT,1002) '--- OBSERVATION TYPE*',j,'   does not exist'
  endif
enddo

LL_print_non_existent_msg = .FALSE.

if (.not.L_debug)          return

!      write(NOUT,1004)
! 1004 format(
!     $     ' Processed means the obs. has been read from CMA-file.'/
!     $     ' Active means obs. is not rejected.'/
!     $     ' Rejected means that the obs. was not chosen.'//)

write(NOUT,*)'--- Start of obs. debug ---'

2001 format(f7.2,1x,f7.2,1x,i4,1x,f9.2,1x,i3,1x,f7.2)

if (L_snow_analysis) then
  write(NOUT,*)'# of snow depth obs.: n_sdepth=',n_sdepth
  write(NOUT,*)'# of snowfall   obs.: n_sfall =',n_sfall
  j1 = 1
  j2 = 2
else if (L_t2m_analysis) then
  write(NOUT,*)'# of T2m obs.: n_t2m=',n_t2m
  j1 = 3
  j2 = 3
else if (L_rh2m_analysis) then
  write(NOUT,*)'# of RH2m (gen) obs.: n_rh2m=',n_rh2m
  j1 = 4
  j2 = 4
endif

do jj=j1,j2
  if (jj == 1) then
    if (.not. ASSOCIATED(OBS_SDEPTH)) cycle
    z => OBS_SDEPTH
    i_max = n_sdepth
    ivarnum = NVNUMB(25)
  else if (jj == 2) then
    if (.not. ASSOCIATED(OBS_SFALL)) cycle
    z => OBS_SFALL
    i_max = n_sfall
    ivarnum = NVNUMB(46)
  else if (jj == 3) then
    if (.not. ASSOCIATED(OBS_T2M)) cycle
    z => OBS_T2M
    i_max = n_t2m
    ivarnum = NVNUMB(10)
  else if (jj == 4) then
    if (.not. ASSOCIATED(OBS_RH2M)) cycle
    z => OBS_RH2M
    i_max = n_rh2m
    ivarnum = NVNUMB(7)
  else
    cycle
  endif

  do j=1,i_max
    zlat  = z(jpraw_lat,j)
    zlon  = z(jpraw_lon,j)

    write(clstr, fmt='(f15.6)') z(jpraw_obstime,j)
    read(clstr,fmt='(9x,i4,2x)') itime

!            ztime = (z(jpraw_obstime,j) / 1000000) * 1000
!            itime = ztime

    zalt  = z(jpraw_alt,j)
    zvalue = z(jpraw_var1,j)

    write(NOUT,2001,advance='no')zlat, zlon, itime, zalt, ivarnum, zvalue
    if (mod(j,2) == 0) then
      write(NOUT,*)
    else
      write(NOUT,'(10x)',advance='no')
    endif
  enddo

  if (mod(i_max,2) /= 0) write(NOUT,*)
enddo

write(NOUT,*) '--- End of obs. debug ---'

END SUBROUTINE print_obs_stat
