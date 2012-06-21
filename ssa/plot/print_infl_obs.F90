SUBROUTINE print_infl_obs(&
     &KOUT, k_grid_ptr, KVARNO,&
     &PLAT, PLON, PRESOL, PMODOR,&
     &PMSCAN, PMXHDF, PSNWPR, PW_ALL,&
     &KDEP_OBS, KDEP_OBS_len,&
     &PWEIGHT, PDIST,&
     &PVAR, PDEPAR, PALT, POBS)  



#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_SNOW_ANALYSIS,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS,L_SNOW_ANALYSIS,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS,RDINCNLAT,RDINCSLAT,RDINCWLON,&
            &RDINCELON,RDINCTOL
USE YOMARRAYS, ONLY : RLSMASK_ADJ,LSMASK   ,T2M      ,TD2M,&
            &RH2M     ,SD_FIELD_PERS,SD_FIELD_CLIM,SD_FIELD,&
            &SF_FIELD ,RMELTING ,RINCR    ,FG_INPUT_FIELD
USE NMBRING  , ONLY : NVNUMB
USE PAROBS
USE COMPHY   , ONLY : RDIANS   ,R_REARTH ,G        ,R_RKELVN
use yomnumc, only : RMDI


IMPLICIT NONE


INTEGER_M, intent(in) :: KOUT, k_grid_ptr, KVARNO, KDEP_OBS_len
INTEGER_M, intent(in) :: KDEP_OBS(:)
REAL_B,    intent(in) :: PLAT, PLON, PRESOL, PMODOR
REAL_B,    intent(in) :: PMSCAN, PMXHDF, PSNWPR, PW_ALL
REAL_B,    intent(in) :: PWEIGHT(:), PDIST(:)
REAL_B,    intent(in) :: PVAR(:), PDEPAR(:), PALT(:), POBS(:,:)



! === END OF INTERFACE BLOCK ===
REAL_B, parameter :: zhundred = 100D0
REAL_B :: zlon, zw_all
REAL_B :: zstatid, zobslat, zobslon, zsnwpr, zobsmodor, zobstime
INTEGER_M :: j, jj
character*10 CLname

if (abs(RINCR(k_grid_ptr)) < RDINCTOL) return

if (PLAT >= RDINCSLAT .and. PLAT <= RDINCNLAT) then
  zlon = PLON
  if (zlon > 180) zlon = zlon - 360

  if (zlon >= RDINCWLON .and. zlon <= RDINCELON) then

    if (L_snow_analysis .and. KVARNO == NVNUMB(25)) then
      CLname = 'Snow depth'
      zsnwpr = PSNWPR * 100D0
      zw_all = PW_ALL + 1
    else if (L_snow_analysis .and. KVARNO == NVNUMB(46)) then
      CLname = 'Snowfall'
      zsnwpr = RMDI
      zw_all = PW_ALL
    else if (L_t2m_analysis .and. KVARNO == NVNUMB(10)) then
      CLname ='2m Temper'
      zsnwpr = RMDI
      zw_all = PW_ALL + 1
    else if (L_rh2m_analysis .and. KVARNO == NVNUMB(7)) then
      CLname ='2m RelHum'
      zsnwpr = RMDI
      zw_all = PW_ALL + 1
    else
      CLname = '<UNKNOWN>'
    endif

    write(KOUT,1000)&
     &PLAT, zlon, PMODOR, RLSMASK_ADJ(k_grid_ptr), PRESOL,&
     &0.001_JPRB*(PRESOL * RDIANS) *r_REARTH* cos(PLAT*RDIANS),&
     &PMSCAN * 0.001_JPRB, PMXHDF, zsnwpr, &
     &KDEP_OBS_len, CLname

    1000 format(&
     &' PRINT_INFL_OBS: Grid point (LAT,LON)=',2f8.2, &
     &', ALT=',f10.2,', LSMASK (ADJ)=',f5.2,&
     &', RESOL=',f7.3,' (',f10.3,' km along LAT)',/,&
     &'                 SCAN RADIUS=',f10.3,' km',&
     &', HEIGHT DIST.=',f8.2,' m, SNOW PRESENCE=',f7.2,'%',/,&
     &'                 # of INFL. OBS.=',i8,&
     &', VARIABLE NAME=',a,'. Latest field values follow:')

    if (L_snow_analysis) then
      write(KOUT,1001)&
       &'Increment','Snow depth',&
       &'Snowfall',&
       &'Persistence','Climate','0.98xP+0.02xC',&
       &'Melting', 'T2m [in C]'
      write(KOUT,1004)&
       &RINCR(k_grid_ptr), SD_FIELD(k_grid_ptr), &
       &SF_FIELD(k_grid_ptr),&
       &SD_FIELD_PERS(k_grid_ptr), SD_FIELD_CLIM(k_grid_ptr),&
       &0.98_JPRB*SD_FIELD_PERS(k_grid_ptr) &
       &+ 0.02_JPRB*SD_FIELD_CLIM(k_grid_ptr),&
       &RMELTING(k_grid_ptr), T2M(k_grid_ptr) - r_RKELVN
    else if (L_t2m_analysis) then
      write(KOUT,1001)&
       &'Increment', &
       &'Recent F.G.', 'Same [in C]',&
       &'Initial F.G.', 'Same [in C]'
      write(KOUT,1004)&
       &RINCR(k_grid_ptr), &
       &T2M(k_grid_ptr), &
       &T2M(k_grid_ptr) - r_RKELVN, &
       &FG_INPUT_FIELD(k_grid_ptr),&
       &FG_INPUT_FIELD(k_grid_ptr) - r_RKELVN
    else if (L_rh2m_analysis) then
      write(KOUT,1001)&
       &'Increment', &
       &'Recent F.G.', &
       &'Initial F.G.',&
       &'T2m [in K]', 'T2m [in C]',&
       &'T2m [in K]', 'TD2m [in C]'
      write(KOUT,1004)&
       &RINCR(k_grid_ptr), &
       &RH2M(k_grid_ptr),&
       &FG_INPUT_FIELD(k_grid_ptr),&
       &T2M(k_grid_ptr),&
       &T2M(k_grid_ptr) - r_RKELVN,&
       &TD2M(k_grid_ptr),&
       &TD2M(k_grid_ptr) - r_RKELVN
    endif

    1001 format(1x,8a15)
    1004 format(1x,8f15.3)

    write(KOUT,1002)&
     &'Obs #','STATID',&
     &'LAT','LON','ALT','MODOR','OBS. TIME',&
     &'OBS. VALUE','DEPARTURE','WEIGHT',&
     &'CONTRIBUTION','DIST[km]'

    1002 format(1x,a8,1x,a8,2a8,2a10,a16,2a15,a10,a15,a10)

    do j=1,KDEP_OBS_len
      jj = KDEP_OBS(j)
      zstatid   = POBS(jpraw_statid, jj)
      zobslat   = POBS(jpraw_lat, jj)
      zobslon   = POBS(jpraw_lon, jj)
      zobstime  = POBS(jpraw_obstime, jj)
      zobsmodor = POBS(jpraw_modor, jj)
      write(KOUT,1003)&
       &j, zstatid,&
       &zobslat, zobslon, PALT(jj), zobsmodor, zobstime, &
       &PVAR(jj), PDEPAR(jj), PWEIGHT(j), &
       &(PDEPAR(jj) * PWEIGHT(j))/zw_all,&
       &PDIST(j) * 0.001_JPRB
    enddo

    1003 format(1x,i8,1x,a8,2f8.2,2f10.2,f16.6,2f15.3,f10.3,f15.3,f10.3)

  endif
endif

END SUBROUTINE print_infl_obs
