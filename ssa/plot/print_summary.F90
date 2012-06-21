SUBROUTINE print_summary(KOUT, KOUT2nd)

#include "tsmbkind.h"

USE YOMFIELDS, ONLY : NLEN_ONE_FIELD,NLEN_ONE_FIELD
USE YOMARRAYS, ONLY : RLATLON  ,T2M      ,TD2M     ,RH2M     ,&
            &SD_FIELD_CLIM,SD_FIELD ,RINCR    ,TOTALINCR,&
            &FG_INPUT_FIELD,SAVEINC,SNOW_DENSITY
USE YOMSSA   , ONLY : NMAXSCAN ,N_OISET,&
            &L_EXPANDED_GRID,L_SNOW_ANALYSIS,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS,L_GEO    ,L_MAKEICE,L_OI     ,&
            &OBNLAT   , OBSLAT   ,OBWLON   ,OBELON   ,&
            &SCAN_RAD_2M,SIGMAB  ,SIGMAO, L_SNOW_DEPTH_ANA
USE PAROBS
USE COMOBS   , ONLY : NRAW_OBS ,N_SDEPTH ,N_SFALL  ,N_T2M    ,&
            &N_RH2M   ,OBS_RAWTABLE,OBS_SDEPTH,OBS_SFALL,OBS_T2M  ,&
            &OBS_RH2M
USE COMRES   , ONLY : NDGL     ,NDLON    ,NLOEN    ,NLAT_PTR
USE YOMSUR   , ONLY : RMSNDS
USE COMPHY   , ONLY : R_RKELVN ,R_RKELVN
USE NMBRING  , ONLY : NVNUMB
use yomnumc
use yomcoctp , only : nsynop
USE ecsort   , only : keysort


IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT
INTEGER_M, intent(in), optional :: KOUT2nd

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "biasrms.h"
#include "scan_obs.h"
#include "print_geo.h"
END INTERFACE

#include "mp.h"

REAL_B, parameter :: z1 = _ONE_
REAL_B, allocatable, TARGET :: ztmpfield(:)
REAL_B, pointer :: zfield(:), zclim(:)
REAL_B, pointer :: zobs(:,:), zobs2(:,:)
REAL_B, dimension(2) :: zbias, zstdev, zrms, zminfg, zmaxfg
REAL_B, dimension(2) :: zmindep, zmaxdep
REAL_B, dimension(2) :: zmedian
REAL_B, pointer :: zanfield(:), zfgfield(:)
REAL_B :: zrmsfld, ztmp
INTEGER_M, dimension(2) :: iobs_out
REAL_B, dimension(0:3 + nmaxscan)   :: zminfld,    zmaxfld
REAL_B, dimension(2,0:3 + nmaxscan) :: zminlatlon, zmaxlatlon
INTEGER_M :: iout, ilandsea, irmscnt, i_grid_ptr
INTEGER_M :: jlon, jlat, irc
INTEGER_M :: iobs_in,  iobs_orig,  irej,  itarget
INTEGER_M :: iobs_in2, iobs_orig2, irej2, itarget2
INTEGER_M :: j, jj,ivarno, jscan
INTEGER_M :: imin(1), imax(1)
character*30 clunits
character*30 clgrid
character*30 cltype(0:3 + nmaxscan)
character*80 clmethod, clvar, clvar2
character*7 clrms(3)
logical LL_celsius

#include "stmfunc.h"


!**   Start summary processing


LL_celsius = .false.
nullify(zclim)

if (L_expanded_grid) then
  clgrid = 'full grid'
else
  clgrid = 'reduced grid'
endif

clrms(1) = '(ob-an)'
clrms(2) = '(ob-fg)'
clrms(3) = '(an-fg)'

cltype(0) = 'climate minus analysis'
cltype(1) = 'analysis'
cltype(2) = 'first guess'
cltype(3) = 'total increment'

do jscan=1,nmaxscan
  jj = nmaxscan - jscan + 1
  write(cltype(3+jscan),'(a,i1)') 'increment',jj
enddo


!**   W.r.t. Analysis field


if (L_snow_analysis) then
  if (L_SNOW_DEPTH_ANA) then
    allocate(ztmpfield(size(SD_FIELD)))
    do j=1,size(SD_FIELD)
      ztmpfield(j) = 1000._JPRB*SD_FIELD(j)/SNOW_DENSITY(j)
    enddo
    zfield => ztmpfield
  else
    zfield => SD_FIELD
  endif

  itarget = 25
  zobs => OBS_SDEPTH
  iobs_in = n_sdepth

  itarget2 = 46
  zobs2 => OBS_SFALL
  iobs_in2 = n_sfall

  clunits = 'mm'
  clvar = 'Snow depth'
  clvar2 = 'Snowfall (2ndry variable)'

  zclim => SD_FIELD_CLIM

  ilandsea = 1
else if (L_t2m_analysis) then
  zfield => T2M

  itarget = 10
  zobs => OBS_T2M
  iobs_in = n_t2m

  itarget2 = -1
  nullify(zobs2)
  iobs_in2 = -1

  clunits = 'Kelvin  (Celsius)'
  clvar = 'Temperature at 2 meter'
  clvar2 = ' '

  LL_celsius = .true.
  ilandsea = -1
else if (L_rh2m_analysis) then
  zfield => RH2M

  itarget = 7
  zobs => OBS_RH2M
  iobs_in = n_rh2m

  itarget2 = 10
  zobs2 => OBS_T2M
  iobs_in2 = n_t2m

  clunits = 'percent (%)'
  clvar = 'Relative humidity at 2 meter (derived from T & TD)'
  clvar2 = 'Temperature at 2 meter (2ndry variable)'
  ilandsea = -1
else
  return
endif

zanfield => zfield

if (L_snow_analysis) then
  write(clmethod,'(a,f5.0,a)')&
   &'Cressman analysis with one scan; influence radius = ',&
   &RMSNDS(1)*0.001_JPRB,' km'
else if (L_t2m_analysis .or. L_rh2m_analysis) then
  if (L_OI) then
    write(clmethod,'(a,f5.0,a)')&
     &'Pointwise O/I-scheme: influence radius = ',&
     &SCAN_RAD_2M(1)*0.001_JPRB,' km'
  else
    write(clmethod,'(a,i3,a,4f5.0)')&
     &'Cressman analysis with ',nmaxscan,&
     &' scans over [km] ',&
     &(SCAN_RAD_2M(j)*0.001_JPRB,j=1,nmaxscan)
  endif
endif


!--   Find out how many obs. of particular variable no. there were originally


iobs_orig = size(zobs,dim=2)
irej = iobs_orig - iobs_in

if (iobs_in2 >= 0) then
  iobs_orig2 = size(zobs2,dim=2)
  irej2 = iobs_orig2 - iobs_in2
else
  irej2 = 0
endif


!--   Make sure that zobs-array is sorted correctly


call KEYSORT(irc, zobs, iobs_orig, key=jpraw_refcoord, transposed=.TRUE.)


!--   Calculate MIN & MAX and location of the analysis field


imin = minloc(zfield)
imax = maxloc(zfield)
j = imin(1)
zminfld(1) = zfield(j)
zminlatlon(:,1) = RLATLON(:,j)
j = imax(1)
zmaxfld(1) = zfield(j)
zmaxlatlon(:,1) = RLATLON(:,j)


!--   Calculate bias & rms departures, min & max f.g. and 
!     no. active obs involved w.r.t. analysis field

CALL biasrms(zobs, iobs_in, zfield,&
     &zbias(1), zstdev(1), zrms(1), &
     &zmindep(1), zmaxdep(1),&
     &zminfg(1), zmaxfg(1),&
     &zmedian(1),&
     &iobs_out(1))


!--   Calculate analysis departures


CALL SCAN_OBS('INTERPOLATION',&
     &zfield, &
     &ilandsea, jpraw_an_depar,&
     &.false., .false.)


!**   Write geostationary files for use by MetView
!     Only the obs. in the active set are written


if (L_geo) then
  call PRINT_GEO(KOUT,&
   &'OBS_ALTITUDES.geo', &
   &'STATION ALTITUDES', 'ALT',&
   &OBS_RAWTABLE, nraw_obs,&
   &-1, -1, -1)

  if (L_snow_analysis) then

    call PRINT_GEO(KOUT,&
     &'SNOW_DEPTH_OBS.geo', &
     &'SNOW DEPTH OBSERVATIONS', 'VAR1',&
     &OBS_RAWTABLE, n_sdepth,&
     &NVNUMB(25), NSYNOP, -1)
    call PRINT_GEO(KOUT,&
     &'SNOW_FALL_OBS.geo', &
     &'SNOW FALL OBSERVATIONS', 'VAR1',&
     &OBS_RAWTABLE, n_sfall,&
     &NVNUMB(46), NSYNOP, -1)
    call PRINT_GEO(KOUT,&
     &'RAIN_LIQUID_PART_OBS.geo', &
     &'RAIN LIQUID PART', 'VAR3',&
     &OBS_RAWTABLE, n_sfall,&
     &NVNUMB(46), NSYNOP, -1)
    call PRINT_GEO(KOUT,&
     &'T2M_OBS.geo', &
     &'2 meter TEMPERATURE OBSERVATIONS [in C]', 'VAR4',&
     &OBS_RAWTABLE,  n_sfall,&
     &NVNUMB(46), NSYNOP, -1,&
     &z1, -r_RKELVN)
    call PRINT_GEO(KOUT,&
     &'SNOW_DEPTH_FG_DEPAR.geo', &
     &'SNOW DEPTH FIRST GUESS DEPARTURES', 'DEPAR',&
     &OBS_RAWTABLE, n_sdepth,&
     &NVNUMB(25), NSYNOP, -1)
    call PRINT_GEO(KOUT,&
     &'SNOW_DEPTH_AN_DEPAR.geo', &
     &'SNOW DEPTH ANALYSIS DEPARTURES', 'AN_DEPAR',&
     &OBS_RAWTABLE, n_sdepth,&
     &NVNUMB(25), NSYNOP, -1)

  else if (L_t2m_analysis) then

    call PRINT_GEO(KOUT,&
     &'T2M_OBS.geo', &
     &'2 meter TEMPERATURE OBSERVATIONS [in C]', 'VAR1',&
     &OBS_RAWTABLE, n_t2m,&
     &NVNUMB(10), -1, -1,&
     &z1, -r_RKELVN)
    call PRINT_GEO(KOUT,&
     &'T2M_FG_DEPAR.geo', &
     &'2 meter TEMPERATURE FIRST GUESS DEPARTURES', 'DEPAR',&
     &OBS_RAWTABLE, n_t2m,&
     &NVNUMB(10), -1, -1)
    call PRINT_GEO(KOUT,&
     &'T2M_AN_DEPAR.geo', &
     &'2 meter TEMPERATURE ANALYSIS DEPARTURES', 'AN_DEPAR',&
     &OBS_RAWTABLE, n_t2m,&
     &NVNUMB(10), -1, -1)

  else if (L_rh2m_analysis) then

    call PRINT_GEO(KOUT,&
     &'RH2M_OBS.geo', &
     &'2 meter RELATIVE HUMIDITY OBSERVATIONS', 'VAR1',&
     &OBS_RAWTABLE, n_rh2m,&
     &NVNUMB(7), -1, -1)
    call PRINT_GEO(KOUT,&
     &'T2M_OBS.geo', &
     &'2 meter TEMPERATURE OBSERVATIONS [in C]', 'VAR2',&
     &OBS_RAWTABLE, n_t2m,&
     &NVNUMB(7), -1, -1,&
     &z1, -r_RKELVN)
    call PRINT_GEO(KOUT,&
     &'TD2M_OBS.geo', &
     &'2 meter DEW POINT OBSERVATIONS [in C]', 'VAR3',&
     &OBS_RAWTABLE, n_t2m,&
     &NVNUMB(7), -1, -1,&
     &z1, -r_RKELVN)
    call PRINT_GEO(KOUT,&
     &'RH2M_FG_DEPAR.geo', &
     &'2 meter REL. HUMID. FIRST GUESS DEPARTURES', 'DEPAR',&
     &OBS_RAWTABLE, n_rh2m,&
     &NVNUMB(7), -1, -1)
    call PRINT_GEO(KOUT,&
     &'RH2M_FG_DEPAR.geo', &
     &'2 meter REL. HUMID. ANALYSIS DEPARTURES', 'AN_DEPAR',&
     &OBS_RAWTABLE, n_rh2m,&
     &NVNUMB(7), -1, -1)

  endif
endif


!**   W.r.t. First Guess field


if (L_rh2m_analysis) then
!--   Since FG_INPUT_FIELD contains T2M, not RH2M, we have to regenerate
!     the initial RH2M FG_INPUT_FIELD !
  allocate(ztmpfield(size(FG_INPUT_FIELD)))
  do j=1,size(RH2M)
    ztmpfield(j) = 100D0*(FOEEWMO(TD2M(j)) / FOEEWMO(T2M(j)))
  enddo
  zfield => ztmpfield
else
  zfield => FG_INPUT_FIELD
endif

zfgfield => zfield


!--   Calculate RMS of the total increment (an-fg) at thge grid point
!     Take into account only non-zero increments


irmscnt = 0
zrmsfld = 0

j = 0
do jlat = 1,NDGL
  i_grid_ptr = NLAT_PTR(jlat)
  do jlon = 1,NLOEN(jlat)
    jj = i_grid_ptr + jlon
    ztmp = zanfield(jj) - zfgfield(jj)
    if (ztmp /= 0) then
      irmscnt = irmscnt + 1
      zrmsfld = zrmsfld + ztmp ** 2
    endif
  enddo
  j = j + NLOEN(jlat)
enddo

if (irmscnt > 0) then
  zrmsfld = sqrt(zrmsfld/irmscnt)
endif


!--   Calculate MIN & MAX and location of the first guess field


imin = minloc(zfield)
imax = maxloc(zfield)
j = imin(1)
zminfld(2) = zfield(j)
zminlatlon(:,2) = RLATLON(:,j)
j = imax(1)
zmaxfld(2) = zfield(j)
zmaxlatlon(:,2) = RLATLON(:,j)


!--   Calculate bias & rms departures, min & max f.g. and 
!     no. active obs involved w.r.t. f.g. field

CALL biasrms(zobs, iobs_in, zfield,&
     &zbias(2), zstdev(2), zrms(2), &
     &zmindep(2), zmaxdep(2),&
     &zminfg(2), zmaxfg(2),&
     &zmedian(2),&
     &iobs_out(2))


!**   Free memory


if (allocated(ztmpfield)) deallocate(ztmpfield)


!--   Calculate MIN & MAX and location of each increment field


LOOP: do jscan=0,nmaxscan
  jj = nmaxscan - jscan + 1

  if (L_OI .or. L_snow_analysis) then
    zfield => RINCR
    jj = 3
  else
    if (jj > nmaxscan) then
      zfield => TOTALINCR
    else
      zfield => SAVEINC(:,jj)
    endif
    jj = 3 + jscan
  endif

  imin = minloc(zfield)
  imax = maxloc(zfield)
  j = imin(1)
  zminfld(jj) = zfield(j)
  zminlatlon(:,jj) = RLATLON(:,j)
  j = imax(1)
  zmaxfld(jj) = zfield(j)
  zmaxlatlon(:,jj) = RLATLON(:,j)

  if (L_OI .or. L_snow_analysis) exit LOOP
enddo LOOP


!--   Handle climate, if available


if (associated(zclim)) then


!--   Calculate MIN & MAX and location of the climate minus analysis -field


  allocate(ztmpfield(size(zclim)))
  ztmpfield(:) = zclim(:) - zfield(:)

  imin = minloc(ztmpfield)
  imax = maxloc(ztmpfield)
  j = imin(1)
  zminfld(0) = ztmpfield(j)
  zminlatlon(:,0) = RLATLON(:,j)
  j = imax(1)
  zmaxfld(0) = ztmpfield(j)
  zmaxlatlon(:,0) = RLATLON(:,j)

  deallocate(ztmpfield)
endif


!**   Print the actual summary


iout = KOUT

1000 format(//,&
     &1x,100('*'),//,&
     &10x,'S u m m a r y  of  ',a,'   A n a l y s i s',//,&
     &1x,100('*'),/)

1100 format(10x,a)

1101 format(10x,'Ice formation over sea is ',a)

1102 format(10x,'No. of closest obs. to grid points used in O/I-calc : ',i10, &
 &a)
1103 format(10x,'No. of closest obs. to grid points used in O/I-calc : ',a)

1104 format(&
     &10x,'Variable name   : ',a/&
     &10x,'Variable number : NVNUMB(',i2,') = ',i3/&
     &10x,'No. of observations picked from the CMA-file : ',i10/&
     &10x,'   Active no. of obs. at the end of analysis : ',i10/&
     &10x,'          Total no. of rejected observations : ',i10)

1105 format(&
     &10x,'Model resolution (NDLON x NDGL): ',i4,' x',i4/&
     &10x,'There are ',i10,' grid points over ',a/&
     &10x,'Observation area :  LAT=[',f7.2,' ..',f7.2,']'/&
     &10x,'                    LON=[',f7.2,' ..',f7.2,']')

1997 continue

if (L_snow_analysis) then
  write(iout,1000) 'S n o w   S u r f a c e'
else if (L_t2m_analysis) then
  write(iout,1000) '2 meter  T e m p e r a t u r e'
else if (L_rh2m_analysis) then
  write(iout,1000) '2 meter  R e l a t i v e   H u m i d i t y'
endif

write(iout,1100) trim(clmethod)

write(iout,1104)trim(clvar),itarget, NVNUMB(itarget),iobs_orig, iobs_in, irej

if (iobs_in2 >= 0) then
  write(iout,1104)&
   &trim(clvar2),&
   &itarget2, NVNUMB(itarget2),&
   &iobs_orig2, iobs_in2, irej2
endif

write(iout,1105)&
     &NDLON, NDGL, nlen_one_field, clgrid,&
     &OBSLAT,OBNLAT,OBWLON,OBELON

if (L_t2m_analysis .or. L_rh2m_analysis) then
  if (L_makeice) then
    write(iout,1101) 'ON'
  else
    write(iout,1101) 'OFF'
  endif
endif

if (L_OI) then
  if (N_OISET < 0) then
    write(iout,1103) 'ALL (within infl. radius)'
  else
    write(iout,1102) N_OISET,' (max)'
  endif
endif

1200 format(&
     &10x,'No. of obs. used in depart. BIAS & RMS calc. : '&
     &,i10,'  (',a,')'/&
     &10x,'  Units used : ',a/&
     &10x,'  Bias   =',f10.3,', RMS',a,'=',f10.3/&
     &10x,'  Median =',f10.3,',     Stdev =',f10.3)
1201 format(&
     &10x,'   SigmaB, Sigma0 = ',2f10.3/&
     &10x,'   sqrt(SigmaB^2 + SigmaO^2) =',f10.3)
1202 format(10x,'    Departure max = ',f10.3,', min = ',f10.3)
1203 format(10x,'      Interp. max = ',f10.3,', min = ',f10.3,:,a)
1204 format(10x,'  RMS',a,' - RMS',a,' = ',f10.3)
1205 format(10x,'  RMS',a,' = ',f10.3,' over ',i10,' grid points')

!--   1 = Analysis
!--   2 = First Guess

do j=1,2
  write(iout,1200)&
   &iobs_out(j), trim(cltype(j)),&
   &clunits,&
   &zbias(j), clrms(j), zrms(j),&
   &zmedian(j), zstdev(j)
  write(iout,1202) zmaxdep(j), zmindep(j)
  if (j == 1.and. L_OI) then
    write(iout,1201) sigmaB, sigmaO, sqrt(sigmaB**2+sigmaO**2)
  endif
  write(iout,1203) zmaxfg(j), zminfg(j)
  if (LL_celsius) then
    write(iout,1203) zmaxfg(j)-r_RKELVN, zminfg(j)-r_RKELVN, ' (Celsius)'
  endif
  if (j == 2) then
    write(iout,1204) clrms(2),clrms(1),zrms(2)-zrms(1)
  endif
enddo

1300 format(&
     &10x,'Maximum and minimum field values & locations (',a,')'/&
     &10x,'  Maximum ',f10.3,' at (LAT,LON)=(',f7.2,',',f7.2,')'/&
     &10x,'  Minimum ',f10.3,' at (LAT,LON)=(',f7.2,',',f7.2,')')

1301 format(&
     &10x,'Maximum and minimum field values & locations (',a,')'/&
     &10x,'  Maximum ',f10.3,' (',f10.3,'C)',&
     &' at (LAT,LON)=(',f7.2,',',f7.2,')'/&
     &10x,'  Minimum ',f10.3,' (',f10.3,'C)',&
     &' at (LAT,LON)=(',f7.2,',',f7.2,')')

!--   1 = Analysis
!--   2 = First Guess
!--   3 = Total increment 
!     The following are for Cressman-scheme, and only when nmaxscan > 1
!--   3 + 1        = Increment#<nmaxscan> (last inc)
!     ...
!--   3 + nmaxscan = Increment#1 (first inc)

jj = 3 + nmaxscan
if (nmaxscan == 1) jj = 3

do j=1,jj
  if (LL_celsius .and. j <= 2) then
    write(iout,1301) trim(cltype(j)),&
     &zmaxfld(j), zmaxfld(j)-r_RKELVN, zmaxlatlon(:,j),&
     &zminfld(j), zminfld(j)-r_RKELVN, zminlatlon(:,j)
  else
    write(iout,1300) trim(cltype(j)),&
     &zmaxfld(j), zmaxlatlon(:,j),&
     &zminfld(j), zminlatlon(:,j)
  endif
  if (j == 3) then
    write(iout,1205) clrms(3),zrmsfld,irmscnt
  endif
enddo

!--   0 = Climate minus analysis (if applicable)

if (associated(zclim)) then
  j = 0
  write(iout,1300) trim(cltype(j)),&
   &zmaxfld(j), zmaxlatlon(:,j),&
   &zminfld(j), zminlatlon(:,j)
endif

!disable    write(iout,'(10x,a,i3)') 'No. of processors used : ',mpcom_nproc

write(iout,'(//)')

if (present(KOUT2nd)) then
  if (iout == KOUT2nd) goto 9999
  iout = KOUT2nd
  goto 1997
endif

9999 continue

END SUBROUTINE print_summary
