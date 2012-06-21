SUBROUTINE OIUPD(PMSCAN,KVARNO,PMXHDF,KLEN, kpdep, LD_ignore_lsmask)

#include "tsmbkind.h"

USE NMBRING  , ONLY : NVNUMB
USE PAROBS
USE COMOBS   , ONLY : N_T2M    ,N_RH2M,   OBS_T2M  ,OBS_RH2M
USE COMRES   , ONLY : NDGL     ,NDLON    ,NLOEN    ,NLAT_PTR ,ARESOL
USE YOMARRAYS, ONLY : LSMASK_ADJ,INDEXV   ,ALAT     ,RLATLON  ,&
            &OROGRAPHY,T2M      ,RH2M     ,RINCR
USE COMPHY   , ONLY : RDIANS   ,RDTODG   ,R_REARTH ,R_REARTH
USE YOMSSA   , ONLY : N_OISET  ,L_T2M_ANALYSIS,L_RH2M_ANALYSIS,&
            &RH2M_MAX, RH2M_MIN
USE YOMNUMC
use yomiod, only : nout, nstderr
use yomoml


IMPLICIT NONE

REAL_B,    intent(in) :: PMSCAN,PMXHDF
INTEGER_M, intent(in) :: KVARNO, KLEN, kpdep
logical, intent(in) :: LD_ignore_lsmask

!-----------------------------------------------------------------------


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "calc_distance.h"
#include "latband.h"
#include "corwhd.h"
#include "calc_trigs.h"
#include "oiset.h"
#include "oiinc.h"
END INTERFACE

#include "mp.h"

INTEGER_M :: imyproc, inproc
INTEGER_M :: JLAT, JLON, j
INTEGER_M :: JMIN_LON, JMAX_LON, idim
INTEGER_M :: i_grid_ptr, i_grid_curlat, IDEP_OBS_len
INTEGER_M :: ISOUTH, INORTH, ICOUNT
REAL_B :: ZLAT, ZLON
REAL_B :: z_new_grid_value
REAL_B :: ZCOSLAT, ZSINLAT, ZRESOL, ZCOSLON, ZSINLON
REAL_B :: ZMODOR, ZINC, ZDANGLE_LAT, ZDANGLE_LON
REAL_B :: ZMIN_LAT, ZMAX_LAT
REAL_B :: ZMIN_LON, ZMAX_LON
REAL_B :: ZWEST, ZEAST, ZSOUTH, ZNORTH
REAL_B, parameter :: eps = 1D-10
!**   Automatic arrays
REAL_B :: ZDIST(KLEN,mpcom_nproc)
REAL_B ::&
        &ZALT(KLEN),&
        &ZOBSLAT(1,KLEN),&
        &ZOBSLON(KLEN),&
        &ZVAR(KLEN),&
        &ZDEPAR(KLEN),&
        &ZTRIG(KLEN,4)
INTEGER_M :: IDEP_OBS(KLEN,mpcom_nproc)
INTEGER_M :: infl_obs(1:NDLON,mpcom_nproc)
INTEGER_M :: infl_lon, infl_obs_maxloc(1)
INTEGER_M :: iland_obs(KLEN), ilsmask
REAL_B ::    zavg_infl_obs, zscan
REAL_B, pointer :: zobs(:,:)
INTEGER_M, pointer :: ipval
character(len=40) clname
INTEGER_M :: istat(2,mpcom_nproc)

#include "stmfunc.h"

!-----------------------------------------------------------------------
!**   Timer
INTEGER_M :: t1, t2, iusrcl
external iusrcl
REAL_B :: tdelta


!-----------------------------------------------------------------------

1 CONTINUE

!*          1.1   SCAN CONSTANTS

110 CONTINUE

zscan = PMSCAN/r_REARTH
ZDANGLE_LAT =  zscan * RDTODG

write(NOUT,*)'OIUPD: Scan radius =',PMSCAN,' meters'
write(NOUT,*)'       ZDANGLE_LAT =',ZDANGLE_LAT,' degrees'
write(NOUT,*)'             zscan =',zscan,' radians'

if (KVARNO == NVNUMB(10)) then ! T2M
  zobs => OBS_T2M
  ipval => n_t2m
  clname = '2 meter temperature'
else if (KVARNO == NVNUMB(7)) then ! RH2M
  zobs => OBS_RH2M
  ipval => n_rh2m
  clname = '2 meter relative humidity'
else
  WRITE(NSTDERR,*)'OIUPD: Unsupported variable #',KVARNO
  WRITE(NSTDERR,*)' Must be one or NVNUMB(10) = ',NVNUMB(10)
  WRITE(NSTDERR,*)'             or NVNUMB( 7) = ',NVNUMB( 7)
  call ENDRUN
endif

write(NOUT,*)'        For '//trim(adjustl(clname))//&
     &': Lengths=',&
     &KLEN,ipval,size(zobs,dim=2)

do j=1,KLEN
  ZOBSLAT(1,j) = zobs(jpraw_lat,j)
  ZOBSLON(j) = mod(zobs(jpraw_lon,j) + 360D0, 360D0)
  ZALT(j) = zobs(jpraw_alt,j)
  ZVAR(j) = zobs(jpraw_var1,j)
  ZDEPAR(j) = zobs(kpdep,j)
  iland_obs(j) = IGET_LANDOBS_FLAG(zobs(jpraw_rdbflags, j))
enddo

call CALC_TRIGS(zobs, ZTRIG, KLEN)

!     Note: ZOBSLAT-ARRAY IS SORTED FROM SOUTH TO NORTH POLE

ZMIN_LAT = ZOBSLAT(1,1)
ZMAX_LAT = ZOBSLAT(1,KLEN)


!*          1.2   START UP LOOP OVER MODEL LATITUDES
!                 - - - - - - - - - - - - - - - - - -


120 CONTINUE
inproc  = mpcom_nproc

WRITE(NOUT,*)'>>> No. of processors (inproc) = ',inproc

istat(:,:) = 0

call flush(NOUT)

!disabledoacross mp_schedtype=runtime,
!disable&        lastlocal(JLAT),
!disable&        local(JLON,ZLAT,ZLON,ISOUTH,INORTH),
!disable&        local(ZCOSLAT,ZSINLAT,ZRESOL,ZNORTH,ZSOUTH,ZDANGLE_LON),
!disable&        local(ZWEST,ZEAST,ZMIN_LON,ZMAX_LON,JMIN_LON,JMAX_LON),
!disable&        local(infl_lon,i_grid_ptr,i_grid_curlat,imyproc),
!disable&        local(ZCOSLON,ZSINLON,ilsmask,IDEP_OBS_len),
!disable&        local(idim,ZINC,zavg_infl_obs,infl_obs_maxloc,ZMODOR),
!disable&        local(z_new_grid_value,ZDEPAR),
!disable&        local(t1,t2),
!disable&        shared(infl_obs,IDEP_OBS,ZDIST,istat)

LAT_LOOP: DO JLAT = 1,NDGL
  t1 = iusrcl()
  imyproc = mpcom_myproc
  istat(1,imyproc) = istat(1,imyproc) + 1

!**   Get latitude and check whether the processing of this
!     latitude can be skipped immediately


  ZLAT = ALAT(JLAT)
  if (ZLAT+ZDANGLE_LAT < ZMIN_LAT) cycle LAT_LOOP
  if (ZLAT-ZDANGLE_LAT > ZMAX_LAT) cycle LAT_LOOP


!**   Get pointer to the beginning of the current JLAT


  i_grid_curlat = NLAT_PTR(JLAT)


!*          1.2.1 FIND LATITUDE BAND I.E. INDEX RANGE OF ZOBSLAT(1,:)
!                 i.e. THOSE OBS. (LATITUDES) WHICH ARE CANDIDATES
!                 FOR DISTANCE CALCULATION

  121 CONTINUE
  call LATBAND(ZOBSLAT,KLEN,&
   &ZLAT-ZDANGLE_LAT, ZLAT+ZDANGLE_LAT, &
   &ISOUTH, INORTH)

  if (ISOUTH >= INORTH) cycle LAT_LOOP


!*          1.2.2 COS AND SIN OF MODEL LAT.


  122 CONTINUE
  ZCOSLAT = COS(ZLAT*RDIANS)
  ZSINLAT = SIN(ZLAT*RDIANS)


!*          1.2.3 MODEL RESOLUTION IN LONGITUDINAL DIRECTION (DEGREES)


  123 CONTINUE
  ZRESOL = ARESOL(JLAT)


!*          1.3   START UP LOOP OVER MODEL LON. POINTS
!                 - - - - - - - - - - - - - - - - - - -


  130 CONTINUE
  if ( ZLAT + ZDANGLE_LAT >  90.or.ZLAT - ZDANGLE_LAT < -90 ) then

    ZNORTH = 0
    ZSOUTH = 0
    ZDANGLE_LON = 0
    ZWEST = -0.1_JPRB
    ZEAST = 360.1_JPRB

  else

    ZNORTH = r_REARTH * abs(cos((ZLAT + ZDANGLE_LAT)*RDIANS))
    ZSOUTH = r_REARTH * abs(cos((ZLAT - ZDANGLE_LAT)*RDIANS))
    ZDANGLE_LON = (PMSCAN/(max(eps,min(ZSOUTH,ZNORTH)))) * RDTODG

    ZDANGLE_LON = min(ZDANGLE_LON, 360.2_JPRB)

    ZWEST = minval(ZOBSLON(ISOUTH:INORTH))
    ZEAST = maxval(ZOBSLON(ISOUTH:INORTH))
  endif


  ZMIN_LON = ZWEST - ZDANGLE_LON
  ZMAX_LON = ZEAST + ZDANGLE_LON

  if (ZMIN_LON >= 0.and. ZMAX_LON <= 360) then
    JMIN_LON = max(1, 1 + int(ZMIN_LON/ZRESOL))
    JMAX_LON = min(NLOEN(JLAT), 2 + int(ZMAX_LON/ZRESOL))
  else
    JMIN_LON = 1
    JMAX_LON = NLOEN(JLAT)
  endif

  infl_lon = 0
  infl_obs(:,imyproc) = 0

  LON_LOOP: DO JLON = JMIN_LON, JMAX_LON
    i_grid_ptr = i_grid_curlat + JLON

!*          1.3.1 CHECK IF SEA POINT is to be masked


    131 CONTINUE

!*          1.3.2 MODEL LONG. AND COS AND SIN OF MODEL LON.

    132 CONTINUE
    ZLON    = (JLON-1)*ZRESOL
    ZCOSLON = COS(ZLON*RDIANS)
    ZSINLON = SIN(ZLON*RDIANS)


!*          1.4   OBSERVATIONS' DISTANCE, WEIGHTS AND CONTRIBUTIONS
!                 TO THE CURRENT GRID POINT

    140 CONTINUE
    IDEP_OBS_len = 0
    ilsmask = 1
    if (.not. LSMASK_ADJ(i_grid_ptr)) ilsmask = 0

    call CALC_DISTANCE(ZTRIG,zscan,&
     &ZCOSLAT,ZSINLAT,ZCOSLON,ZSINLON,&
     &ISOUTH, INORTH,&
     &ilsmask, iland_obs, LD_ignore_lsmask,&
     &IDEP_OBS(:,imyproc), ZDIST(:,imyproc), &
     &IDEP_OBS_len)

!--   Include only "N_OISET" -closest obs. into the set
    CALL OISET(IDEP_OBS(:,imyproc), ZDIST(:,imyproc),&
     &IDEP_OBS_len, N_OISET)


!                Avoid single (or less) OBS. within influence radius
!                (valid only in Snow Analysis)

    infl_obs(JLON,imyproc) = IDEP_OBS_len

    if (IDEP_OBS_len < 1) cycle LON_LOOP


!*          1.4.1 HORIZONTAL PART


    141 CONTINUE
    idim = IDEP_OBS_len
    idim = idim + mod(idim+1,2)

    CALL OIINC(NOUT, i_grid_ptr, ZTRIG, idim,&
     &IDEP_OBS(:,imyproc), IDEP_OBS_len, &
     &ZDEPAR, ZDIST(:,imyproc), ZINC)


!*          1.4.2 VERTICAL PART AS A FUNCTION OF HEIGHT DIFFERENCE
!                 (NOT USED HERE)

    142 CONTINUE
    ZMODOR  = OROGRAPHY(i_grid_ptr)


!*          1.4.3 STORE INCREMENT

    143 CONTINUE

    if ( L_t2m_analysis .and.KVARNO == NVNUMB(10)) then
!--   2 meter temperature increment
      RINCR(i_grid_ptr) = ZINC
      INDEXV(i_grid_ptr) = KVARNO

    else if ( L_rh2m_analysis .and.KVARNO == NVNUMB(7)) then
!--   2 meter relative humidity increment
      z_new_grid_value  = RH2M(i_grid_ptr) + ZINC

      if ( z_new_grid_value < RH2M_MIN .or.&
       &z_new_grid_value > RH2M_MAX) then
!                  write(NOUT,'(a,2i8,1x,2f8.2,4(1x,f10.4))')
!     $                 ' ##RH2M: jlon, # of dep. obs.=',
!     $                 jlon,IDEP_OBS_len,
!     $                 RLATLON(:,i_grid_ptr), 
!     $                 RH2M(i_grid_ptr), ZINC,
!     $                 z_new_grid_value, RH2M_MAX

!--   Correct the 2 meter relative humidity increment
        z_new_grid_value = max(RH2M_MIN,min(z_new_grid_value,RH2M_MAX))
        ZINC = z_new_grid_value - RH2M(i_grid_ptr)
      endif

      RINCR(i_grid_ptr) = ZINC
      INDEXV(i_grid_ptr) = KVARNO

    endif


!*          1.10  CLOSE LONGITUDE LOOP

    1100 continue
    infl_lon = infl_lon + 1
  enddo LON_LOOP

!*          1.11  INCREMENT GRID FIELD POINTER & CLOSE LATITUDE LOOP

  1110 continue
  2100 format(i3,a,i4,":",f7.2,a,3i5,a,3i4,5f8.2,i5,:,f7.1,i6,2f8.2)

!disable       call mp_setlock()
  if (infl_lon > 0) then
    zavg_infl_obs = sum(infl_obs(:,imyproc))/dble(infl_lon)
    infl_obs_maxloc = maxloc(infl_obs(:,imyproc))
    write(NOUT,2100)&
     &imyproc,&
     &': JLAT=',JLAT,ZLAT,' #/S/N',&
     &INORTH-ISOUTH+1, ISOUTH, INORTH,&
     &' NLOEN=',&
     &NLOEN(JLAT), JMIN_LON, JMAX_LON,&
     &ZMIN_LON, ZMAX_LON, ZDANGLE_LON,&
     &ZWEST, ZEAST,&
     &infl_lon, zavg_infl_obs, &
     &infl_obs(infl_obs_maxloc(1),imyproc),&
     &RLATLON(:, i_grid_curlat + infl_obs_maxloc(1))
  else
    write(NOUT,2100)&
     &imyproc,&
     &': JLAT=',JLAT,ZLAT,' #/S/N',&
     &INORTH-ISOUTH+1, ISOUTH, INORTH,&
     &' NLOEN=',&
     &NLOEN(JLAT), JMIN_LON, JMAX_LON,&
     &ZMIN_LON, ZMAX_LON, ZDANGLE_LON,&
     &ZWEST, ZEAST,&
     &infl_lon
  endif

!disable       if (mpcom_is_master) call flush(NOUT)
!disable       call mp_unsetlock()

  t2 = iusrcl()
  istat(2,imyproc) = istat(2,imyproc) + (t2-t1)
enddo LAT_LOOP

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE

call flush(NOUT)

2200 format(1x,i3,': ',i4,' latitude bands in ',f10.3,' sec.')
write(NOUT,*)'>> Statistics per processor: inproc=',inproc,', NDGL=',NDGL
do j=1,inproc
  tdelta = dble(istat(2,j))*0.001_JPRB
  write(NOUT,2200) j, istat(1,j), tdelta
enddo
tdelta = dble(maxval(istat(2,:)))*0.001_JPRB
write(NOUT,2200) huge(j), sum(istat(1,:)), tdelta

write(NOUT,'(1x,a,i10,a,i10,a,/)')&
     &'OIUPD: Total # of updated/touched increment points ',&
     &count(INDEXV(:) == KVARNO),' out of ',&
     &sum(NLOEN(1:NDGL)),' possible'

END SUBROUTINE OIUPD


