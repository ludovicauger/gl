SUBROUTINE SUCSNW(PMSCAN,KVARNO,PMXHDF,KLEN,kpdep, LD_ignore_lsmask)

#include "tsmbkind.h"

USE NMBRING  , ONLY : NVNUMB
USE PAROBS
USE COMOBS   , ONLY : N_SDEPTH ,N_SFALL  ,N_T2M    ,N_RH2M   ,&
            &OBS_SDEPTH,OBS_SFALL,OBS_T2M ,OBS_RH2M
USE COMRES   , ONLY : NDGL     ,NDLON    ,NLOEN    ,NLAT_PTR ,ARESOL
USE YOMARRAYS, ONLY : LSMASK_ADJ,LSMASK   ,INDEXV   ,ALAT     ,&
            &RLATLON  ,OROGRAPHY,T2M      ,RH2M     ,SD_FIELD ,&
            &RINCR
USE COMPHY   , ONLY : RDIANS   ,RDTODG   ,R_REARTH ,R_REARTH
USE YOMSSA   , ONLY : L_FIELD_PRINT,L_SNOW_ANALYSIS,&
            &L_T2M_ANALYSIS,L_RH2M_ANALYSIS,&
            &RH2M_MAX, RH2M_MIN
USE YOMNUMC
use yomiod, only : nout, nstderr

IMPLICIT NONE

INTEGER_M, intent(in) :: KVARNO, KLEN, kpdep
REAL_B,    intent(in) :: PMSCAN, PMXHDF
logical, intent(in) :: LD_ignore_lsmask

!**   SUBROUTINE SUCSNW - SNOW ANALYSIS SCAN

!     D. VASILJEVIC     ECMWF     12/10/87
!     S. SAARINEN       ECMWF      5/12/95 (partially rewritten)

!**   PURPOSE
!     -------

!        SUCCESSIVE CORRECTION ANALYSIS SCAN FOR SNOW

!**   METHOD
!     ------

!        FOR ALL GRID POINTS CALCULATE SCAN INCREMENT THROUGH A FORMULA:

!                                      N
!                                      __
!                                     \   W * D
!                                     /__  I   I
!                                     I=1
!              I(SCAN)=I(SCAN-1) +   --------
!                                       X

!     WHERE I       =  INCREMENT (I(0)=0)
!           KSCAN   =  SCAN NUMBER
!           W       =  WEIGHT
!           D       =  DEPARTURE
!           X       =  DENOMINATOR
!                                        N
!                                        __
!                                       \   W   +  1  ; SNOW DEPTH ANAL.
!                                       /__  I          WITH FIRST GUESS
!                                       I=1

!           X       =
!                                        N              SNOW FALL ANAL.
!                                        __             AND SNOW DEPTH
!                                       \   W         ; ANAL WITHOUT
!                                       /__  I          WITHOUT FIRST
!                                       I=1             GUESS

!        WEIGHTS CAN ACTUALLY BE CALCULATED AS:

!              W = H * V

!     WHERE H = HORIZONTAL PART OF WEIGHT FUNCTION [=H(DIST)]
!           V = VERTICAL PART OF WEIGHT FUNCTION [=H(DZ,...)]

!     AT THE MOMENT V IS:

!           V=V(DZ)

!**   INTERFACE
!     ---------

!        CALL SUCSNW(KSCAN,PMSCAN,KVARNO,PMXHDF)
!     WHERE KSCAN  = SCAN NUMBER
!           PMSCAN = SCAN RADIUS IN M
!           KVARNO = VARIABLE NUMBER
!           PMXHDF = MAX. HEIGHT DIFFERENCE

!        SUCSNW IS CALLED FROM SNWANL

!**   EXTERNALS
!     ---------

!        CORWHD - DISTANCE AND  HORIZONTAL PART OF WEIGHT FUNCTION
!        CORWVZ - HEIGHT DIFF. AND  VERTICAL PART OF WEIGHT FUNCTION

!**   HISTORY
!     -------

!     AT910917 - USE REDUCED GAUSSIAN GRID
!     DV900928 - TO FIX UNDEFINED VARIABLES (UNICOS)
!     DV891113 - USE OF 2X2 NMC SST ANALYSIS
!-----------------------------------------------------------------------


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "calc_distance.h"
#include "latband.h"
#include "corwvz.h"
#include "corwhd.h"
#include "calc_trigs.h"
#include "print_infl_obs.h"
END INTERFACE

#include "mp.h"

INTEGER_M :: imyproc, inproc
INTEGER_M :: JLAT, JLON, j, jj, i_have_snow
INTEGER_M :: JMIN_LON, JMAX_LON
INTEGER_M :: i_grid_ptr, i_grid_curlat, IDEP_OBS_len
INTEGER_M :: ISOUTH, INORTH
REAL_B :: ZGROWTH, ZW_ALL, ZW_ALL_NZDEP, ZSNWPR
REAL_B :: ZLAT, ZLON
REAL_B :: z_new_grid_value
REAL_B :: ZCOSLAT, ZSINLAT, ZRESOL, ZCOSLON, ZSINLON
REAL_B :: ZMODOR, ZINC, ZDANGLE_LAT, ZDANGLE_LON
REAL_B :: ZMIN_LAT, ZMAX_LAT
REAL_B :: ZMIN_LON, ZMAX_LON
REAL_B :: ZWEST, ZEAST, ZSOUTH, ZNORTH
REAL_B, parameter :: eps = 1D-10

!**   Automatic arrays
REAL_B :: ZDIST(KLEN,mpcom_nproc), ZWEIGHT(KLEN,mpcom_nproc)
REAL_B ::&
        &ZALT(KLEN),&
        &ZOBSLAT(1,KLEN),&
        &ZOBSLON(KLEN),&
        &ZVAR(KLEN),&
        &ZDEPAR(KLEN),&
        &ZTRIG(KLEN,4)
INTEGER_M :: iland_obs(KLEN), ilsmask
INTEGER_M :: IDEP_OBS(KLEN,mpcom_nproc)
INTEGER_M :: infl_obs(1:NDLON,mpcom_nproc)
INTEGER_M :: infl_lon, infl_obs_maxloc(1)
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

!        1.       SNOW SUCCESIVE CORRECTION ANALYSIS SCAN
!                 ---------------------------------------

1 CONTINUE

!*          1.1   SCAN CONSTANTS

110 CONTINUE

zscan = PMSCAN/r_REARTH
ZDANGLE_LAT =  zscan * RDTODG
ZSNWPR = 0

write(NOUT,*)'SUCSNW: Scan radius =',PMSCAN,' meters'
write(NOUT,*)'        ZDANGLE_LAT =',ZDANGLE_LAT,' degrees'
write(NOUT,*)'              zscan =',zscan,' radians'

if (KVARNO == NVNUMB(25)) then ! Snow depth
  zobs => OBS_SDEPTH
  ipval => n_sdepth
  clname = 'snow depth'
else if (KVARNO == NVNUMB(46)) then ! Snowfall
  zobs => OBS_SFALL
  ipval => n_sfall
  clname = 'snowfall'
else if (KVARNO == NVNUMB(10)) then ! T2M
  zobs => OBS_T2M
  ipval => n_t2m
  clname = '2 meter temperature'
else if (KVARNO == NVNUMB(7)) then ! RH2M
  zobs => OBS_RH2M
  ipval => n_rh2m
  clname = '2 meter relative humidity'
else
  WRITE(NSTDERR,*)'SUCSNW: Unsupported variable #',KVARNO
  WRITE(NSTDERR,*)' Must be one of NVNUMB(25) = ',NVNUMB(25)
  WRITE(NSTDERR,*)'             or NVNUMB(46) = ',NVNUMB(46)
  WRITE(NSTDERR,*)'             or NVNUMB(10) = ',NVNUMB(10)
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
  if (L_snow_analysis) then
    write (nout,200) zobslat(1,j),zobslon(j),0,0,0,zvar(j),zdepar(j)
  endif
enddo
200 format (2(1x,f15.5),3(1x,i2),2(1x,f15.5))

call CALC_TRIGS(zobs, ZTRIG, KLEN)

!     Note: ZOBSLAT-ARRAY IS SORTED FROM SOUTH TO NORTH POLE

! Initialize latitudes to absurde values, when there is no data, to guarantee a clean abort
if (klen<1) then
  ZMIN_LAT=1e20
  ZMAX_LAT=-1e20
else
  ZMIN_LAT = ZOBSLAT(1,1)
  ZMAX_LAT = ZOBSLAT(1,KLEN)
endif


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
!disable&        local(ZINC,zavg_infl_obs,infl_obs_maxloc,ZMODOR),
!disable&        local(z_new_grid_value,ZDEPAR),
!disable&        local(t1,t2),
!disable&        local(ZW_ALL, i_have_snow, ZW_ALL_NZDEP, ZSNWPR,j,jj),
!disable&        shared(infl_obs,IDEP_OBS,ZDIST,ZWEIGHT,istat)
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
    IF ( L_snow_analysis .and. .not. LSMASK(i_grid_ptr) )cycle LON_LOOP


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


!                Avoid single (or less) OBS. within influence radius
!                (valid only in Snow Analysis)

    infl_obs(JLON,imyproc) = IDEP_OBS_len
    if (IDEP_OBS_len < 1) cycle LON_LOOP
    if (L_snow_analysis .and. IDEP_OBS_len <= 1) cycle LON_LOOP

!*          1.4.1 HORIZONTAL PART


    141 CONTINUE
    CALL CORWHD(PMSCAN, ZDIST(:,imyproc),IDEP_OBS_len, ZWEIGHT(:,imyproc))


!*          1.4.2 VERTICAL PART AS A FUNCTION OF HEIGHT DIFFERENCE

    142 CONTINUE
    ZMODOR  = OROGRAPHY(i_grid_ptr)

    if (L_snow_analysis) then
      CALL CORWVZ(PMXHDF,ZMODOR, ZALT, ZDEPAR,&
       &IDEP_OBS(:,imyproc), IDEP_OBS_len, &
       &ZWEIGHT(:,imyproc))
    endif



!*          1.5   SUM UP CONTRIBUTIONS AND WEIGHTS
!                 IF SUM OF WEIGHTS ARE PRACTICALLY ZERO ==> UPDATE IS ZERO

    150 CONTINUE
    ZW_ALL = 0
    do j=1,IDEP_OBS_len
      ZW_ALL = ZW_ALL + ZWEIGHT(j,imyproc)
    enddo

    IF (ZW_ALL <= eps) cycle LON_LOOP

    if (L_snow_analysis) then

!*          1.5.1 CHECK # of OBS. REPORTING SNOW AT ALL

      i_have_snow = 0
      do j=1,IDEP_OBS_len
        if (ZWEIGHT(j,imyproc) > 0) i_have_snow = i_have_snow + 1
      enddo

      if (i_have_snow <= 1) cycle LON_LOOP
    endif

    160 continue
    ZINC = 0
    do j=1,IDEP_OBS_len
      jj = IDEP_OBS(j, imyproc)
      ZINC = ZINC + ZWEIGHT(j,imyproc) * ZDEPAR(jj)
    enddo

    if ( L_snow_analysis .and. KVARNO == NVNUMB(25)) then
!---  Snow depth increment

!*             CALCULATE SNOW PRESENCE (DEPTH DEPARTURE > 0)

      ZW_ALL_NZDEP = 0
      do j=1,IDEP_OBS_len
        jj = IDEP_OBS(j, imyproc)
        if (ZDEPAR(jj) > 0) then
          ZW_ALL_NZDEP = ZW_ALL_NZDEP + ZWEIGHT(j,imyproc)
        endif
      enddo

      ZSNWPR = ZW_ALL_NZDEP/ZW_ALL
      if (SD_FIELD(i_grid_ptr) > 0.or. ZSNWPR > _HALF_) then
        ZINC = ZINC / (ZW_ALL + 1)
        RINCR(i_grid_ptr) = ZINC
        INDEXV(i_grid_ptr) = KVARNO
      endif

    else if ( L_snow_analysis .and. KVARNO == NVNUMB(46)) then
!---  Snowfall increment
      ZINC              = (ZINC / ZW_ALL)
      RINCR(i_grid_ptr) = max(_ZERO_,ZINC)
      INDEXV(i_grid_ptr) = KVARNO

    else if ( L_t2m_analysis .and.KVARNO == NVNUMB(10)) then
!--   2 meter temperature increment
      ZINC              = ZINC / (ZW_ALL + 1)
      RINCR(i_grid_ptr) = ZINC
      INDEXV(i_grid_ptr) = KVARNO

    else if ( L_rh2m_analysis .and.KVARNO == NVNUMB(7)) then
!--   2 meter relative humidity increment
      ZINC              = ZINC / (ZW_ALL + 1)
      z_new_grid_value  = RH2M(i_grid_ptr) + ZINC

      if ( z_new_grid_value < RH2M_MIN .or.&
       &z_new_grid_value > RH2M_MAX) then

!--   Correct the 2 meter relative humidity increment
        z_new_grid_value = max(RH2M_MIN,min(z_new_grid_value,RH2M_MAX))
        ZINC = z_new_grid_value - RH2M(i_grid_ptr)
      endif

      RINCR(i_grid_ptr) = ZINC
      INDEXV(i_grid_ptr) = KVARNO

    endif


!**   Print obs. for this GRID-point; But only if requested and if "touched"

    if (L_field_print) then
      if (INDEXV(i_grid_ptr) == KVARNO) then
!disable                call mp_setlock()
        call print_infl_obs(&
         &NOUT, i_grid_ptr, KVARNO, &
         &ZLAT, ZLON, ZRESOL, ZMODOR,&
         &PMSCAN, PMXHDF, ZSNWPR, ZW_ALL,&
         &IDEP_OBS(:,imyproc), IDEP_OBS_len,&
         &ZWEIGHT(:,imyproc), ZDIST(:,imyproc), &
         &ZVAR, ZDEPAR, ZALT, zobs)
!disable                call mp_unsetlock()
      endif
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
     &'SUCSNW: Total # of updated/touched increment points ',&
     &count(INDEXV(:) == KVARNO),' out of ',&
     &sum(NLOEN(1:NDGL)),' possible'

END SUBROUTINE SUCSNW
