SUBROUTINE ICE_CRESSMAN(PMSCAN,KLEN, LD_ignore_lsmask)

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NDLON    ,NLOEN    ,NLAT_PTR ,&
            &ARESOL
USE YOMARRAYS, ONLY : LSMASK_ADJ,LSMASK   ,INDEXV   ,ALAT     ,&
            &RLATLON  ,OROGRAPHY,T2M      ,RH2M     ,SD_FIELD ,&
            &RINCR
USE COMPHY   , ONLY : RDIANS   ,RDTODG   ,R_REARTH ,R_REARTH
USE YOMNUMC
use yomiod, only : nout, nstderr
use yomssmi_ice   ,only : ssmiobs,jpslon,jpslat,jpsobs,jpsdep

implicit none
INTEGER_M, intent(in) :: KLEN
REAL_B,    intent(in) :: PMSCAN
logical, intent(in) :: LD_ignore_lsmask
! === END OF INTERFACE BLOCK ===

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


INTERFACE
#include "calc_distance.h"
#include "latband.h"
#include "corwvz.h"
#include "corwhd.h"
#include "calc_trigs.h"
#include "print_infl_obs.h"
END INTERFACE

#include "mp.h"

INTEGER_M imyproc, inproc
INTEGER_M JLAT, JLON, j, jj, i_have_snow
INTEGER_M JMIN_LON, JMAX_LON
INTEGER_M i_grid_ptr, i_grid_curlat, IDEP_OBS_len
INTEGER_M ISOUTH, INORTH
REAL_B ZGROWTH, ZW_ALL, ZW_ALL_NZDEP, ZSNWPR
REAL_B ZLAT, ZLON
REAL_B z_new_grid_value
REAL_B ZCOSLAT, ZSINLAT, ZRESOL, ZCOSLON, ZSINLON
REAL_B ZMODOR, ZINC, ZDANGLE_LAT, ZDANGLE_LON
REAL_B ZMIN_LAT, ZMAX_LAT
REAL_B ZMIN_LON, ZMAX_LON
REAL_B ZWEST, ZEAST, ZSOUTH, ZNORTH
REAL_B, parameter :: eps = 1D-10

!**   Automatic arrays
REAL_B ZDIST(KLEN), ZWEIGHT(KLEN)
REAL_B &
        &ZOBSLAT(1,KLEN),&
        &ZOBSLON(KLEN),&
        &ZDEPAR(KLEN),&
        &ZTRIG(KLEN,4)
INTEGER_M iland_obs(KLEN), ilsmask
INTEGER_M IDEP_OBS(KLEN)
INTEGER_M infl_obs(1:NDLON)
INTEGER_M infl_lon, infl_obs_maxloc(1)
REAL_B    zavg_infl_obs, zscan
REAL_B, pointer :: zobs(:,:)
INTEGER_M, pointer :: ipval
character(len=40) clname

#include "stmfunc.h"

!-----------------------------------------------------------------------
!**   Timer
INTEGER_M t1, t2, iusrcl
external iusrcl
REAL_B tdelta


!-----------------------------------------------------------------------

!        1.       SNOW SUCCESIVE CORRECTION ANALYSIS SCAN
!                 ---------------------------------------


!*          1.1   SCAN CONSTANTS


zscan = PMSCAN/r_REARTH
ZDANGLE_LAT =  zscan * RDTODG
ZSNWPR = 0

write(NOUT,*)'ICE_CRESSMAN: Scan radius =',PMSCAN,' meters'
write(NOUT,*)'              ZDANGLE_LAT =',ZDANGLE_LAT,' degrees'
write(NOUT,*)'              zscan =',zscan,' radians'


do j=1,KLEN
  ZOBSLAT(1,j) = ssmiobs(jpslat,j)
  ZOBSLON(j) = mod(ssmiobs(jpslon,j) + 360.0_JPRB, 360.0_JPRB)
  ZDEPAR(j) = ssmiobs(jpsdep,j)
  if(ssmiobs(jpsobs,j) >= _ZERO_) then
    iland_obs(j)=0
  else
    iland_obs(j)=1
  endif
enddo

do j=1,klen
  zTRIG(j,1) = cos(zobslat(1,j)* RDIANS)
  zTRIG(j,2) = sin(zobslat(1,j)* RDIANS)
  zTRIG(j,3) = cos(zobslon(j)* RDIANS)
  zTRIG(j,4) = sin(zobslon(j)* RDIANS)
enddo

!     Note: ZOBSLAT-ARRAY IS SORTED FROM SOUTH TO NORTH POLE

ZMIN_LAT = ZOBSLAT(1,1)
ZMAX_LAT = ZOBSLAT(1,KLEN)


!*          1.2   START UP LOOP OVER MODEL LATITUDES
!                 - - - - - - - - - - - - - - - - - -




call flush(NOUT)

LAT_LOOP: DO JLAT = 1,NDGL
  t1 = iusrcl()

!**   Get latitude and check whether the processing of this
!     latitude can be skipped immediately


  ZLAT = ALAT(JLAT)
  if (ZLAT+ZDANGLE_LAT < ZMIN_LAT) cycle LAT_LOOP
  if (ZLAT-ZDANGLE_LAT > ZMAX_LAT) cycle LAT_LOOP
  if (ZLAT+ZDANGLE_LAT < ZMIN_LAT) cycle LAT_LOOP
  if (ZLAT-ZDANGLE_LAT > ZMAX_LAT) cycle LAT_LOOP
!    skip tropics and subtropics
  if (zlat < 30.0 .and. zlat > -40.0) cycle LAT_LOOP


!**   Get pointer to the beginning of the current JLAT


  i_grid_curlat = NLAT_PTR(JLAT)


!*          1.2.1 FIND LATITUDE BAND I.E. INDEX RANGE OF ZOBSLAT(1,:)
!                 i.e. THOSE OBS. (LATITUDES) WHICH ARE CANDIDATES
!                 FOR DISTANCE CALCULATION

  call LATBAND(ZOBSLAT,KLEN,&
   &ZLAT-ZDANGLE_LAT, ZLAT+ZDANGLE_LAT, &
   &ISOUTH, INORTH)

  if (ISOUTH >= INORTH) cycle LAT_LOOP


!*          1.2.2 COS AND SIN OF MODEL LAT.


  ZCOSLAT = COS(ZLAT*RDIANS)
  ZSINLAT = SIN(ZLAT*RDIANS)


!*          1.2.3 MODEL RESOLUTION IN LONGITUDINAL DIRECTION (DEGREES)


  ZRESOL = ARESOL(JLAT)


!*          1.3   START UP LOOP OVER MODEL LON. POINTS
!                 - - - - - - - - - - - - - - - - - - -


  if ( ZLAT + ZDANGLE_LAT >  90.or. ZLAT - ZDANGLE_LAT < -90 ) then

    ZNORTH = 0
    ZSOUTH = 0
    ZDANGLE_LON = 0
    ZWEST = -0.1D0
    ZEAST = 360.1D0

  else

    ZNORTH = r_REARTH * abs(cos((ZLAT + ZDANGLE_LAT)*RDIANS))
    ZSOUTH = r_REARTH * abs(cos((ZLAT - ZDANGLE_LAT)*RDIANS))
    ZDANGLE_LON = (PMSCAN/(max(eps,min(ZSOUTH,ZNORTH)))) * RDTODG
            
    ZDANGLE_LON = min(ZDANGLE_LON, 360.2D0)

    ZWEST = minval(ZOBSLON(ISOUTH:INORTH))
    ZEAST = maxval(ZOBSLON(ISOUTH:INORTH))
  endif


  ZMIN_LON = ZWEST - ZDANGLE_LON
  ZMAX_LON = ZEAST + ZDANGLE_LON

  if (ZMIN_LON >= _ZERO_ .and. ZMAX_LON <= 360.0_JPRB) then
    JMIN_LON = max(1, 1 + int(ZMIN_LON/ZRESOL))
    JMAX_LON = min(NLOEN(JLAT), 2 + int(ZMAX_LON/ZRESOL))
  else
    JMIN_LON = 1
    JMAX_LON = NLOEN(JLAT)
  endif

  infl_lon = 0
  infl_obs(:) = 0
  LON_LOOP: DO JLON = JMIN_LON, JMAX_LON
    i_grid_ptr = i_grid_curlat + JLON

!*          1.3.1 CHECK IF SEA POINT is to be masked


    IF ( LSMASK(i_grid_ptr) ) cycle LON_LOOP


!*          1.3.2 MODEL LONG. AND COS AND SIN OF MODEL LON.

    ZLON    = (JLON-1)*ZRESOL
    ZCOSLON = COS(ZLON*RDIANS)
    ZSINLON = SIN(ZLON*RDIANS)


!*          1.4   OBSERVATIONS' DISTANCE, WEIGHTS AND CONTRIBUTIONS
!                 TO THE CURRENT GRID POINT

    IDEP_OBS_len = 0
    ilsmask = 0
!    if (.not. LSMASK_ADJ(i_grid_ptr)) ilsmask = 0

    call CALC_DISTANCE(ZTRIG,zscan,&
     &ZCOSLAT,ZSINLAT,ZCOSLON,ZSINLON,&
     &ISOUTH, INORTH,&
     &ilsmask, iland_obs, LD_ignore_lsmask,&
     &IDEP_OBS(:), ZDIST(:), &
     &IDEP_OBS_len)


!                Avoid single (or less) OBS. within influence radius
!                (valid only in Snow Analysis)

    infl_obs(JLON) = IDEP_OBS_len
    if (IDEP_OBS_len < 1) cycle LON_LOOP

!*          1.4.1 HORIZONTAL PART


    CALL CORWHD(PMSCAN, ZDIST(:), IDEP_OBS_len, ZWEIGHT(:))




!*          1.5   SUM UP CONTRIBUTIONS AND WEIGHTS
!                 IF SUM OF WEIGHTS ARE PRACTICALLY ZERO ==> UPDATE IS ZERO

    ZW_ALL = 0
    do j=1,IDEP_OBS_len
      ZW_ALL = ZW_ALL + ZWEIGHT(j)
    enddo

    IF (ZW_ALL <= eps) cycle LON_LOOP

               
    ZINC = 0
    do j=1,IDEP_OBS_len
      jj = IDEP_OBS(j)
      ZINC = ZINC + ZWEIGHT(j) * ZDEPAR(jj)
    enddo

    ZINC              = ZINC /(ZW_ALL+1.0)
    RINCR(i_grid_ptr) = ZINC
    INDEXV(i_grid_ptr) = 1


!*          1.10  CLOSE LONGITUDE LOOP

    infl_lon = infl_lon + 1
  enddo LON_LOOP

!*          1.11  INCREMENT GRID FIELD POINTER & CLOSE LATITUDE LOOP

  2100 format(a,i4,":",f7.2,a,3i5,a,3i4,5f8.2,i5,:,f7.1,i6,2f8.2)

!disable       call mp_setlock()
  if (infl_lon > 0) then
    zavg_infl_obs = sum(infl_obs(:))/dble(infl_lon)
    infl_obs_maxloc = maxloc(infl_obs(:))
    write(NOUT,2100)&
     &': JLAT=',JLAT,ZLAT,' #/S/N',&
     &INORTH-ISOUTH+1, ISOUTH, INORTH,&
     &' NLOEN=',&
     &NLOEN(JLAT), JMIN_LON, JMAX_LON,&
     &ZMIN_LON, ZMAX_LON, ZDANGLE_LON,&
     &ZWEST, ZEAST,&
     &infl_lon, zavg_infl_obs, &
     &infl_obs(infl_obs_maxloc(1)),&
     &RLATLON(:, i_grid_curlat + infl_obs_maxloc(1))
  else
    write(NOUT,2100)&
     &': JLAT=',JLAT,ZLAT,' #/S/N',&
     &INORTH-ISOUTH+1, ISOUTH, INORTH,&
     &' NLOEN=',&
     &NLOEN(JLAT), JMIN_LON, JMAX_LON,&
     &ZMIN_LON, ZMAX_LON, ZDANGLE_LON,&
     &ZWEST, ZEAST,&
     &infl_lon
  endif

!disable       if (mpcom_is_master) call flush(NOUT)
!disable       call oml_unset_lock()

enddo LAT_LOOP

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------


call flush(NOUT)


write(NOUT,'(1x,a,i10,a,i10,a,/)')&
     &'SUCSNW: Total # of updated/touched increment points ',&
     &count(INDEXV(:) == 1),' out of ',&
     &sum(NLOEN(1:NDGL)),' possible'

END SUBROUTINE ICE_CRESSMAN
