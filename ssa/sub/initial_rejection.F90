SUBROUTINE initial_rejection(KOUT, k_rejected)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : NREJECT_LIMITS,NREJECT_LIMITS,&
            &L_SNOW_ANALYSIS,L_T2M_ANALYSIS,L_RH2M_ANALYSIS,&
            &L_SNOW_ANALYSIS,L_SNOW_DEPTH_ANA,&
            &RMIN_PERIOD,RMAX_PERIOD,RH2M_MAX ,RMIN_PERIOD,&
            &RMAX_PERIOD
USE PAROBS
USE COMOBS   , ONLY : NRAW_OBS ,N_SDEPTH ,N_SFALL  ,N_T2M    ,&
            &N_RH2M   ,OBS_RAWTABLE,OBS_RAWTABLE
USE YOMOBSSTAT, ONLY : M_ACTIVE_OBS,M_REJECTED_OBS
USE NMBRING  , ONLY : NVNUMB
use yomnumc


IMPLICIT NONE

INTEGER_M, intent(in)  :: KOUT
INTEGER_M, intent(out) :: k_rejected

! === END OF INTERFACE BLOCK ===
INTEGER_M :: j
INTEGER_M :: i_obstype, i_codetype
INTEGER_M :: ILANDFLAG, ISEAFLAG
INTEGER_M :: ICMRFL, ILTFLAG, ILNFLAG, IDTFLAG, ITMFLAG, IALFLAG
REAL_B :: zlon, zlat, zalt
REAL_B :: zrh2m, zT2m, zTD2m, zrain
REAL_B :: zvar1, zvar2, zvar3, zvar4, zoutflags, zdens
INTEGER_M :: IVAR1FLAG, IVAR2FLAG, ivarno, inconsistency_flag
logical LL_do_not_reject

#include "stmfunc.h"

!**   Filter poor or not applicable observations

k_rejected = 0

LOOP: do j=1,nraw_obs
  if (OBS_RAWTABLE(jpraw_var_no,j) == RMDI) then
    OBS_RAWTABLE(jpraw_refcoord,j) = INVALID_REFCOORD
    k_rejected = k_rejected + 1
    cycle LOOP
  endif

  ICMRFL     = OBS_RAWTABLE(jpraw_rdbflags, j)

  ILANDFLAG  = mod(ICMRFL,100000000)/10000000
  IVAR1FLAG  = mod(ICMRFL, 10000000)/ 1000000
  IVAR2FLAG  = mod(ICMRFL,  1000000)/  100000
  ILTFLAG    = mod(ICMRFL,   100000)/   10000
  ILNFLAG    = mod(ICMRFL,    10000)/    1000
  IDTFLAG    = mod(ICMRFL,     1000)/     100
  ITMFLAG    = mod(ICMRFL,      100)/      10
  IALFLAG    = mod(ICMRFL,       10)/       1

  if (ILTFLAG    <= Nreject_limits(3))  ILTFLAG = 0
  if (ILNFLAG    <= Nreject_limits(4))  ILNFLAG = 0
  if (IDTFLAG    <= Nreject_limits(5))  IDTFLAG = 0
  if (ITMFLAG    <= Nreject_limits(6))  ITMFLAG = 0
  if (IALFLAG    <= Nreject_limits(7))  IALFLAG = 0

  zlat = OBS_RAWTABLE(jpraw_lat, j)
  if (zlat == RMDI) ILTFLAG = 9

  zlon = OBS_RAWTABLE(jpraw_lon, j)
  if (zlon == RMDI) ILNFLAG = 9

  zalt = OBS_RAWTABLE(jpraw_alt, j)
  if (zalt == RMDI) IALFLAG = 9

  zvar1 = OBS_RAWTABLE(jpraw_var1, j)
  zvar2 = OBS_RAWTABLE(jpraw_var2, j)
  zvar3 = OBS_RAWTABLE(jpraw_var3, j)
  zvar4 = OBS_RAWTABLE(jpraw_var4, j)

  inconsistency_flag = 0

  ivarno = IGET_VARNO(OBS_RAWTABLE(jpraw_var_no,j))

  if (L_snow_analysis .and. ivarno == NVNUMB(25)) then      ! Snow depth
!--   Snow depth : use the appropriate snow density 
    if (L_SNOW_DEPTH_ANA) then
      zdens = 1000._JPRB  
    else
      zdens = 250._JPRB
    endif
    if (zvar1 /= RMDI) then
      if ( zvar1 > 1.4_JPRB * zdens ) then
        inconsistency_flag = inconsistency_flag + 1
      endif
    endif
    if (zvar1 /= RMDI .and. zvar2 /= RMDI) then    
      if ( zvar1 > 0.7_JPRB * zdens .and. zvar2 > RKELVN + 8 ) then
        inconsistency_flag = inconsistency_flag + 4
      endif
    endif

    if (IVAR1FLAG <= Nreject_limits(1)) IVAR1FLAG = 0
    if (IVAR2FLAG <= Nreject_limits(1)) IVAR2FLAG = 0

  else if (L_snow_analysis .and. ivarno == NVNUMB(46)) then ! Snowfall

    zrain = zvar3       ! Rain, liquid part (in [mm])
    zt2m  = zvar4       ! T2m temperature (in [K])

    if (zrain == RMDI .or. zt2m == RMDI) IVAR2FLAG = 8
    if (zrain /= RMDI .and. zrain > 100) IVAR2FLAG = 8
    if (zT2m /= RMDI .and. zT2m > RKELVN + 2) IVAR2FLAG = 8

    if (zvar2 /= RMDI) then ! Check that the precip. period
      ! is between [RMIN_period..RMAX_period] hours
      ! is between [RMIN_period..RMAX_period] hours
      if ( zvar2 < RMIN_period .or. zvar2 > RMAX_period ) then
        inconsistency_flag = inconsistency_flag + 2
      endif
    endif

    if (IVAR1FLAG <= Nreject_limits(1)) IVAR1FLAG = 0
    if (IVAR2FLAG <= Nreject_limits(2)) IVAR2FLAG = 0

  else if (L_rh2m_analysis) then

    if (ivarno == NVNUMB(7)) then ! Rel.humid.
      zrh2m = zvar1
      zT2m  = zvar2
      zTD2m = zvar3
    else if (ivarno == NVNUMB(10)) then ! T2m (2ndry entry)
      zT2m  = zvar1
      zTD2m = zvar2
      zrh2m = zvar3
    else
      IVAR1FLAG = 9
      goto 100
    endif

!--   Allow relative humidity to be between 0 and RH2M_MAX [in %]

    if (zrh2m /= RMDI) then
      if (zrh2m < 0.or. zrh2m > RH2M_MAX) then
        inconsistency_flag = inconsistency_flag + 1
      endif
    endif

!--   Make sure that the relation "T_dew_point <= T" holds

    if (zTD2m /= RMDI .and. zT2m /= RMDI) then
      if (zTD2m > zT2m) then
        inconsistency_flag = inconsistency_flag + 2
      endif
    endif

    if (zTD2m == RMDI) IVAR2FLAG = 9

  endif

  100 continue

  if (zvar1 == RMDI) IVAR1FLAG = 9

!--   Reject obs. due to the RMDI value of 2ndry obs.
  if (zvar2 == RMDI) then
    LL_do_not_reject =&
     &L_t2m_analysis .or.&
     &(L_rh2m_analysis .and. ivarno == NVNUMB(10))
    if (.not. LL_do_not_reject) IVAR2FLAG = 9
  endif

!--   Reject non-land obs. in case of snow analysis

  ISEAFLAG = 0

  if (  L_snow_analysis .and.&
   &(ivarno ==  NVNUMB(25) .or. ivarno ==  NVNUMB(46)) ) then
    if (ILANDFLAG /= 1) ISEAFLAG = 1
  endif

  ICMRFL =&
   &10000000 * ISEAFLAG  +&
   &1000000 * IVAR1FLAG +&
   &100000 * IVAR2FLAG +&
   &10000 * ILTFLAG   + 1000 * ILNFLAG +&
   &100 * IDTFLAG   +   10 * ITMFLAG + IALFLAG

  zoutflags = 100 * ICMRFL + 10 * inconsistency_flag

! if (zvar1 /= RMDI) THEN
!   write(KOUT,3987) zlat,zlon,ivarno,&
!        &zvar1,zvar2,zvar3,zvar4,100*ICMRFL,10*inconsistency_flag
!   call flush(KOUT)
!3987 format(1x,f15.5,1x,f9.2,1x,i3,1x,4(f10.3,1x),i12,1x,i2)
! endif
  if (zoutflags /= 0) then
    k_rejected = k_rejected + 1

    i_obstype  = IGET_OBSTYPE(OBS_RAWTABLE(jpraw_var_no,j))
    i_codetype = IGET_CODETYPE(OBS_RAWTABLE(jpraw_var_no,j))

    m_rejected_obs(i_codetype,i_obstype) =&
     &m_rejected_obs(i_codetype,i_obstype) + 1
    m_active_obs(i_codetype,i_obstype) =&
     &m_active_obs(i_codetype,i_obstype)   - 1    

    if (ivarno == NVNUMB(25)) then
      n_sdepth = n_sdepth - 1
    else if (ivarno == NVNUMB(46)) then
      n_sfall  = n_sfall - 1
    else if (ivarno == NVNUMB(10)) then
      n_t2m    = n_t2m - 1
    else if (ivarno == NVNUMB( 7)) then
      n_rh2m   = n_rh2m - 1
    else
      write(KOUT,*)'>>> Unsupported variable #',ivarno,' rejected at ',j
    endif

    OBS_RAWTABLE(jpraw_output_flags,j) = zoutflags
    OBS_RAWTABLE(jpraw_refcoord,j) = INVALID_REFCOORD
  endif

enddo LOOP

END SUBROUTINE initial_rejection
