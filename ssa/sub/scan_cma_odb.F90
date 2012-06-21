SUBROUTINE scan_cma_odb

#include "tsmbkind.h"

USE PAROBS
USE COMOBS   , ONLY : NUMOBS   ,&
            &MOBSFILE_DATE,MOBSFILE_TIME,NRAW_OBS_ORIGINAL,&
            &NRAW_OBS ,N_SDEPTH ,N_SFALL  ,N_T2M    ,N_RH2M   ,&
            &OBS_RAWTABLE
USE COMPHY   , ONLY : RDTODG
USE YOMIODSSA, ONLY : NIOCMA, NULOUT
USE NMBRING  , ONLY : NVNUMB
USE YOMSSA   , ONLY : C_CMAFILE_IN,L_USE_SDEPTH_OBS,&
            &L_USE_SFALL_OBS,L_USE_T2M_OBS,L_USE_RH2M_OBS,&
            &L_USE_OBS,L_FEEDBACK,L_SNOW_ANALYSIS,&
            &L_T2M_ANALYSIS,L_RH2M_ANALYSIS,L_SNOW_DEPTH_ANA,&
            &OBNLAT   ,OBSLAT   , OBWLON   ,OBELON,&
            &NTBMAR, NTFMAR, NANDAT, NANTIM
USE YOMOBSSTAT, ONLY : JP_MAX_OBSTYPE,JP_MAX_CDTYP,&
            &L_ENCOUNTERED_TYPE,M_PROCESSED_OBS,&
            &M_ACTIVE_OBS,M_REJECTED_OBS
USE YOMNUMC
use yomiod, only : nout, nstderr
use yomcmhdr
use yomcmbdy
use yomcoctp
use yomdb

IMPLICIT NONE

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "print_rawobs.h"
#include "print_obs_stat.h"
#include "alloc_mem.h"
#include "free_mem.h"
#include "print_report.h"
#include "scan_obs.h"
END INTERFACE

INTEGER_M :: ivarno, i_obstype
INTEGER_M :: j, jbody
INTEGER_M :: i_status_hdr,  i_active_hdr,  i_rejected_hdr
INTEGER_M :: i_reftime, i_refcoord
INTEGER_M :: i_obs_date, i_obs_time, i_obsreftime
INTEGER_M :: jt2m, jrh2m, jsdepth, jsfall
INTEGER_M :: jtotal, i_found_count
INTEGER_M :: i_numobs
INTEGER_M :: ICMOCH, i_codetype
INTEGER_M :: ICMRFL
INTEGER_M :: ILTFLAG, ILNFLAG, IDTFLAG, ITMFLAG, IALFLAG
INTEGER_M :: IT2MFLAG, IPERIODFLAG, ITD2MFLAG
INTEGER_M :: IRAINFLAG
INTEGER_M :: ICMRDFL, IVAR1FLAG, IVAR2FLAG
INTEGER_M :: iversion, IRETDB

INTEGER_M :: ihash_table(JP_MAX_CDTYP, JP_MAX_OBSTYPE)
INTEGER_M :: ihash_len

REAL_B :: zdate, ztime
REAL_B :: zlat, zlon, zalt, zvar, zT2m, zperiod, zstatid
REAL_B :: zzlat, zzlon, zrain, zTD2m, zRH2m
REAL_B :: ZINFO
INTEGER_M :: izlat, izlon

logical LL_snow, LL_t2m, LL_rh2m
logical LL_t2m_flagged, LL_td2m_flagged, LL_error
logical LL_check_dtrec

INTEGER_M :: info, i_ret
INTEGER_M :: i_liquid_part_found, i_t2m_found
INTEGER_M :: i_rain_period_found

#include "stmfunc.h"

#include "openmp_obs.h"

!**   Read observations from ODB

write(NOUT,*)'Begin SCAN_CMA_ODB.'

if (L_snow_analysis) then
  iversion = 1
else if (L_t2m_analysis) then
  iversion = 2
else if (L_rh2m_analysis) then
  iversion = 2
else
  iversion = 0
endif

CALL GETDB('SSA', iversion, IRETDB, INFO, 0, ZINFO, 0, & 
            -1, -1, -1, -1, -1, -1)

numobs = IRETDB

write(NOUT,*)'Number of reports: ',numobs
if (numobs > 0) then
  write(NOUT,*)'Number of bodies : ',MLNKH2B(numobs+1)-1
else
  write(NOUT,*)'Number of bodies : ',0
endif

L_use_obs = L_use_obs .and. (numobs > 0)

LL_check_dtrec = (NTBMAR /= NMDI .and. NTFMAR /= NMDI)

!**   Snow analysis specific

if (L_snow_analysis) then

  if (.not. L_use_sdepth_obs .and. .not. L_use_sfall_obs) then
    L_use_obs = .FALSE.
    numobs    = 0
  endif

  if (.not. L_use_obs) then
    L_use_sdepth_obs = .FALSE.
    L_use_sfall_obs  = .FALSE.
    numobs = 0
  endif

  if (.not. L_use_sdepth_obs) NVNUMB(25) = -abs(NVNUMB(25))
  if (.not. L_use_sfall_obs ) NVNUMB(46) = -abs(NVNUMB(46))

else if (L_t2m_analysis .or. L_rh2m_analysis) then

  if (.not. L_use_t2m_obs) then
    L_use_obs = .FALSE.
    numobs    = 0
  endif

  if (L_rh2m_analysis .and. .not. L_use_rh2m_obs) then
    L_use_obs = .FALSE.
    numobs    = 0
  endif

  if (.not. L_use_obs) then
    L_use_t2m_obs = .FALSE.
    if (L_rh2m_analysis) L_use_rh2m_obs = .FALSE.
    numobs = 0
  endif

  if (.not. L_use_t2m_obs  ) NVNUMB(10) = -abs(NVNUMB(10))
  if (.not. L_use_rh2m_obs ) NVNUMB( 7) = -abs(NVNUMB( 7))

endif

!-----------------------------------

zstatid = 0

mobsfile_date = NANDAT
mobsfile_time = NANTIM
call REF_TIME(mobsfile_date, mobsfile_time, i_reftime)


!**   Snow depth will be converted millimeters of equivalent water
!     multiplying it by 250.

!**   Snowfall information is assumed to be in kg/m^2  i.e. "mm" !




!**   1.0 First scan: Perform quick screening and calculate 
!                     active number of observations


1 continue

write(NOUT,*)'SCAN_CMA_ODB: #1'

L_encountered_type(:) = .FALSE.
m_processed_obs(:,:) = 0
m_active_obs(:,:) = 0
m_rejected_obs(:,:) = 0

ihash_table(:,:) = -1
ihash_len = 0

jt2m = 0
jrh2m = 0
jsdepth = 0
jsfall = 0
jtotal = 0
i_rejected_hdr = 0
i_numobs = 0

write(NOUT,*)&
&'SCAN_CMA_ODB: The following OBS/CODETYPE combinations are accepted :'

1002 format(1x,a,i1,a,:,5i4)

if (L_snow_analysis) then
  write(NOUT,1002) 'Obstype SYNOP (',NSYNOP,'); Codetypes=',NSRSCD,NATSCD
else if (L_t2m_analysis .or. L_rh2m_analysis) then
  write(NOUT,1002) 'Obstype SYNOP (',NSYNOP,'); Codetypes=ALL'
  write(NOUT,1002) 'Obstype DRIBU (',NDRIBU,'); Codetypes=ALL'
  write(NOUT,1002) 'Obstype TEMP  (',NTEMP, '); Codetypes=ALL'
endif

REPORT_LOOP_1: do j=1,numobs
  i_found_count = 0

! i_status_hdr = MOBHDR(j,MDBRST)
  i_status_hdr = 0
  i_active_hdr   = IBITS(i_status_hdr,NCMRACBP,NCMRACOC)
  i_rejected_hdr = IBITS(i_status_hdr,NCMRREBP,NCMRREOC)

  i_obstype = MOBHDR(j,MDBOTP)

  ICMOCH = MOBHDR(j,MDBOCH)
  i_codetype = IBITS(ICMOCH,NCDTBP,NCDTOC)

  if (i_rejected_hdr /= 0) goto 111

  if ( L_snow_analysis .and. i_obstype /= NSYNOP) goto 111

  if ( i_obstype /= NSYNOP .and.&
   &i_obstype /= NDRIBU .and.&
   &i_obstype /= NTEMP ) goto 111

  if ( L_snow_analysis .and.&
   &i_codetype /= NSRSCD .and.&
   &i_codetype /= NATSCD ) goto 111

  zalt = ROBHDR(j,MDBALT)
  zlat = ROBHDR(j,MDBLAT)
  zlon = ROBHDR(j,MDBLON)

  zzlat = zlat * RDTODG
  zzlon = zlon * RDTODG

  if (zlat /= RMDI .and. zzlat > OBNLAT) goto 111
  if (zlat /= RMDI .and. zzlat < OBSLAT) goto 111
  if (zlon /= RMDI .and. zzlon < OBWLON) goto 111
  if (zlon /= RMDI .and. zzlon > OBELON) goto 111

  zdate = MOBHDR(j,MDBDAT)
  ztime = MOBHDR(j,MDBETM)

  if (zdate /= RMDI .and. ztime /= RMDI) then
    if (LL_check_dtrec) then
      i_obs_date = zdate
      i_obs_time = ztime
      call REF_TIME(i_obs_date, i_obs_time, i_obsreftime)
      i_obsreftime = i_obsreftime - i_reftime
      if ( i_obsreftime <= NTBMAR .or.i_obsreftime > NTFMAR ) goto 111
    endif
  else
    goto 111
  endif

  if (L_rh2m_analysis) then
    LL_t2m_flagged  = .FALSE.
    LL_td2m_flagged = .FALSE.
  endif

  BODY_LOOP_1: do jbody=MLNKH2B(j),MLNKH2B(j+1)-1
    ivarno   = MOBODY(jbody,MDBVNM)

    LL_snow =&
     &L_snow_analysis .and.&
     &( ivarno == NVNUMB(25) .or. ivarno == NVNUMB(46) )

    LL_t2m  = L_t2m_analysis  .and. ivarno == NVNUMB(10)

    LL_rh2m =&
     &L_rh2m_analysis .and. &
     &( ivarno == NVNUMB(10) .or. ivarno == NVNUMB(11) )

    if ( LL_snow ) then
      if ( ivarno == NVNUMB(25) ) then
        jsdepth = jsdepth + 1
        i_found_count = i_found_count + 1
      else if (ivarno == NVNUMB(46) ) then
        jsfall = jsfall + 1
        i_found_count = i_found_count + 1
      endif

      if (i_found_count == 2) exit BODY_LOOP_1
    else if (LL_t2m) then
      if ( ivarno == NVNUMB(10) ) then
        jt2m = jt2m + 1
        i_found_count = i_found_count + 1
      endif

      if (i_found_count == 1) exit BODY_LOOP_1
    else if (LL_rh2m) then
!--   Flagging allows to pick the values with first-in basis
      if ( .not. LL_t2m_flagged .and. ivarno == NVNUMB(10) ) then
        i_found_count = i_found_count + 1
        LL_t2m_flagged = .TRUE.
        jt2m = jt2m + 1
!       WRITE(NOUT,5678) ZLAT*RDTODG,ZLON*RDTODG,ivarno
      else if ( .not. LL_td2m_flagged .and. ivarno == NVNUMB(11) ) then
        LL_td2m_flagged = .TRUE.
        i_found_count = i_found_count + 1
!       WRITE(NOUT,5678) ZLAT*RDTODG,ZLON*RDTODG,ivarno
!5678 format(1x,f12.2,1x,f9.2,1x,i3)
      endif

      if (i_found_count == 2) then
        jrh2m = jrh2m + 1
!       WRITE(NOUT,5678) ZLAT*RDTODG,ZLON*RDTODG,58
        exit BODY_LOOP_1
      endif
    endif
  enddo BODY_LOOP_1

  111 continue

  L_encountered_type(i_obstype) = .TRUE.

  if (ihash_table(i_codetype, i_obstype) == -1) then
    ihash_len = ihash_len + 1
    ihash_table(i_codetype, i_obstype) = ihash_len
  endif

  if (i_found_count > 0) then
    m_processed_obs(i_codetype, i_obstype) =&
     &m_processed_obs(i_codetype, i_obstype) + i_found_count
    m_active_obs(i_codetype, i_obstype) =&
     &m_active_obs(i_codetype, i_obstype) + i_found_count

    i_active_hdr = 1
    i_status_hdr = INSERT(i_status_hdr,i_active_hdr, NCMRACBP)
  else
    m_processed_obs(i_codetype, i_obstype) =&
     &m_processed_obs(i_codetype, i_obstype) + 1
    m_rejected_obs(i_codetype, i_obstype) =&
     &m_rejected_obs(i_codetype, i_obstype) + 1

    i_rejected_hdr = 1
    i_status_hdr = INSERT(i_status_hdr,i_rejected_hdr,NCMRREBP)
  endif

!--   The following update deactivated, since the CMA-file after the
!     routine feedback() maybe used by another surface analysis
!        MOBHDR(j,MDBRST) = i_status_hdr ! Update report rej. flag

  if (i_rejected_hdr == 0 .or. L_feedback) then
    i_numobs = i_numobs + 1 ! Active no. of reports
  endif

enddo REPORT_LOOP_1

jtotal = jt2m + jrh2m + jsdepth + jsfall

n_sdepth = jsdepth
n_sfall  = jsfall
n_t2m = jt2m
n_rh2m = jrh2m

nraw_obs = jtotal
nraw_obs_original = jtotal

write(NOUT,*)'SCAN_CMA_ODB: Total no. of reports scanned : ',numobs
write(NOUT,*)'         ... of which in active set remain : ',i_numobs
write(NOUT,*)'SCAN_CMA_ODB:    Total no. of obs. scanned : ',nraw_obs
if (L_snow_analysis) then
  write(NOUT,*)'             Number of snow depth obs. : ',n_sdepth
  write(NOUT,*)'               Number of snowfall obs. : ',n_sfall
else if (L_t2m_analysis) then
  write(NOUT,*)'                    Number of T2m obs. : ',n_t2m
else if (L_rh2m_analysis) then
  write(NOUT,*)'                   Number of TD2m obs. : ',n_rh2m
  write(NOUT,*)'                    Number of T2m obs. : ',n_t2m
endif

if (L_snow_analysis) then
  L_use_sdepth_obs = ((n_sdepth > 0) .and. L_use_sdepth_obs)
  L_use_sfall_obs  = ((n_sfall  > 0) .and. L_use_sfall_obs )

  if (.not. L_use_sdepth_obs) NVNUMB(25) = -abs(NVNUMB(25))
  if (.not. L_use_sfall_obs ) NVNUMB(46) = -abs(NVNUMB(46))
  L_use_obs = (L_use_obs .and. (L_use_sdepth_obs .or. L_use_sfall_obs))

else if (L_t2m_analysis .or. L_rh2m_analysis) then
  L_use_t2m_obs = ((n_t2m > 0) .and. L_use_t2m_obs)

  if (.not. L_use_t2m_obs ) NVNUMB(10) = -abs(NVNUMB(10))

  L_use_obs = (L_use_obs .and. L_use_t2m_obs)
endif

!234567890c234567890c234567890c234567890c234567890c234567890c234567890--

write(NOUT,*)'SCAN_CMA_ODB: Primary entries to be used:'
write(NOUT,*)' A negative NVNUMB-value indicate that a particular'
write(NOUT,*)' obs. variable is not available (or will'//' not be used)'

if (L_snow_analysis) then
  write(NOUT,*)'NVNUMB(25)=',NVNUMB(25),' : Snow depth'
  write(NOUT,*)'NVNUMB(46)=',NVNUMB(46),' : Snowfall (solid)'
else if (L_t2m_analysis .or.L_rh2m_analysis) then
  write(NOUT,*)'NVNUMB(10)=',NVNUMB(10),' : 2 meter T'
endif

write(NOUT,*)'SCAN_CMA_ODB: Secondary entries to be used:'

if (L_snow_analysis) then
  write(NOUT,*)'NVNUMB(10)=',NVNUMB(10),' : 2 meter T with S/D'
  write(NOUT,*)'NVNUMB(33)=',NVNUMB(33),' : Rain period with S/F'
  write(NOUT,*)'*** Furthermore with S/F : T2M & RAIN is checked'
  write(NOUT,*)'NVNUMB(34)=',NVNUMB(34),' : Rain (liquid part)'
else if (L_t2m_analysis) then
  write(NOUT,*)'*** None'
else if (L_rh2m_analysis) then
  write(NOUT,*)'NVNUMB(11)=',NVNUMB(11),' : 2 meter dew point T'
endif


!**   2.0 Allocate memory for OBS_RAWTABLE

2 continue

call ALLOC_MEM('OBS_RAWTABLE')
OBS_RAWTABLE(:,:) = RMDI
OBS_RAWTABLE(jpraw_refcoord,:) = INVALID_REFCOORD

!=======================================================================

!**   3.0 Second scan: Store data to OBS_RAWTABLE


3 continue

write(NOUT,*)'SCAN_CMA_ODB: #2'

jt2m = 0
jrh2m = 0
jsdepth = 0
jsfall = 0
jtotal = 0
i_rejected_hdr = 0

REPORT_LOOP_2: do j=1,numobs
  IVAR1FLAG = 0
  IVAR2FLAG = 0
  ILTFLAG   = 0
  ILNFLAG   = 0
  IDTFLAG   = 0
  ITMFLAG   = 0
  IALFLAG   = 0
  IT2MFLAG  = 0
  ITD2MFLAG = 0
  IRAINFLAG = 0
  IPERIODFLAG = 0

! i_status_hdr = MOBHDR(j,MDBRST)
  i_status_hdr = 0
  i_active_hdr   = IBITS(i_status_hdr,NCMRACBP,NCMRACOC)

  i_rejected_hdr = IBITS(i_status_hdr,NCMRREBP,NCMRREOC)

  if (i_rejected_hdr /= 0) cycle REPORT_LOOP_2

  i_obstype = MOBHDR(j,MDBOTP)

  ICMOCH = MOBHDR(j,MDBOCH)
  i_codetype = IBITS(ICMOCH,NCDTBP,NCDTOC)

  if ( L_snow_analysis .and. i_obstype /= NSYNOP) cycle REPORT_LOOP_2

  if ( i_obstype /= NSYNOP .and.&
   &i_obstype /= NDRIBU .and.&
   &i_obstype /= NTEMP ) cycle REPORT_LOOP_2

  if ( L_snow_analysis .and.&
   &i_codetype /= NSRSCD .and.&
   &i_codetype /= NATSCD ) cycle REPORT_LOOP_2

  zalt = ROBHDR(j,MDBALT)
  zlat = ROBHDR(j,MDBLAT)
  zlon = ROBHDR(j,MDBLON)

  zzlat = zlat * RDTODG
  zzlon = zlon * RDTODG

  if (zlat /= RMDI .and. zzlat > OBNLAT) cycle REPORT_LOOP_2
  if (zlat /= RMDI .and. zzlat < OBSLAT) cycle REPORT_LOOP_2
  if (zlon /= RMDI .and. zzlon < OBWLON) cycle REPORT_LOOP_2
  if (zlon /= RMDI .and. zzlon > OBELON) cycle REPORT_LOOP_2

  if (zlat /= RMDI .and. zlat /= RMDI) then
    izlat = int(zzlat * 100.0_JPRB)
    zzlon = mod(zzlon + 360._JPRB, 360._JPRB)
    izlon = int(zzlon * 100.0_JPRB)
    i_refcoord = sign(1,izlat) * (abs(izlat) * 100000 + izlon)
  else
    i_refcoord = INVALID_REFCOORD
  endif

  zdate = MOBHDR(j,MDBDAT)
  ztime = MOBHDR(j,MDBETM)

  if (zdate /= RMDI .and. ztime /= RMDI) then
    if (LL_check_dtrec) then
      i_obs_date = zdate
      i_obs_time = ztime
      call REF_TIME(i_obs_date, i_obs_time, i_obsreftime)
      i_obsreftime = i_obsreftime - i_reftime
      if ( i_obsreftime <= NTBMAR .or.i_obsreftime > NTFMAR ) cycle REPORT_LOOP_2
    endif
  else
    cycle REPORT_LOOP_2
  endif

  zstatid = ROBHDR(j,MDBSID)


!=======================================================================
!     Fetch variables from bodies
!=======================================================================
  300 continue

!**   Get 2 meter temperature and dew point (where applicable)

  if (L_rh2m_analysis) then
!--   Get 2 meter temperature if available
    call FETCH_VARIABLE(NVNUMB(10), zT2m, iT2mflag, i_t2m_found, jbody)
!--   Get 2 meter dew point in relative humidity analysis
    call FETCH_VARIABLE(NVNUMB(11), zTD2m, iTD2mflag, i_ret, jbody)

    if (i_ret == 0) then ! No dew point found; still: store T2M
      if (i_t2m_found == 1) then ! T2M variable value found
!--   Secondary table for T2m-values to keep them intact as much as possible
!     with temperature dew point and/or RH2m values upon FEEDBACK()
        zTD2m = RMDI
        zRH2m = RMDI
        call FILL_RAWTABLE(NVNUMB(10), jbody, zT2m, zTD2m, zRH2m, RMDI)

        jt2m   = jt2m + 1
      endif
      cycle REPORT_LOOP_2
    endif

  else                   ! Non-relative humidity analysis
!--   Get 2 meter temperature if available
    call FETCH_VARIABLE(NVNUMB(10), zT2m, iT2mflag, i_t2m_found, jbody)
!--   No dew point needed
    zTD2m = RMDI
    iTD2mflag = 0
  endif


  if (L_snow_analysis) then
!=======================================================================
!     Snow analysis specific
!=======================================================================

!**   Get snow depth and store suitable parts into the OBS_RAWTABLE
    call FETCH_VARIABLE(NVNUMB(25), zvar, IVAR1FLAG, i_ret, jbody)

    if (i_ret == 1) then ! S/D variable value found
!--   Scale snow depth to get equivalent amount of water in [mm] of snow depth
      if (zvar /= RMDI) then
        if (L_SNOW_DEPTH_ANA) then
          zvar = zvar * 1000.0
        else
          zvar = zvar * 250.0
        endif
      endif
      jsdepth = jsdepth + 1

      IVAR2FLAG = IT2MFLAG
      call FILL_RAWTABLE(NVNUMB(25), jbody, zvar, zT2M, RMDI, RMDI)
    endif

!**   Get snow fall and store suitable parts into the OBS_RAWTABLE
    call FETCH_VARIABLE(NVNUMB(46), zvar, IVAR1FLAG, i_ret, jbody)

    if (i_ret == 1) then ! S/F variable value found
!--   Adjust snowfall (in [mm])
      if (zvar /= RMDI .and. zvar>0.and. zvar<=1) zvar = 0

!**   Get precipitation period if available
      call FETCH_VARIABLE(NVNUMB(33), zperiod, iperiodflag,&
       &i_rain_period_found, jbody)

!**   Get rain information 
      call FETCH_VARIABLE(NVNUMB(34), zrain, irainflag,&
       &i_liquid_part_found, jbody)

      if (i_liquid_part_found == 0 .or. zrain == rmdi) then ! Not found
        if (zT2m /= RMDI .and. zT2m <= RKELVN - 2) then
!--   Rain liquid part maybe/is likely to be missing since weather is too cold
!     Therefore setting zrain to RMDI is *not* justifiable
          zrain = 0
          irainflag = 0
          i_liquid_part_found = 1
        endif
      endif

      jsfall = jsfall + 1

      IVAR2FLAG = iperiodflag

!     zzlat = zlat * RDTODG
!     zzlon = zlon * RDTODG
!     write(NOUT,*) zlat*RDTODG,zlon*RDTODG,RKELVN,NVNUMB(46),zvar,IVAR1FLAG,zperiod,IVAR2FLAG,zrain,zt2m
      call FILL_RAWTABLE(NVNUMB(46), jbody, zvar, zperiod, zrain, zt2m)
    endif

  else if (L_t2m_analysis .or. L_rh2m_analysis) then
!=======================================================================
!     2 meter Temperature Analysis specific
!     2 meter Relative Humidity Analysis specific
!=======================================================================

!**   Store T2M values into the OBS_RAWTABLE


    if (i_t2m_found == 1) then ! T2M variable value found
      IVAR2FLAG = iTD2mflag

      if (L_t2m_analysis) then
        call FILL_RAWTABLE(NVNUMB(10), jbody, zT2m, RMDI, RMDI, RMDI)
        jt2m   = jt2m + 1
      else if (L_rh2m_analysis) then
        if (zTD2m /= RMDI .and. zT2m /= RMDI) then
          zRH2m = 100D0 * (FOEEWMO(zTD2m) / FOEEWMO(zT2m))
        else
          zRH2m = RMDI
        endif

!--   Primary table for RH2m-values themselves
        call FILL_RAWTABLE(NVNUMB(7), jbody, zRH2m, zT2m, zTD2m, RMDI)

!--   Secondary table for T2m-values to keep them intact as much as possible
!     with temperature dew point and/or RH2m values upon FEEDBACK()
        call FILL_RAWTABLE(NVNUMB(10), jbody, zT2m, zTD2m, zRH2m, RMDI)

        jrh2m  = jrh2m + 1
        jt2m   = jt2m + 1
      endif
    endif

  endif                  ! if (L_snow_analysis) then

enddo REPORT_LOOP_2

!=======================================================================

1000 format(1x,a12,2x,a30,2x,a12,2x,a8,2x,a6  ,2x,a5,2x,a)
1001 format(1x,i5,2x,i5,2x,a30,2x,i12,2x,i8,2x,i6.6,2x,i5,2x,a)

write(NOUT,1000)&
     &'NVNUMB(x)=>y','Variable name          ',&
     &'NumObs',&
     &'Date', 'Time',&
     &'File#', 'Filename'

if (L_snow_analysis) then
  write(NOUT,1001)&
   &25,NVNUMB(25),'   # of snow depth obs.',&
   &n_sdepth,&
   &mobsfile_date, mobsfile_time,&
   &-1,trim(adjustl(C_cmafile_in))

  write(NOUT,1001)&
   &46,NVNUMB(46),'   # of snowfall obs.',&
   &n_sfall, &
   &mobsfile_date, mobsfile_time,&
   &-1,trim(adjustl(C_cmafile_in))
else if (L_t2m_analysis) then
  write(NOUT,1001)&
   &10,NVNUMB(10),'   # of T2m obs.',&
   &n_t2m,&
   &mobsfile_date, mobsfile_time,&
   &-1,trim(adjustl(C_cmafile_in))
else if (L_rh2m_analysis) then
  write(NOUT,1001)&
   &7,NVNUMB(7),'# of RH2m obs.',&
   &n_rh2m,&
   &mobsfile_date, mobsfile_time,&
   &-1,'<Created from T2m & TD2m>'
  write(NOUT,1001)&
   &10,NVNUMB(10),'   # of T2m obs.',&
   &n_t2m,&
   &mobsfile_date, mobsfile_time,&
   &-1,trim(adjustl(C_cmafile_in))
endif

LL_error = (jtotal /= nraw_obs)

LL_error = LL_error .or.(.not. L_rh2m_analysis .and. jtotal /= nraw_obs)

LL_error = LL_error .or. (&
     &L_snow_analysis .and. (&
     &jsdepth /= n_sdepth .or. jsfall /= n_sfall ) )

LL_error = LL_error .or. (L_t2m_analysis .and. jt2m /= n_t2m)

LL_error = LL_error .or. (L_rh2m_analysis .and. jrh2m /= n_rh2m)

LL_error = LL_error .or. (L_rh2m_analysis .and. jt2m /= n_t2m)

write(NOUT,*)'#jtotal,  nraw_obs =',jtotal, nraw_obs
write(NOUT,*)'#jsdepth, n_sdepth =',jsdepth, n_sdepth
write(NOUT,*)'#jsfall,  n_sfall  =',jsfall, n_sfall
write(NOUT,*)'#jt2m,      n_t2m  =',jt2m, n_t2m
write(NOUT,*)'#jrh2m,    n_rh2m  =',jrh2m, n_rh2m

if ( LL_error ) then
  write(NSTDERR,*)'#jtotal,  nraw_obs =',jtotal, nraw_obs
  write(NSTDERR,*)'#jsdepth, n_sdepth =',jsdepth, n_sdepth
  write(NSTDERR,*)'#jsfall,  n_sfall  =',jsfall, n_sfall
  write(NSTDERR,*)'#jt2m,      n_t2m  =',jt2m, n_t2m
  write(NSTDERR,*)'#jrh2m,    n_rh2m  =',jrh2m, n_rh2m
  write(nstderr,*)'SCAN_CMA_ODB: Programming error'
  call ENDRUN
endif


!**   4.0 Deallocate space reserved for OBS_FILE -arrays 
!         if no feedback was requested

400 continue

CALL PUTDB('SSA', iversion, IRETDB, INFO, 0, ZINFO, 0)

!**   5.0 Remove inconsistent or otherwise obviously incorrect obs.

500 continue
call SCAN_OBS('INITIAL_REJECTION')

CONTAINS

SUBROUTINE fetch_variable(kvarno, pvar, kvarflag, kret, kbody)

INTEGER_M, intent(in)  :: kvarno
REAL_B, intent(out)    :: pvar
INTEGER_M, intent(out) :: kvarflag
INTEGER_M, intent(out) :: kret, kbody
INTEGER_M jb

kret = 0                  ! Variable not found at all
kbody = 0                 ! Saved jbody 
pvar = RMDI
kvarflag = 0

do jb=MLNKH2B(j),MLNKH2B(j+1)-1
  ivarno   = MOBODY(jb,MDBVNM)
  if (ivarno ==  kvarno) then
    pvar = ROBODY(jb,MDBVAR)
    ICMRDFL = MOBODY(jb,MDBRDFL)
    kvarflag = IBITS(ICMRDFL, NCMBVFBP, NCMBVFOC)
    kvarflag = IBITS(kvarflag,NCMBFLBP,NCMBFLOC)
    kret = 1            ! Variable was found, but may still be RMDI
    kbody = jb
    goto 999
  endif
enddo

999 continue
if (L_debug)write(NOUT,1235) 'FV:',kvarno, pvar, kvarflag, kret 
1235 format(1x,a,i3,1x,f15.3,1x,2i12)

END SUBROUTINE fetch_variable


SUBROUTINE fill_rawtable(kvarno, kbody, pvar1, pvar2, pvar3, pmodor)

INTEGER_M, intent(in)  :: kvarno, kbody
REAL_B, intent(in) :: pvar1, pvar2, pvar3, pmodor
REAL_B :: zzzlat, zzzlon

jtotal = jtotal + 1

OBS_RAWTABLE(jpraw_robhdr, jtotal) = j
OBS_RAWTABLE(jpraw_robody, jtotal) = kbody

OBS_RAWTABLE(jpraw_statid, jtotal) = zstatid

OBS_RAWTABLE(jpraw_refcoord, jtotal) =&
     &sign(1,i_refcoord) * (abs(i_refcoord) +&
     &ihash_table(i_codetype, i_obstype) * 0.01_JPRB)

OBS_RAWTABLE(jpraw_reftime, jtotal) = i_obsreftime

OBS_RAWTABLE(jpraw_obstime, jtotal) = i_obs_date + 0.000001_JPRB * i_obs_time

zzzlat = zlat * RDTODG
zzzlon = zlon * RDTODG

if (zlat /= RMDI) then
  OBS_RAWTABLE(jpraw_lat, jtotal) = zzzlat
else
  OBS_RAWTABLE(jpraw_lat, jtotal) = RMDI
endif
if (zlon /= RMDI) then
  OBS_RAWTABLE(jpraw_lon, jtotal) = zzzlon
else
  OBS_RAWTABLE(jpraw_lon, jtotal) = RMDI
endif

OBS_RAWTABLE(jpraw_alt, jtotal) = zalt

OBS_RAWTABLE(jpraw_var_no, jtotal) = IFORM_VOC(kvarno, i_obstype, i_codetype)

OBS_RAWTABLE(jpraw_var1, jtotal) = pvar1
OBS_RAWTABLE(jpraw_var2, jtotal) = pvar2
OBS_RAWTABLE(jpraw_departure , jtotal) = pvar3

OBS_RAWTABLE(jpraw_rdbflags, jtotal) =&
     &1000000 * IVAR1FLAG  +&
      &100000 * IVAR2FLAG +&
       &10000 * ILTFLAG   + &
        &1000 * ILNFLAG   +&
         &100 * IDTFLAG   +   &
          &10 * ITMFLAG   + &
               &IALFLAG

OBS_RAWTABLE(jpraw_output_flags, jtotal) = 0
OBS_RAWTABLE(jpraw_modor, jtotal) = pmodor

if (L_debug)&
     &write(NOUT,1234) '>> ',kvarno, jtotal,&
     &OBS_RAWTABLE(jpraw_var1, jtotal),&
     &OBS_RAWTABLE(jpraw_var2, jtotal),&
     &OBS_RAWTABLE(jpraw_var3, jtotal),&
     &OBS_RAWTABLE(jpraw_var4, jtotal)
1234 format(1x,a,i3,1x,i7,4(1x,f15.3))

END SUBROUTINE fill_rawtable

END SUBROUTINE scan_cma_odb



