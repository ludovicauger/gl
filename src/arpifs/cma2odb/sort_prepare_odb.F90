SUBROUTINE sort_prepare_odb(log_io, LDtransform)

<<<<<<< HEAD:src/odb/cma2odb/sort_prepare_odb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/sort_prepare_odb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!== This routine assumes that ROBHDR & ROBSU (formerly mobhdr) are present

USE yomdb
USE YOMPARALLEL, ONLY : MYPROC
USE PARCONST , ONLY : ONE_MILLION
USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO,&
 & JP_KEY_TIME,JP_KEY_OBSTYPE,JP_KEY_OBS_SUBTYPE,&
 & JP_KEY_DEST_PROC, JP_KEY_WT 
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMSTDIN , ONLY : TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS
USE YOMWT    , ONLY : NWTMETHOD
USE YOMNUMC, ONLY  : RDEGREE, RADIANS
IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
logical,   intent(in) :: LDtransform

! === END OF INTERFACE BLOCK ===

#include "ref_time.intfb.h"

INTEGER(KIND=JPIM) :: weight
INTEGER(KIND=JPIM) :: j, number_of_obs, nbodies1, nbodies2
INTEGER(KIND=JPIM) :: iodate, iotime, obs_type, code_type
INTEGER(KIND=JPIM) :: latitude, longitude, isensor
INTEGER(KIND=JPIM) :: i_reftime, init_ref_time, itmp1, itmp2
REAL(KIND=JPRD)    :: rlat, rlon

!**   From radians to degrees & degrees to radians
REAL(KIND=JPRD) :: RAD2DEG, DEG2RAD, ZARG
<<<<<<< HEAD:src/odb/cma2odb/sort_prepare_odb.F90
REAL(KIND=JPRB) :: ZHOOK_HANDLE
=======
REAL(KIND=JPRD) :: ZHOOK_HANDLE
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/sort_prepare_odb.F90
DEG2RAD(ZARG) = RADIANS * ZARG
RAD2DEG(ZARG) = RDEGREE * ZARG

#include "openmp_obs.h"

!-----------------------------------------------------------------------
!**   Get reference time

IF (LHOOK) CALL DR_HOOK('SORT_PREPARE_ODB',0,ZHOOK_HANDLE)
CALL ref_time(TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS, init_ref_time)

!-----------------------------------------------------------------------

number_of_obs = NROWS_ROBSU

jp_key_seqno  = MDBONM
jp_key_time   = MDBETM
jp_key_wt     = MDBDAT
jp_key_obstype = MDBOTP
jp_key_obs_subtype = MDB_CODETYPE_AT_HDR
jp_key_dest_proc = MDB_TARGET_AT_INDEX
!== We have actually overallocated two extra columns for (lat,lon)
jp_key_lat   = NCOLS_ROBSU + 1
jp_key_lon   = NCOLS_ROBSU + 2

if (myproc == 1) then
  write(log_io,*) '*** jp_key_seqno=',jp_key_seqno
  write(log_io,*) '*** jp_key_time=',jp_key_time
  write(log_io,*) '*** jp_key_wt=',jp_key_wt
  write(log_io,*) '*** jp_key_obstype=',jp_key_obstype
  write(log_io,*) '*** jp_key_obs_subtype=',jp_key_obs_subtype
  write(log_io,*) '*** jp_key_dest_proc=',jp_key_dest_proc
  write(log_io,*) '*** jp_key_lat=',jp_key_lat
  write(log_io,*) '*** jp_key_lon=',jp_key_lon
!  write(log_io,*) '*** jp_key_=',jp_key_
endif

ROBSU(1:number_of_obs,jp_key_dest_proc) = 1

!call dbg_print('At begin', NCOLS_ROBSU)

do j=1,number_of_obs
  iodate     = ROBSU(j, MDBDAT)
  iotime     = ROBSU(j, MDBETM)
  CALL ref_time(iodate, iotime, i_reftime)
  i_reftime = i_reftime - init_ref_time
  ROBSU(j,jp_key_time)  = i_reftime
enddo

!-- Note below: we do not allow sensors (isensor) to be >= 10000 or < 0
if (NWTMETHOD == 107 .or. NWTMETHOD == 207 .or. NWTMETHOD == 307 .or. NWTMETHOD == 407) then
  itmp1 = MLNK_HDR2BODY(2)      ! body.len (total no. of bodies in ECMA; active/rejected/...)
  itmp2 = MDB_NUMACTIVEB_AT_HDR ! no. of active number of bodies (i.e those with status.active@body == 1)
  do j=1,number_of_obs
    obs_type = ROBSU(j,jp_key_obstype)
    nbodies1 = ROBSU(j,itmp1)
    nbodies2 = ROBSU(j,itmp2)
    if (nbodies2 <= 0) nbodies2 = nbodies1 ! just in case it wasn't set in ifs/obs_preproc/upecma.F90
    weight = MIN(nbodies1, nbodies2)
    ROBSU(j,jp_key_wt) = weight
    code_type  = ROBSU(j, MDB_CODETYPE_AT_HDR)
    isensor = ROBSU(j, MDBSSIA)
    isensor = max(0,min(9999,isensor))
    ROBSU(j,jp_key_obs_subtype) = code_type * 10000 + isensor
  enddo
else
  weight = 1
  do j=1,number_of_obs
    ROBSU(j,jp_key_wt) = weight
    code_type  = ROBSU(j, MDB_CODETYPE_AT_HDR)
    isensor = ROBSU(j, MDBSSIA)
    isensor = max(0,min(9999,isensor))
    ROBSU(j,jp_key_obs_subtype) = code_type * 10000 + isensor
  enddo
endif

do j=1,number_of_obs
  if (LDtransform) then
  !-- data is already in degrees
    rlat       = ROBHDR(j, MDBLAT)
    rlon       = ROBHDR(j, MDBLON)
  else
  !-- data is in radians
    rlat       = RAD2DEG(ROBHDR(j, MDBLAT))
    rlon       = RAD2DEG(ROBHDR(j, MDBLON))
  endif

  latitude   = nint(one_million * rlat)
  longitude  = nint(one_million * rlon)

  ROBSU(j,jp_key_lat)  = latitude
  ROBSU(j,jp_key_lon)  = longitude
enddo
IF (LHOOK) CALL DR_HOOK('SORT_PREPARE_ODB',1,ZHOOK_HANDLE)

!call dbg_print('At end', NCOLS_ROBSU + 2)

#ifdef DEBUG
contains

subroutine dbg_print(msg, maxcol)
implicit none
character(len=*),intent(in) :: msg
INTEGER(KIND=JPIM), intent(in) :: maxcol
character(len=80) ::  fmt
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DBG_PRINT',0,ZHOOK_HANDLE)
write(log_io,*)'Start SORT_PREPARE_ODB(DBG_PRINT) : '//msg
fmt=' '
if (maxcol < 10 ) then
  write(fmt,'("(",i1,"(1x,i12))")') maxcol
else
  write(fmt,'("(",i2,"(1x,i12))")') maxcol
endif
do j=1,number_of_obs
  write(log_io,fmt=fmt) int(ROBSU(j,1:maxcol))
enddo
write(log_io,*)'End   SORT_PREPARE_ODB(DBG_PRINT)'
IF (LHOOK) CALL DR_HOOK('DBG_PRINT',1,ZHOOK_HANDLE)
end subroutine dbg_print
#endif

#include "openmp_obs_undef.h"

END SUBROUTINE sort_prepare_odb
