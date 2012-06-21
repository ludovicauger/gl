SUBROUTINE coordinates(kindex)

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NLOEN    ,&
            &NLAT_PTR ,ARESOL
USE YOMSSA   , ONLY : NGRIB_DEBUG,NGRIB_DEBUG,L_EXPANDED_GRID,&
            &L_DEBUG  ,L_FIELD_PRINT
USE YOMFIELDS, ONLY : NLEN_ONE_FIELD,NLEN_ONE_SUPERFIELD,&
            &NLEN_FIELDS,NUM_FIELDS
USE YOMIODSSA, ONLY : NIOGRIB  ,C_GRIB_FILE
use yomiod,    ONLY : NOUT, NSTDERR
USE YOMARRAYS, ONLY : ALAT     ,RLATLON
USE COMPHY   , ONLY : RDTODG


IMPLICIT NONE

INTEGER_M, intent(in) :: kindex

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "alloc_mem.h"
#include "gaulat.h"
#include "lon_wraps.h"
#include "polar_mirror.h"
END INTERFACE


INTEGER_M, parameter :: info_offset = 255
INTEGER_M :: info(info_offset + 1024)

character(len=2) CL_grid_type
INTEGER_M :: i_version_code_table2, i_regular_grid, i_ret
INTEGER_M :: i_date, i_time
INTEGER_M :: j, jj, i_grid_ptr
INTEGER_M :: jlat, jlon
REAL_B :: zlon

!**   Fetch initial info from field pointed by the kindex

j = kindex

NDGL  = 0
NDLON = 0
NSMAX = 0

i_regular_grid = 0

call GRSDBG(Ngrib_debug)

write(NOUT,*)'Opening GRIB-file="'//trim(adjustl(C_GRIB_FILE(j)))//'" ...'

call GRIB_OPEN(NIOGRIB(j), C_GRIB_FILE(j), 'rB',info, size(info), i_ret)

if (i_ret /= 0) then
  write(NSTDERR,*)&
   &'*** Error in opening GRIB-file="'//&
   &trim(adjustl(C_GRIB_FILE(j)))//'" : rc=',&
   &i_ret
  call ENDRUN
endif

write(CL_grid_type,'(a2)') info(3)
if (CL_grid_type /= 'GG') then
  write(NSTDERR,*)&
   &'*** Error in GRIB-file="'//&
   &trim(adjustl(C_GRIB_FILE(j)))//'"'
  write(NSTDERR,*)'Only Gaussian grid accepted. Now got '//CL_grid_type
  call ENDRUN
endif

i_version_code_table2 = info(10)
if (i_version_code_table2 /= 128) then
  write(NSTDERR,*)&
   &'*** Error in GRIB-file="'//&
   &trim(adjustl(C_GRIB_FILE(j)))//'"'
  write(NSTDERR,*)&
   &'Program supports only code table 2 version#128.'//&
   &' Now got ',i_version_code_table2
  call ENDRUN
endif

i_date = info(11)
i_time = info(12) * 100
write(NOUT,*)'First field''s date=',i_date,'; Time=',i_time

NDGL  = info(6)
NDLON = info(7)

if (NDLON == 96) then
  NSMAX = 31
else if (NDLON == 128) then
  NSMAX = 63
else if (NDLON == 192) then
  NSMAX = 63
else if (NDLON == 256) then
  NSMAX = 84
else if (NDLON == 320) then
  NSMAX = 106
else if (NDLON == 640) then
  NSMAX = 213
else if (NDLON == 1280) then
  NSMAX = 426
else
  NSMAX = 0              ! Will lead to a warning
endif

call ALLOC_MEM('RESOLUTION')

num_fields = info(9)

write(NOUT,'(1x,a,i4," x",i4)',advance='no')&
     &'Grid size (NDLON x NDGL) : ',&
     &NDLON, NDGL

i_regular_grid = info(4)

if (i_regular_grid == 1) then
  if (L_expanded_grid) then
    write(NOUT,*)' (reduced, but GRIBEX-expanded grid)'
    NLOEN(0:NDGL+1) = NDLON
  else
    write(NOUT,*)' (reduced grid)'
    NLOEN(1:NDGL) = info(info_offset + 1:info_offset + NDGL)
    NLOEN(0)      = NLOEN(2)
    NLOEN(NDGL+1) = NLOEN(NDGL-1)
  endif
else
  write(NOUT,*)' (full grid)'
  NLOEN(0:NDGL+1) = NDLON
endif

i_grid_ptr = 0
do jj = 0,NDGL+1
  NLAT_PTR(jj) = i_grid_ptr
  ARESOL(jj)   = 360.0_JPRB/NLOEN(jj)
!--   Note the longitudal wrap around
  i_grid_ptr   = i_grid_ptr + NLOEN(jj) + 1
enddo

nlen_one_field = sum(NLOEN(1:NDGL)) ! As in unpacked GRIB-format
nlen_one_superfield = NLOEN(0) + nlen_one_field + NLOEN(NDGL+1) + (NDGL + 2)
nlen_fields = info(9) * nlen_one_field

write(NOUT,*)'NSMAX         =',NSMAX,' (spectral resolution)'
write(NOUT,*)'NDLON x NDGL  =',NDLON * NDGL
write(NOUT,*)'Field length : ',nlen_one_field,' (as in GRIB-file)'
write(NOUT,*)'Field length : ',&
     &nlen_one_superfield,&
     &' (with polar regions + longit. overlap)'

if (NSMAX == 0) then
  write(NOUT,*)&
   &'*** Warning: Unknown spectral resolution: '//&
   &'NSMAX = ',NSMAX
endif

call GRSDBG(0)

!**   Coordinate calculation

call ALLOC_MEM('COORDINATES')

call GAULAT(ALAT(1:NDGL))

ALAT(1:NDGL) = asin(ALAT(1:NDGL)) * RDTODG
ALAT(0)      =   180 - ALAT(1)
ALAT(NDGL+1) = -(180 + ALAT(NDGL))

if (L_field_print .or. L_debug) then
  write(NOUT,*)'*** Effective number of latitude rows, NDGL=',NDGL
  write(NOUT,'(1x,a5,a6,4a17)')&
   &'Row#','NLOEN','Latitude','Resolution',&
   &'First longitude', 'Last longitude'
  write(NOUT,'(1x,i5,i6,4f17.3)')&
   &(jlat, NLOEN(jlat), ALAT(jlat), ARESOL(jlat), &
   &_ZERO_, (NLOEN(jlat)-1)*ARESOL(jlat),&
   &jlat=0,NDGL+1)
  write(NOUT,*)
endif

do jlat = 1,NDGL
  i_grid_ptr = NLAT_PTR(jlat)
  do jlon = 1,NLOEN(jlat)
    j = i_grid_ptr + jlon
    RLATLON(1, j) = ALAT(jlat)
    zlon = (jlon-1)*ARESOL(jlat)
    if (zlon > 180) zlon = zlon - 360
    RLATLON(2, j) = zlon
  enddo
enddo

do j=1,2
  call POLAR_MIRROR(RLATLON(j,:))
  call LON_WRAPS(RLATLON(j,:),1)
enddo

END SUBROUTINE coordinates
