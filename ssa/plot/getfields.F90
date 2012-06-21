SUBROUTINE getfields(knumfiles, kcoord, kptrfield)

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NDLON
USE YOMSSA   , ONLY : NGRIB_DEBUG,L_EXPANDED_GRID
USE YOMFIELDS, ONLY : NLEN_ONE_FIELD,NLEN_FIELDS,NUM_FIELDS,&
            &FIELDS   ,NFIELD_LEN,NFIELD_CODE,NFIELD_DATE,&
            &NFIELD_TIME,NFIELD_FILE
USE YOMIODSSA, ONLY : NIOGRIB  ,C_GRIB_FILE
use yomiod,    ONLY : NOUT, NSTDERR


IMPLICIT NONE

INTEGER_M, intent(in)  :: knumfiles, kcoord
INTEGER_M, intent(out) :: kptrfield

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "alloc_mem.h"
END INTERFACE


INTEGER_M, parameter :: info_offset = 255
INTEGER_M :: info(info_offset + 1024)

character(len=2) CL_grid_type
character(len=1) CL_gribex_oper
logical LL_previously_opened(knumfiles)
INTEGER_M :: i_version_code_table2, i_regular_grid, i_ret
INTEGER_M :: i_date(knumfiles), i_time(knumfiles)
INTEGER_M :: i_field_no, i_ptr_field,ivec(1)
INTEGER_M :: j, jj

kptrfield = 0

call GRSDBG(Ngrib_debug)

if (L_expanded_grid) then
  CL_gribex_oper = 'R'
else
  CL_gribex_oper = 'D'
endif

do j=1,knumfiles
  LL_previously_opened(j) = .FALSE.
enddo

!**   Open field files

GRIB_OPEN_LOOP: do j=1,knumfiles
  write(NOUT,*)'Opening GRIB-file="'//trim(adjustl(C_GRIB_FILE(j)))//'" ...'

  do jj=1,j-1
    if (C_GRIB_FILE(j) == C_GRIB_FILE(jj)) then
      LL_previously_opened(j) = .TRUE.
    endif
  enddo

  if (j == kcoord .or. LL_previously_opened(j)) then
    write(NOUT,*)'*** Warning: GRIB-file="'//&
     &trim(adjustl(C_GRIB_FILE(j)))//&
     &'" has previously been opened'
    cycle GRIB_OPEN_LOOP
  endif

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
    write(NSTDERR,*)'Only Gaussian grid supported. Now got '//CL_grid_type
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

  i_date(j) = info(11)
  i_time(j) = info(12) * 100
  write(NOUT,*)'First field''s date=',i_date(j),'; Time=',i_time(j)

  num_fields  = num_fields  + info(9)
  nlen_fields = nlen_fields + info(9) * nlen_one_field

  if (info(6) /= NDGL .or. info(7) /= NDLON) then
    write(NSTDERR,*)&
     &'*** Error in GRIB-file="'//&
     &trim(adjustl(C_GRIB_FILE(j)))//'"'
    write(NSTDERR,*)'(NDGL,NDLON) inconsistent : ',info(6), info(7)
    write(NSTDERR,*)'(NDGL,NDLON) should be    : ',NDGL, NDLON
    call ENDRUN
  endif

enddo GRIB_OPEN_LOOP

if (num_fields == 0) then
  write(NSTDERR,*)'*** Error: No fields'
  call ENDRUN
endif

write(NOUT,*)'Global field vector length: ',nlen_fields
write(NOUT,*)'         Total # of fields: ',num_fields
write(NOUT,*)'      Average field length: ',&
     &(nlen_fields + num_fields - 1)/num_fields

!**   Read field files

call GRSDBG(0)
call ALLOC_MEM('FIELDS')

i_ptr_field = 0
i_field_no  = 0

!** Prepare for reading fields with bitmap (CI and SST)
ivec(1)=-9999
call grib_set('missing_data_on',ivec,1)

GRIB_READ_LOOP: do j=1,knumfiles
  if (LL_previously_opened(j)) cycle GRIB_READ_LOOP

  write(NOUT,*)'Reading FIELDS from GRIB-file="'//&
   &trim(adjustl(C_GRIB_FILE(j)))//'" ...'

  call GRIB_READ(NIOGRIB(j),&
   &fields(i_ptr_field + 1), &
   &nlen_fields - i_ptr_field,&
   &nfield_len(i_field_no + 1),&
   &num_fields - i_field_no,&
   &nfield_code(i_field_no + 1),&
   &nfield_date(i_field_no + 1),&
   &nfield_time(i_field_no + 1),&
   &CL_gribex_oper, -1, i_ret)

  if (i_ret <= 0) then
    write(NSTDERR,*)&
     &'*** Error in reading GRIB-fields from "'//&
     &trim(adjustl(C_GRIB_FILE(j)))//'" : rc=',&
     &i_ret
    call ENDRUN
  endif

  nfield_file(i_field_no + 1:i_field_no + i_ret) = j

  i_ptr_field = i_ptr_field +&
   &sum(nfield_len(i_field_no + 1:i_field_no + i_ret))
  i_field_no    = i_field_no + i_ret

  call GRIB_CLOSE(NIOGRIB(j), i_ret)
enddo GRIB_READ_LOOP

if (i_field_no /= num_fields) then
  write(NSTDERR,*)'*** Error: Not all fields read'
  write(NSTDERR,*)'Expected ',num_fields,' fields'
  write(NSTDERR,*)' Now got ',i_field_no
  call ENDRUN
endif

kptrfield = i_ptr_field

END SUBROUTINE getfields
