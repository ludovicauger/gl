SUBROUTINE INIT2M


#include "tsmbkind.h"

USE YOMSSA   , ONLY : C_FG_FIELDS,C_OROGRAPHY,C_REFERENCE,&
            &C_FG_FIELDS,C_OROGRAPHY,C_REFERENCE,L_USE_T2M_OBS,&
            &L_USE_RH2M_OBS,L_USE_OBS,L_USE_REFERENCE,&
            &L_RH2M_ANALYSIS,L_MAKEICE,L_USE_T2M_OBS,&
            &L_USE_RH2M_OBS,L_USE_OBS,L_USE_REFERENCE,&
            &L_RH2M_ANALYSIS,L_MAKEICE
USE YOMIODSSA, ONLY : C_GRIB_FILE
USE YOMARRAYS, ONLY : TSURF    ,OROGRAPHY,TD2M     ,RH2M     ,&
            &FG_INPUT_FIELD,REF_FIELD
USE YOMFIELDS, ONLY : NLEN_FIELDS,NUM_FIELDS,FIELDS   ,NFIELD_LEN,&
            &NFIELD_CODE,NFIELD_DATE,NFIELD_TIME,NFIELD_FILE,&
            &NLEN_FIELDS,NUM_FIELDS,FIELDS   ,NFIELD_LEN,&
            &NFIELD_CODE,NFIELD_DATE,NFIELD_TIME,NFIELD_FILE
use yomiod, only : nout, nstderr


IMPLICIT NONE


!**   SUBROUTINE INIT2M - INITIALISE T2M ANALYSIS

!     D. VASILJEVIC     ECMWF     12/10/87 (O/I snow analysis)
!     S. SAARINEN       ECMWF     30/11/95 (revised snow analysis)
!     S. SAARINEN       ECMWF      1/10/97 (T2M analysis)

!**   PURPOSE
!     -------

!        TO INITIALISE T2M ANALYSIS

!**   INTERFACE
!     ---------

!        CALL INIT2M

!-----------------------------------------------------------------------


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "field2array.h"
#include "scan_cma_odb.h"
#include "memory_usage.h"
#include "statsr.h"
#include "scan_ddr_odb.h"
#include "coordinates.h"
#include "free_mem.h"
END INTERFACE


INTEGER_M :: i_field_no, i_ptr_field
INTEGER_M :: i_num_gribfiles
INTEGER_M :: i_changed
INTEGER_M :: icode
character(len=30) CL_icode_str

INTEGER_M :: j, jf
character(len=30) CL_varname

logical LL_FIELD_NOT_FOUND


!-----------------------------------------------------------------------

!        1.       SNOW ANALYSIS INITIALISATION
!                 ----------------------------

1 CONTINUE

!*          1.1   Read FIELDS-array from several GRIB-files.
!                 After that read observation CMA-file.

110 continue
C_grib_file(1) = C_fg_fields
C_grib_file(2) = C_orography
C_grib_file(3) = C_reference

if (L_use_reference) then
  i_num_gribfiles = 3
else
  i_num_gribfiles = 2
  C_grib_file(3) = '/dev/null'
endif


!*          1.2   Scan CMA/DDRs to get obs.file date and time

120 continue
call SCAN_DDR_ODB

!*          1.3   Get resolution to be used and initialize coordinates

131 continue
j = 1
call COORDINATES(j)


!*          1.4 Open GRIB-files and retrieve initial information
!               to aid the memory allocation

132 continue
call GETFIELDS(i_num_gribfiles, j, i_ptr_field)


!*          1.1.3  Print statistics about the GRIB-fields just read


write(NOUT,'(1x,a,i12,a,i12)')&
     &'Global field vector''s space utilization =',&
     &i_ptr_field, ' out of allocated ',nlen_fields

write(NOUT,1000)&
     &'Field','Code','Variable name          ',&
     &'Length',&
     &'Date', 'Time',&
     &'File#', 'Filename'

do jf=1,num_fields
  if (nfield_code(jf) == 129) then
    CL_varname = '  Z (Geopotential/orography)'
  else if (nfield_code(jf) == 167) then
    CL_varname = ' 2T (2 meter temperature)'
  else if (nfield_code(jf) == 168) then
    CL_varname = ' 2D (2 meter dew point)'
  else if (nfield_code(jf) == 172) then
    CL_varname = 'LSM (Land/sea mask)'
  else if (nfield_code(jf) == 139) then
    CL_varname = ' ST (surface temperature)'
  else if (nfield_code(jf) == 157) then
    CL_varname = ' RH (relative humidity)'
  else
    CL_varname = '??? (Unsupported GRIB-field)'
  endif

  j = nfield_file(jf)

  write(NOUT,1001)&
   &jf, nfield_code(jf), CL_varname, &
   &nfield_len(jf), &
   &nfield_date(jf), nfield_time(jf)*100,&
   &j, trim(adjustl(C_GRIB_FILE(nfield_file(jf))))
enddo

1000 format(1x,a5,2x,a5,2x,a30,2x,a12,2x,a8,2x,a6  ,2x,a5,2x,a)
1001 format(1x,i5,2x,i5,2x,a30,2x,i12,2x,i8,2x,i6.6,2x,i5,2x,a)


!*          1.4   Copy/expand data from FIELDS-array to 
!                 grid data variable arrays

140 CONTINUE
LL_field_not_found = .FALSE.


!*          1.4.1 Land/sea mask 
!                 This MUST be done first, since LSMASK is used in STATSR

141 CONTINUE
i_field_no = 0
FIELD_LOOP_141: do jf=1,num_fields
  if (nfield_code(jf) == 172) then
    i_field_no = jf
    exit FIELD_LOOP_141
  endif
enddo FIELD_LOOP_141

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'LAND_SEA_MASK',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))
else
  write(NSTDERR,*)'*** Error: Land/sea mask not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.2 Surface temperature to account ice via adjusting land/sea masks

142 CONTINUE
i_field_no = 0
FIELD_LOOP_142: do jf=1,num_fields
  if (L_makeice .and.&
   &nfield_code(jf) == 139.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
    i_field_no = jf
    exit FIELD_LOOP_142
  endif
enddo FIELD_LOOP_142

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'T_SURF',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('SURFACE_TEMPERATURE',TSURF)
else
  if (L_makeice) then
    write(NSTDERR,*)'*** Error: Surface temperature not found'
    LL_field_not_found = .TRUE.
  else
    write(NOUT,*)'*** Warning: Surface temperature will not be used'
  endif
endif

!*          1.4.3 Geopotential

143 CONTINUE
i_field_no = 0
FIELD_LOOP_143: do jf=1,num_fields
  if (nfield_code(jf) == 129.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_orography) then
    i_field_no = jf
    exit FIELD_LOOP_143
  endif
enddo FIELD_LOOP_143

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'OROGRAPHY',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('OROGRAPHY',OROGRAPHY)
else
  write(NSTDERR,*)'*** Error: Geopotential/orography not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.4 2M TEMPERATURE FILE (EITHER GUESS/ANALYSIS 2M
!                 TEMPERATURE POST-PROCESSED OR 2M TEMPERATURE
!                 ANALYSIS)

144 CONTINUE
i_field_no = 0
FIELD_LOOP_144: do jf=1,num_fields
  if (nfield_code(jf) == 167.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
    i_field_no = jf
    exit FIELD_LOOP_144
  endif
enddo FIELD_LOOP_144

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'FG_INPUT_FIELD',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('2 meter TEMPERATURE',FG_INPUT_FIELD)
else
  write(NSTDERR,*)'*** Error: 2 meter temperature not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.5 2M DEW POINT TEMPERATURE
!                 (must become AFTER the T2M, since RH2M will be
!                  created in routine FIELD2ARRAY() using BOTH 
!                  of the T2M and TD2M variable entries)

145 CONTINUE

if (L_rh2m_analysis) then
  i_field_no = 0
  FIELD_LOOP_145: do jf=1,num_fields
    if (nfield_code(jf) == 168.and.&
     &C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
      i_field_no = jf
      exit FIELD_LOOP_145
    endif
  enddo FIELD_LOOP_145

  if (i_field_no > 0) then
    i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
    call FIELD2ARRAY(NOUT,&
     &'TD_2M',&
     &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

    call statsr('2 meter DEW POINT TEMPERATURE',TD2M)
!--   Since FIELD2ARRAY generated us RH2M f.g. field, lets see some stat. on it
    call statsr('2 meter relative humidity (generated)',RH2M)
  else
    write(NSTDERR,*)'*** Error: 2 meter dew point temperature not found'
    LL_field_not_found = .TRUE.
  endif
endif                     ! if (L_rh2m_analysis) then

!*          1.4.8 Read some reference result field from unknown source
!                 *** This for debugging only ***

148 continue
icode = 167
CL_icode_str = 'T2M_REFERENCE'
if (L_rh2m_analysis) then
  icode = 157
  CL_icode_str = 'RH2M_REFERENCE'
endif
i_field_no = 0
FIELD_LOOP_148: do jf=1,num_fields
  if (nfield_code(jf) == icode .and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_reference) then
    i_field_no = jf
    exit FIELD_LOOP_148
  endif
enddo FIELD_LOOP_148

if (i_field_no > 0.and. L_use_reference) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'REFERENCE_FIELD',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr(trim(CL_icode_str),REF_FIELD)
else if (L_use_reference) then
  write(NOUT,*)'*** Warning: Reference field not found'
  L_use_reference = .FALSE. ! Disable the use of it now
endif


!*          1.4.10 Check for errors and free some memory


1410 continue
if (LL_field_not_found) then
  call ENDRUN
endif

call FREE_MEM('FIELDS.fields')
nlen_fields = 0


!*          2.0 Scan observations and remove inapplicable


200 continue
call SCAN_CMA_ODB

write(NOUT,*) 'INIT2M: Obs. existence status after SCAN_CMA'
write(NOUT,*)'L_use_t2m_obs  = ',L_use_t2m_obs
if (L_rh2m_analysis) then
  write(NOUT,*)'L_use_rh2m_obs = ',L_use_rh2m_obs
endif
write(NOUT,*)'L_use_obs      = ',L_use_obs

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE INIT2M
