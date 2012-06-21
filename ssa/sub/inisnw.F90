SUBROUTINE INISNW

#include "tsmbkind.h"

USE COMPHY   , ONLY : G
USE YOMSSA   , ONLY : C_FG_FIELDS,C_OROGRAPHY,C_PERSISTENCE,&
            &C_CLIMATE,C_REFERENCE,C_FG_FIELDS,C_OROGRAPHY,&
            &C_PERSISTENCE,C_CLIMATE,C_REFERENCE,L_USE_SDEPTH_OBS,&
            &L_USE_SFALL_OBS,L_USE_OBS,LSMASK_FROM_CLIMATE,&
            &L_USE_REFERENCE,L_USE_SDEPTH_OBS,L_USE_SFALL_OBS,&
            &L_USE_OBS,LSMASK_FROM_CLIMATE,L_USE_REFERENCE
USE YOMIODSSA, ONLY : JP_MAX_NGRIB_FILES,C_GRIB_FILE
USE YOMARRAYS, ONLY : OROGRAPHY,T2M      ,SD_FIELD_PERS,&
            &SD_FIELD_CLIM,FG_INPUT_FIELD,REF_FIELD,SNOW_DENSITY
USE YOMFIELDS, ONLY : NLEN_FIELDS,NUM_FIELDS,FIELDS   ,NFIELD_LEN,&
            &NFIELD_CODE,NFIELD_DATE,NFIELD_TIME,NFIELD_FILE,&
            &NLEN_FIELDS,NUM_FIELDS,FIELDS   ,NFIELD_LEN,&
            &NFIELD_CODE,NFIELD_DATE,NFIELD_TIME,NFIELD_FILE
USE COMOBS   , ONLY : MOBSFILE_DATE,MOBSFILE_DATE
use yomiod, only : nout, nstderr


IMPLICIT NONE


!**   SUBROUTINE INISNW - INITIALISE SNOW ANALYSIS

!     D. VASILJEVIC     ECMWF     12/10/87
!     S. SAARINEN       ECMWF     30/11/95 (revised)

!**   PURPOSE
!     -------

!        TO INITIALISE SNOW ANALYSIS

!**   INTERFACE
!     ---------

!        CALL INISNW

!        INISNW IS CALLED FROM AASSA.

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        ZEROAR  - SET ARRAYS TO 0

!     HISTORY
!     -------

!     SS951130 - Paving the road for Fortran-90
!     PU920128 - USE SEPARATE GRID POINT 2M FIELD FILE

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

INTEGER_M :: j, jf
character(len=30) CL_varname*30
INTEGER_M :: i_climate_month, itmp_month

logical LL_FIELD_NOT_FOUND
character(len=len(C_climate)) CL_landsea_file


!-----------------------------------------------------------------------

!        1.       SNOW ANALYSIS INITIALISATION
!                 ----------------------------

1 CONTINUE

!*          1.1   Read FIELDS-array from several GRIB-files.
!                 After that read observation CMA-file.

110 continue
C_grib_file(1) = C_fg_fields
C_grib_file(2) = C_orography
C_grib_file(3) = C_persistence
C_grib_file(4) = C_climate
C_grib_file(5) = C_reference

if (L_use_reference) then
  i_num_gribfiles = 5
else
  i_num_gribfiles = 4
  C_grib_file(5) = '/dev/null'
endif


!*          1.2   Scan CMA/DDRs to get obs.file date and time
!                 for correct climate month field extraction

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
  else if (nfield_code(jf) == 141) then
    CL_varname = ' SD (Snow depth)'
  else if (nfield_code(jf) == 167) then
    CL_varname = ' 2T (2 meter temperature)'
  else if (nfield_code(jf) == 172) then
    CL_varname = 'LSM (Land/sea mask)'
  else if (nfield_code(jf) == 144) then
    CL_varname = ' SF (Snowfall)'
  else if (nfield_code(jf) == 33) then
    CL_varname = ' RSN (Snow density)'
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

i_climate_month = mod(mobsfile_date,10000)/100
write(NOUT,*)'INISNW: Climate month=',i_climate_month


!*          1.4   Copy/expand data from FIELDS-array to 
!                 grid data variable arrays

140 CONTINUE
LL_field_not_found = .FALSE.

if (LSMASK_from_climate) then
  CL_landsea_file = C_climate
  write(NOUT,'(1x,a)')&
   &'INISNW: Land/sea mask will be taken from the CLIMATE-file="'//&
   &trim(adjustl(CL_landsea_file))//'"'     
else
  CL_landsea_file = C_orography
  write(NOUT,*)&
   &'INISNW: Land/sea mask will be taken from the file="'//&
   &trim(adjustl(CL_landsea_file))//'"'     
endif


!*          1.4.1 Land/sea mask 
!                 This MUST be done first, since LSMASK is used in STATSR

141 CONTINUE
i_field_no = 0
FIELD_LOOP_141: do jf=1,num_fields
  if (nfield_code(jf) == 172.and.&
   &C_GRIB_FILE(nfield_file(jf)) == CL_landsea_file) then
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
  write(nstderr,*)'*** Error: Land/sea mask not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.2 Geopotential

142 CONTINUE
i_field_no = 0
FIELD_LOOP_142: do jf=1,num_fields
  if (nfield_code(jf) == 129.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_orography) then
    i_field_no = jf
    exit FIELD_LOOP_142
  endif
enddo FIELD_LOOP_142

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'OROGRAPHY',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('OROGRAPHY',OROGRAPHY)
else
  write(nstderr,*)'*** Error: Geopotential/orography not found'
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
   &'T_2M',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('2 meter TEMPERATURE',T2M)
else
  write(nstderr,*)'*** Error: 2 meter temperature not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.5 Snow depth (from persistence analysis)

145 continue
i_field_no = 0
FIELD_LOOP_145: do jf=1,num_fields
  if (nfield_code(jf) == 141.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_persistence) then
    i_field_no = jf
    exit FIELD_LOOP_145
  endif
enddo FIELD_LOOP_145

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'PERSISTENT_SNOW_DEPTH',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('SNOW DEPTH (PERSISTENT)',SD_FIELD_PERS)
else
  write(nstderr,*)'*** Error: Persistent snow depth not found'
  LL_field_not_found = .TRUE.
endif


!*          1.4.6 Snow depth climate

146 continue
i_field_no = 0
FIELD_LOOP_146: do jf=1,num_fields
  itmp_month = mod(nfield_date(jf),10000)/100
  if (nfield_code(jf) == 141.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_climate ) then
    i_field_no = jf
    exit FIELD_LOOP_146
  endif
enddo FIELD_LOOP_146

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'CLIMATE_SNOW_DEPTH',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('SNOW DEPTH (CLIMATE)',SD_FIELD_CLIM)
else
  write(nstderr,*)'*** Error: Climate snow depth not found'
  LL_field_not_found = .TRUE.
endif


!*          1.4.7 First guess snow depth from forecast (in case it's needed)

147 continue
i_field_no = 0
FIELD_LOOP_147: do jf=1,num_fields
  if (nfield_code(jf) == 141.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
    i_field_no = jf
    exit FIELD_LOOP_147
  endif
enddo FIELD_LOOP_147

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'FG_INPUT_FIELD',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('SNOW DEPTH (FG_INPUT_FIELD)',FG_INPUT_FIELD)
else
  write(nstderr,*)'*** Error: Input snow depth f.g. field not found'
  LL_field_not_found = .TRUE.
endif


!*          1.4.8 Read the reference result field from old O/I
!                 *** This for debugging only ***

148 continue
i_field_no = 0
FIELD_LOOP_148: do jf=1,num_fields
  if (nfield_code(jf) == 141.and.&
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

  call statsr('SNOW_DEPTH_REFERENCE',REF_FIELD)
else if (L_use_reference) then
  write(NOUT,*)'*** Warning: Reference field not found'
  L_use_reference = .FALSE. ! Disable the use of it now
endif

!*          1.4.9 First guess snow density

149 continue
i_field_no = 0
FIELD_LOOP_149: do jf=1,num_fields
  if (nfield_code(jf) == 33.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
    i_field_no = jf
    exit FIELD_LOOP_149
  endif
enddo FIELD_LOOP_149

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT,&
   &'SNOW_DENSITY',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

  call statsr('SNOW DENSITY (FG FIELD)',SNOW_DENSITY)
else
  write(nstderr,*)'*** Error: Input snow density f.g. field not found'
  LL_field_not_found = .TRUE.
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

write(NOUT,*) 'INISNW: Obs. existence status after SCAN_CMA'
write(NOUT,*)'L_use_sdepth_obs = ',L_use_sdepth_obs
write(NOUT,*)'L_use_sfall_obs  = ',L_use_sfall_obs
write(NOUT,*)'L_use_obs        = ',L_use_obs


!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE INISNW
