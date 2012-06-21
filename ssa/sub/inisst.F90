SUBROUTINE INISST

#include "tsmbkind.h"

USE COMPHY   , ONLY : G,r_RKELVN
USE YOMSSA   , ONLY : C_FG_FIELDS,&
            &C_OROGRAPHY,C_PERSISTENCE,&
            &C_CLIMATE,C_REFERENCE,C_OROGRAPHY,&
            &C_PERSISTENCE,C_CLIMATE,C_REFERENCE,L_USE_SDEPTH_OBS,&
            &L_USE_SFALL_OBS,L_USE_OBS,LSMASK_FROM_CLIMATE,&
            &L_USE_REFERENCE,L_USE_SDEPTH_OBS,L_USE_SFALL_OBS,&
            &L_USE_OBS,LSMASK_FROM_CLIMATE,L_USE_REFERENCE,&
            &NANDAT,NANTIM
USE YOMIODSSA, ONLY : JP_MAX_NGRIB_FILES,C_GRIB_FILE
USE YOMARRAYS, ONLY : OROGRAPHY,T2M      ,SD_FIELD_PERS,&
            &SD_FIELD_CLIM,FG_INPUT_FIELD,REF_FIELD,LAKEMASK,LANAL_NMC,&
            &ALAT,RLATLON,LSMASK
USE YOMFIELDS, ONLY : NLEN_FIELDS,NUM_FIELDS,FIELDS   ,NFIELD_LEN,&
            &NFIELD_CODE,NFIELD_DATE,NFIELD_TIME,NFIELD_FILE,&
            &NLEN_FIELDS,NUM_FIELDS,FIELDS   ,NFIELD_LEN,&
            &NFIELD_CODE,NFIELD_DATE,NFIELD_TIME,NFIELD_FILE
USE COMRES   , ONLY : NDGL,  NLOEN    ,NLAT_PTR
use yomiod, only : nout, nstderr
use yomsst
implicit none
! === END OF INTERFACE BLOCK ===

!**   SUBROUTINE INISSST - INITIALISE SNOW ANALYSIS

!     D. VASILJEVIC     ECMWF     12/10/87
!     S. SAARINEN       ECMWF     30/11/95 (revised)

!**   PURPOSE
!     -------

!        TO INITIALISE SNOW ANALYSIS

!**   INTERFACE
!     ---------

!        CALL INISST

!        INISST IS CALLED FROM AASSA.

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


INTERFACE
#include "field2array.h"
#include "scan_cma.h"
#include "memory_usage.h"
#include "statsr.h"
#include "scan_ddr.h"
#include "coordinates.h"
#include "free_mem.h"
END INTERFACE


INTEGER_M i_field_no, i_ptr_field
INTEGER_M i_num_gribfiles
INTEGER_M i_changed
INTEGER_M i_grid_curlat,i

INTEGER_M j, jf,jlat,jlon
character(len=30) CL_varname*30
REAL_B zlat,zlon
logical LL_FIELD_NOT_FOUND
logical llgreat_lakes,llcaspian_sea
character(len=len(C_climate)) CL_landsea_file


!       0. Initialising constants on YOMSST


tmpice = r_RKELVN-1.7_JPRB
tmpcon = r_RKELVN+1.0_JPRB
tmpeps = 0.01_JPRB
rsmice = 0.55_JPRB
rsmissing = -9999._JPRB
! NOTE: Same value as in IFS module YOESOIL
rcimin=0.2_JPRB


!-----------------------------------------------------------------------

!        1.       SNOW ANALYSIS INITIALISATION
!                 ----------------------------

!*          1.1   Read FIELDS-array from several GRIB-files.

C_grib_file(1) = C_fg_fields
C_grib_file(2) = C_orography
C_grib_file(3) = 'clake'
C_grib_file(4) = 'sst_clim_gg'
C_grib_file(5) = 'sic_clim_gg'
C_grib_file(6) = 'sst_nmc_gg'
C_grib_file(7) = 'ice_nmc_gg'

i_num_gribfiles = 5
if(lsstnmc) i_num_gribfiles = i_num_gribfiles+1
if(licenmc) i_num_gribfiles = i_num_gribfiles+1



!*          1.1   Get resolution to be used and initialize coordinates

j = 1
call COORDINATES(j)


!*          1.2  Interpolate some fields from regular to gaussian grid
call reg_to_gg

!*          1.4 Open GRIB-files and retrieve initial information
!               to aid the memory allocation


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
  else if (nfield_code(jf) == 139) then
    CL_varname = ' ST (Surface temperature)'
  else if (nfield_code(jf) == 172) then
    CL_varname = 'LSM (Land/sea mask)'
  else if (nfield_code(jf) == 31) then
    CL_varname = 'ICE (Ice cover)'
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

LL_field_not_found = .FALSE.

CL_landsea_file = C_orography
write(NOUT,*)&
 &'INISST: Land/sea mask will be taken from the file="'//&
 &trim(adjustl(CL_landsea_file))//'"'     
      

!*          1.4.1 Land/sea mask 

i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 172.and.&
   &C_GRIB_FILE(nfield_file(jf)) == CL_landsea_file) then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'LAND_SEA_MASK',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))
else
  write(nstderr,*) '*** Error: Land/sea mask not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.2 Geopotential

i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 129.and.&
   &C_GRIB_FILE(nfield_file(jf)) == C_orography) then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'OROGRAPHY',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: Geopotential/orography not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.3 Lake mask

i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 26.and.&
   &C_GRIB_FILE(nfield_file(jf)) == 'clake') then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'LAKEMASK',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))
else
  write(nstderr,*) '*** Error: Lake mask not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.4a First Guess SST

i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 34&
   & .and. C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'FG_SST',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: SST FG not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.4b First Guess Sea Ice

i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 31&
   & .and. C_GRIB_FILE(nfield_file(jf)) == C_fg_fields) then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'FG_CI',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: Sea-ice fraction FG not found'
  LL_field_not_found = .TRUE.
endif

!*          1.4.5 NMC SST


i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 139&
   & .and. C_GRIB_FILE(nfield_file(jf)) == 'sst_nmc_gg') then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'SST_NMC',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: NMC SST not found'
  if(lsstnmc) LL_field_not_found = .TRUE.
endif

!*          1.4.5 NMC ICE


i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 31&
   & .and. C_GRIB_FILE(nfield_file(jf)) == 'ice_nmc_gg') then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'SICE_NMC',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: NMC ICE not found'
  if(licenmc) LL_field_not_found = .TRUE.
endif

!*          1.4.5 SST CLIMATE


i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 167&
   & .and. C_GRIB_FILE(nfield_file(jf)) == 'sst_clim_gg') then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'SST_CLIMATE',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: SST climate not found'
  LL_field_not_found = .TRUE.
endif

i_field_no = 0
do jf=1,num_fields
  if (nfield_code(jf) == 31&
   & .and. C_GRIB_FILE(nfield_file(jf)) == 'sic_clim_gg') then
    i_field_no = jf
    exit
  endif
enddo

if (i_field_no > 0) then
  i_ptr_field = sum(nfield_len(1:i_field_no)) - nfield_len(i_field_no)
  call FIELD2ARRAY(NOUT, 'SICE_CLIMATE',&
   &fields(i_ptr_field+1:i_ptr_field+nfield_len(i_field_no)))

else
  write(nstderr,*) '*** Error: ICE climate not found'
  LL_field_not_found = .TRUE.
endif



!*          1.4.10 Check for errors and free some memory


if (LL_field_not_found) then
  call ENDRUN
endif

call FREE_MEM('FIELDS.fields')
nlen_fields = 0

!*          2.0 Initialize some contants used in sst analysis

!           2.1 Initialize mask indicating area covered by NMC SST analysis

latitudes:do jlat=1,NDGL
  ZLAT = ALAT(JLAT)
  i_grid_curlat = NLAT_PTR(JLAT)
  longitudes:do jlon=1,nloen(jlat)
    i = i_grid_curlat + JLON
    zlon = RLATLON(2,i)
    llgreat_lakes  = zlat < 50 .and. zlat > 40  .and.&
     & zlon > -92   .and. zlon < -75
    llcaspian_sea  = zlat < 50 .and. zlat > 35  .and.&
     & zlon > 45   .and. zlon < 55
    LANAL_NMC(i) = .not. LSMASK(i) .and.&
     & ( .not. LAKEMASK(i) .or. llgreat_lakes .or. llcaspian_sea)
    enddo longitudes
enddo latitudes
  
 
RETURN
END SUBROUTINE INISST
