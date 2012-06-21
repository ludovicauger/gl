SUBROUTINE output(LDFDB, CDFILENAME)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : C_PERSISTENCE,C_OUTPUT_FIELD,CNMEXP   ,&
            &C_PERSISTENCE,C_OUTPUT_FIELD,NGRIB_DEBUG,&
            &NGRIB_ENCODE_BITS,MODEL_ID ,&
            &NANDAT, NANTIM, NANCLASS, NANTYPE, &
            &NMAXSCAN , L_EXPANDED_GRID,L_USE_REFERENCE,&
            &L_SNOW_ANALYSIS,L_T2M_ANALYSIS,L_RH2M_ANALYSIS,&
            &L_MAKEICE,L_OI,L_SST_ANALYSIS
USE YOMFIELDS, ONLY : NLEN_ONE_FIELD
use yomiod, only : nout,nstderr
use yomsst, only : nssmidates,mssmidates,mssmisatid,nmcgrid,nmcdate,&
 & lssmidata,lsstnmc
IMPLICIT NONE

logical, intent(in)  :: LDFDB
character*(*), intent(in), optional :: CDFILENAME

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "array2field.h"
#include "alloc_mem.h"
#include "updcal.h"
END INTERFACE


INTEGER_M ::  i_unit, i_ret
INTEGER_M ::  inum_fields
INTEGER_M ::  idate, itime, iclass, itype, iexpid, itime_period
INTEGER_M ::  idate_new, itime_new, iclass_new, itype_new, iexpid_new
INTEGER_M ::  ibuflen, ibuflen_size, icode, jscan,j
INTEGER_M, parameter :: info_len = 22
INTEGER_M ::  info(info_len)
INTEGER_M, parameter :: jplocal17=11
INTEGER_M  ilocal17(jplocal17),imissing(1)
REAL_B ::     OUTPUT_FIELD(nlen_one_field)
character*80 CL_FILE
character*1 CL_gribex_oper
character*1 clscan

inum_fields = 1
call GRSDBG(Ngrib_debug)

write(NOUT,*)'OUTPUT: Reading template file="'//&
     &trim(adjustl(C_persistence))//'" ...'

call GRIB_OPEN(i_unit, C_persistence, 'rB', info, info_len, i_ret)

idate = info(11) ! YYYYMMDD
itime = info(12) ! HHMM

iclass = info(20) ! MARS class
itype  = info(21) ! MARS type
iexpid = info(22) ! MARS expid

if (L_expanded_grid) then
  CL_gribex_oper = 'R'
else
  CL_gribex_oper = 'D'
endif

ibuflen_size = 1
call GRIB_READ(i_unit,&
     &OUTPUT_FIELD, nlen_one_field,&
     &ibuflen, ibuflen_size,&
     &icode, idate, itime,&
     &CL_gribex_oper, inum_fields, i_ret)

call GRIB_CLOSE(i_unit,i_ret)

imissing=-9999
call grib_set('missing_data_off',imissing,1)

write(NOUT,'(1x,a,i8.8,a,i4.4,a)')'OUTPUT:Template Date=',idate,', Time=',itime
! Force analysis date to the one specified by namelist.
idate_new  = NANDAT                    ! yyyymmdd From NAMELIST
itime_new  = int(NANTIM/10000)*100     ! hhmm From NAMELIST
iclass_new = NANCLASS ! From NAMELIST
itype_new  = NANTYPE  ! From NAMELIST
if ( CNMEXP  ==  '    ' ) then
  iexpid_new = iexpid
else
  read(CNMEXP,'(A4)') iexpid_new
endif

! create local section for sst data
if (l_sst_analysis) then
  ilocal17(:) = 0
  if (lsstnmc) then
    ilocal17(1) = nmcdate
    ilocal17(2) = nmcgrid
  endif
  if(lssmidata) then
    ilocal17(3) = nssmidates
    do j=1,min(nssmidates,4)
      ilocal17(2+2*j) = mssmidates(j)
      ilocal17(3+2*j) = mssmisatid(j)
    enddo
  endif
  call grib_set('local17',ilocal17,jplocal17)
endif

write(NOUT,'(1x,a,a)')          'OUTPUT: Experiment id=',iexpid_new
write(NOUT,'(1x,a,i8.8,a,i4.4)')'        Date =',idate_new, ', Time=',itime_new
write(NOUT,'(1x,a,i6,a,i4)')    '        Class=',iclass_new,', Type=',itype_new


!**   Write a GRIB-file. 


!     The following fields will (in the listed order) appear in the file:

!**   Snow analysis (L_snow_analysis == .TRUE.)

!      1) Analysis snow depth
!      2) First guess snow depth (obtained normally from snowfall analysis)
!      3) Climate snow depth
!      4) Persistent snow depth
!      5) First guess 2 meter temperature
!      6) Calculated snowfall field
!      7) Geopotential
!      8) Land/sea mask
!      9) Melting (RMELTING)
!     10) Snow depth increment (RINCR from the latest SUCSNW)

!     The following two are printed only if "L_use_reference" ==.TRUE.

!     11) The old O/I snow depth field
!     12) Difference between current snow depth field and old O/I

!**   T2M analysis (L_t2m_analysis == .TRUE.)

!      1) Analysis 2 meter temperature
!      2) Analysis 2 meter temperature input background field
!      3) Analysis 2 meter temperature absolute total increment ABS(analysis - bg)
!      4) Analysis 2 meter temperature total increment (analysis - bg)
!      5) Analysis 2 meter temperature increment#NMAXSCAN
!      6) Analysis 2 meter temperature increment#(NMAXSCAN-1)
!      ...
!     4+NMAXSCAN) Analysis 2 meter temperature increment#1
!     4+NMAXSCAN+1) Geopotential
!     4+NMAXSCAN+2) Land/sea mask
!     4+NMAXSCAN+3) Adjusted land/sea mask with ice cover (value = 2)
!     4+NMAXSCAN+4) Input Surface temperature field TSURF
!     4+NMAXSCAN+5) Reference T2M field (if available/requested)
!     4+NMAXSCAN+6) Analysis minus reference T2M field (if available/requested)

!**   RH2M analysis (L_rh2m_analysis == .TRUE.)

!      1) Analysis 2 meter rel. humid.
!      2) Analysis 2 meter rel. humid. input background field (generated from T2M & TD2M)
!      3) Analysis 2 meter rel. humid. absolute total increment ABS(analysis - bg)
!      4) Analysis 2 meter rel. humid. total increment (analysis - bg)
!      5) Analysis 2 meter rel. humidity increment#NMAXSCAN
!      6) Analysis 2 meter rel. humidity increment#(NMAXSCAN-1)
!      ...
!     4+NMAXSCAN) Analysis 2 meter rel. humidity increment#1
!     4+NMAXSCAN+1) Geopotential
!     4+NMAXSCAN+2) Land/sea mask
!     4+NMAXSCAN+3) Adjusted land/sea mask with ice cover (value = 2)
!     4+NMAXSCAN+4) Input background field T2M
!     4+NMAXSCAN+5) Input background field TD2M (dew point at 2 meter)
!     4+NMAXSCAN+6) Input Surface temperature field TSURF
!     4+NMAXSCAN+7) Reference RH2M field (if available/requested)
!     4+NMAXSCAN+8) Analysis minus reference RH2M field (if available/requested)

!     For field data base request (LDFDB=.TRUE.), only the first
!     field is outputted.


if (present(CDFILENAME)) then
  CL_FILE = CDFILENAME
else
  CL_FILE = C_OUTPUT_FIELD
endif

write(NOUT,*)'OUTPUT: Writing "'//trim(adjustl(CL_FILE))//'" ...'

call GRIB_OPEN(i_unit, CL_FILE, 'wB', info, 0, i_ret)

100 continue
!--   1) Analysis snow depth or
!        Analysis 2 meter temperature or
!        Analysis 2 meter relative humidity (in %)

!--   The following enforces the nsec1(16) to be zero in analysis GRIB-output
itime_period = 0

if (L_snow_analysis) then
  call DO_IT_ALL(141, 'SNOW_DEPTH', i_ret)
  call DO_IT_ALL( 33, 'SNOW_DENSITY', i_ret)
else if (L_t2m_analysis) then
  call DO_IT_ALL(167,'T_2M',i_ret)
else if (L_rh2m_analysis) then
  call DO_IT_ALL(157,'RH_2M',i_ret)
else if (L_sst_analysis) then
  imissing=-9999
  call grib_set('missing_data_on',imissing,1)
  call DO_IT_ALL(34,'T_SURF',i_ret)
  call DO_IT_ALL(31,'SICE',i_ret)
  call grib_set('missing_data_off',imissing,1)
endif

if (LDFDB) goto 9999

!--   The following disables any changes to be made to the nsec1(16) entry
itime_period = -1

200 continue
!--   2) First guess snow depth from f.c. (even if NOT used by the SSA) or
!        Analysis 2 meter temperature input background field or
!        Analysis 2 meter rel. humid. input background field (generated from T2M & TD2M)

icode = 0

if (L_snow_analysis) then
  icode = 141
else if (L_t2m_analysis) then
  icode = 167
else if (L_rh2m_analysis) then
  icode = 157
endif

if (icode>0) call DO_IT_ALL(icode,'FG_INPUT_FIELD',i_ret,'FGIN')

300 continue
!--   3) Climate snow depth or
!        Analysis 2 meter temperature absolute total increment ABS(analysis - bg) or
!        Analysis 2 meter rel. humid. absolute total increment ABS(analysis - bg)

if (L_snow_analysis) then
  call DO_IT_ALL(141,'CLIMATE_SNOW_DEPTH',i_ret,'CLIM')
else if (L_t2m_analysis) then
  call DO_IT_ALL(130,'ABS_TOTAL_INCREMENT',i_ret,'ABST')
else if (L_rh2m_analysis) then
!--      Use % of vegetation; although unrelated, it's good for increments;
!        And simplifies MetView filtering
!--      call DO_IT_ALL(157,'ABS_TOTAL_INCREMENT',i_ret,'ABST')
  call DO_IT_ALL(199,'ABS_TOTAL_INCREMENT',i_ret,'ABST')
endif

400 continue
!--   4) Persistent snow depth or
!        Analysis 2 meter temperature total increment (analysis - bg) or
!        Analysis 2 meter rel. humid. total increment (analysis - bg)

if (L_snow_analysis) then
  call DO_IT_ALL(141,'PERSISTENT_SNOW_DEPTH',i_ret,'PERS')
else if (L_t2m_analysis) then
  if (L_OI) then
    call DO_IT_ALL(130,'TOTAL_INCREMENT',i_ret,' O/I')
  else
    call DO_IT_ALL(130,'TOTAL_INCREMENT',i_ret,'TOTA')
  endif
else if (L_rh2m_analysis) then
!--      Use % of vegetation; although unrelated, it's good for increments;
!        And simplifies MetView filtering
!--      call DO_IT_ALL(157,'TOTAL_INCREMENT',i_ret,'TOTA')
  if (L_OI) then
    call DO_IT_ALL(199,'TOTAL_INCREMENT',i_ret,' O/I')
  else
    call DO_IT_ALL(199,'TOTAL_INCREMENT',i_ret,'TOTA')
  endif
endif

500 continue
!--   5) First guess 2 meter temperature (snow analysis)
!        Analysis 2 meter temperature increment#JSCAN (loop) or
!        Analysis 2 meter rel. humid. increment#JSCAN (loop)

jscan = NMAXSCAN
if (L_OI) jscan = 0
510 continue
if (L_t2m_analysis .or. L_rh2m_analysis) then
  if (jscan <= 0) goto 700 ! Geopotential at 700
  write(clscan,'(i1)') jscan
endif

if (L_snow_analysis) then
  call DO_IT_ALL(167,'T_2M',i_ret,'T_2M')
else if (L_t2m_analysis) then
  call DO_IT_ALL(130,'INCREMENT#'//clscan,i_ret,'INC'//clscan)
else if (L_rh2m_analysis) then
!--      Use % of vegetation; although unrelated, it's good for increments;
!        And simplifies MetView filtering
!--      call DO_IT_ALL(157,'INCREMENT#'//clscan,i_ret,'INC'//clscan)
  call DO_IT_ALL(199,'INCREMENT#'//clscan,i_ret,'INC'//clscan)
endif

if (L_t2m_analysis .or. L_rh2m_analysis) then
  jscan = jscan - 1
  goto 510
endif

600 continue
!--   6) Calculated snowfall field or

if (L_snow_analysis) then
  call DO_IT_ALL(144,'SNOWFALL',i_ret,'SNFL')
endif

700 continue
!--   7) Geopotential AND if 2m relative humidity analysis, then also 
!        Input background field T2M   AND
!        Input background field TD2M (dew point at 2 meter) 

call DO_IT_ALL(129,'OROGRAPHY',i_ret,'OROG')

if (L_rh2m_analysis) then
  call DO_IT_ALL(167,'T_2M', i_ret,'T_2M')
  call DO_IT_ALL(145,'TD_2M',i_ret,'TD2M')
endif

800 continue
!--   8) Land/sea mask

call DO_IT_ALL(172,'LAND_SEA_MASK',i_ret,'LSEA')

if (L_makeice) then
  call DO_IT_ALL(172,'ADJUSTED_LAND_SEA_MASK',i_ret,'LICE')
  call DO_IT_ALL(139,'T_SURF',i_ret,'TSUR')
endif

900 continue
!--   9) Melting (RMELTING) (snow analysis)

if (L_snow_analysis) then
  call DO_IT_ALL(141,'MELTING',i_ret,'MELT')
endif

1000 continue
!--   10) Snow depth increment (RINCR from the latest SUCSNW)

if (L_snow_analysis) then
  call DO_IT_ALL(141,'INCREMENT',i_ret,'INCR')
endif

!***  

if (.not. L_use_reference) goto 9999

1100 continue
!--   11) The old O/I snow depth field (or related; in snow analysis)


icode = 0
if (L_snow_analysis) then
  icode = 141
else if (L_t2m_analysis) then
  icode = 167
else if (L_rh2m_analysis) then
  icode = 157
endif

if (icode>0) call DO_IT_ALL(icode,'REFERENCE_FIELD',i_ret,'REFR')

1200 continue
!--   12) Difference between current snow depth field and old O/I
!     *** NOTE: After this the REF_FIELD-array contains the difference

if (L_snow_analysis) then
  call DO_IT_ALL(141,'SNOW_DEPTH_NEW_MINUS_OLD',i_ret,'N-RF')
else if (L_t2m_analysis) then
  call DO_IT_ALL(130,'T2M_NEW_MINUS_OLD',i_ret,'N-RF')
else if (L_rh2m_analysis) then
  call DO_IT_ALL(199,'RH2M_NEW_MINUS_OLD',i_ret,'N-RF')
endif


!--   Finish GRIB output processing

9999 continue

call GRIB_CLOSE(i_unit, i_ret)
call GRSDBG(0)

CONTAINS

SUBROUTINE DO_IT_ALL(kcode, cdlabel, kret, cdexpid)

INTEGER_M, intent(in)          :: kcode
character(len=*), intent(in) :: cdlabel
INTEGER_M, intent(out)         :: kret
character(len=4), intent(in), optional :: cdexpid

INTEGER_M :: iexpid_local

kret = kcode
if (kcode < 0) return

if (present(cdexpid)) then
  read(cdexpid,'(a4)') iexpid_local
else
  iexpid_local = iexpid_new
endif

call ARRAY2FIELD(NOUT, cdlabel, OUTPUT_FIELD)

call GRIB_WRITE(i_unit,&
     &OUTPUT_FIELD, nlen_one_field, inum_fields,&
     &kcode, idate_new, itime_new,&
     &iclass_new, itype_new, iexpid_local,&
     &Ngrib_encode_bits, model_id,&
     &itime_period,&
     &kret)

if (kret < 0) then
  write(nstderr,*) 'output: grib_write returns error'
  call endrun
endif

END SUBROUTINE DO_IT_ALL

END SUBROUTINE output
