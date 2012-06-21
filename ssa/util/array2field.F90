SUBROUTINE array2field(KOUT, cd_name, pfield)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_FIELD_PRINT,L_SNOW_ANALYSIS,&
            &L_RH2M_ANALYSIS,L_FIELD_PRINT,L_SNOW_ANALYSIS,&
            &L_RH2M_ANALYSIS
USE YOMFIELDS, ONLY : NLEN_ONE_FIELD,NLEN_ONE_FIELD
USE YOMARRAYS, ONLY : RLSMASK_ADJ,RLSMASK  ,TSURF    ,RLATLON  ,&
            &OROGRAPHY,T2M      ,TD2M     ,RH2M     ,SD_FIELD_PERS,&
            &SD_FIELD_CLIM,SD_FIELD ,SF_FIELD ,RMELTING ,RINCR    ,&
            &SNOW_DENSITY,&
            &TOTALINCR,FG_INPUT_FIELD,REF_FIELD,SAVEINC,&
            &SST_NMC,SST_CLIMATE,SICE_CLIMATE ,SICE
USE COMPHY   , ONLY : G
USE COMRES   , ONLY : NDGL     ,NLOEN    ,NLAT_PTR
use yomnumc
use yomiod, only : nstderr


IMPLICIT NONE

INTEGER_M, intent(in)       :: KOUT
character*(*), intent(in) :: cd_name
REAL_B, intent(out)         :: pfield(:)

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "print_field.h"
#include "memory_usage.h"
#include "truncdiff.h"
END INTERFACE

REAL_B, POINTER :: z(:)
REAL_B, allocatable, TARGET :: ztmpfield(:)
INTEGER_M :: j, jlat, jlon, i_grid_ptr
INTEGER_M :: imin(1), imax(1), jscan
logical LL_mm2m
REAL_B :: ztol
character(len=80) clname
character*1 clscan

#include "stmfunc.h"

write(KOUT,*)'ARRAY2FIELD: Creating field "'//cd_name//'" ...'

if (size(pfield) /= nlen_one_field) then
  write(nstderr,*)&
   &'*** Error in ARRAY2FIELD: Length of PFIELD '//&
   &'is inconsistent with assumed field len'
  write(nstderr,*)'    PFIELD-length = ',size(pfield)
  write(nstderr,*)'Assumed field len = ',nlen_one_field
  call ENDRUN
endif


!**   Assign pointer "z" to the corresponding variable


clname = cd_name
LL_mm2m = .FALSE.

if (cd_name == 'LAND_SEA_MASK') then
  z => RLSMASK
else if (cd_name == 'ADJUSTED_LAND_SEA_MASK') then
  z => RLSMASK_ADJ
else if (cd_name == 'OROGRAPHY') then
  z => OROGRAPHY
else if (cd_name == 'T_SURF') then
  z => TSURF
else if (cd_name == 'T_2M') then
  z => T2M
else if (cd_name == 'TD_2M') then
  allocate(ztmpfield(size(TD2M)))
  do j=1,size(TD2M)
    ztmpfield(j) = FTRH2TD(T2M(j),0.01_JPRB*MAX(1.E-10_JPRB,RH2M(j)))
  enddo
  z => ztmpfield
else if (cd_name == 'RH_2M') then
  z => RH2M
else if (cd_name == 'SST_NMC') then
  z => SST_NMC
else if (cd_name == 'SST_CLIMATE') then
  z => SST_CLIMATE
else if (cd_name == 'SICE_CLIMATE') then
  z => SICE_CLIMATE
else if (cd_name == 'SICE') then
  z => SICE
else if (cd_name == 'PERSISTENT_SNOW_DEPTH') then
  z => SD_FIELD_PERS
  LL_mm2m = .TRUE.
else if (cd_name == 'CLIMATE_SNOW_DEPTH') then
  z => SD_FIELD_CLIM
  LL_mm2m = .TRUE.
else if (cd_name == 'REFERENCE_FIELD') then
  z => REF_FIELD
  LL_mm2m = L_snow_analysis
else if (cd_name == 'SNOW_DEPTH_NEW_MINUS_OLD') then
  allocate(ztmpfield(size(REF_FIELD)))
  ztol = 1.000_JPRB ! It's before the mm-to-meter conversion
  call TRUNCDIFF(KOUT, ztmpfield, SD_FIELD, REF_FIELD, ztol)
  z => ztmpfield
  LL_mm2m = .TRUE.
else if (cd_name == 'T2M_NEW_MINUS_OLD') then
  allocate(ztmpfield(size(REF_FIELD)))
  ztol = 0.01_JPRB ! Disregard differences less than 1/100 Kelvin
  call TRUNCDIFF(KOUT, ztmpfield, T2M, REF_FIELD, ztol)
  z => ztmpfield
else if (cd_name == 'RH2M_NEW_MINUS_OLD') then
  allocate(ztmpfield(size(REF_FIELD)))
  ztol = 0.001_JPRB ! Disregard differences less than 1/100 percent
  call TRUNCDIFF(KOUT, ztmpfield, RH2M, REF_FIELD, ztol)
  z => ztmpfield
else if (cd_name == 'SNOW_DEPTH') then
  z => SD_FIELD
  LL_mm2m = .TRUE.
else if (cd_name == 'SNOW_DENSITY') then
  z => SNOW_DENSITY
else if (cd_name == 'FG_INPUT_FIELD') then
  if (L_rh2m_analysis) then
!--   Since FG_INPUT_FIELD contains T2M, not RH2M, we have to regenerate
!     the initial RH2M FG_INPUT_FIELD !
    allocate(ztmpfield(size(FG_INPUT_FIELD)))
    do j=1,size(RH2M)
      ztmpfield(j) = 100D0*(FOEEWMO(TD2M(j)) / FOEEWMO(T2M(j)))
    enddo
    z => ztmpfield
  else
    z => FG_INPUT_FIELD
  endif
  LL_mm2m = L_snow_analysis
else if (cd_name == 'SNOWFALL') then
  z => SF_FIELD
  LL_mm2m = .TRUE.
else if (cd_name == 'MELTING') then
  z => RMELTING
  LL_mm2m = .TRUE.
else if (cd_name == 'INCREMENT') then
  z => RINCR
  LL_mm2m = L_snow_analysis
else if (cd_name == 'ABS_TOTAL_INCREMENT') then
  allocate(ztmpfield(size(TOTALINCR)))
  ztmpfield(:) = abs(TOTALINCR(:))
  z => ztmpfield
  LL_mm2m = L_snow_analysis
else if (cd_name == 'TOTAL_INCREMENT') then
  z => TOTALINCR
  LL_mm2m = L_snow_analysis
else if (cd_name == 'INCREMENT') then
  z => RINCR
  LL_mm2m = L_snow_analysis
else if (clname(1:10) == 'INCREMENT#' .and. len_trim(clname) == 11 ) then
  clscan = clname(11:11)
  read(clscan,'(i1)') jscan
  allocate(ztmpfield(size(SAVEINC(:,jscan))))
  ztmpfield(:) = SAVEINC(:,jscan)
  z => ztmpfield
  LL_mm2m = L_snow_analysis
else
  WRITE(nstderr,*)'ARRAY2FIELD: Unknown field "'//cd_name//'"'
  call ENDRUN
endif


!**   Copy from superfield to (unpacked) GRIB-field



!**   Check MIN & MAX of the USER-field (superfield)


imin = minloc(z)
imax = maxloc(z)
j = imin(1)
write(KOUT,2000)'<<< User field MIN =',z(j),RLATLON(:,j),j
j = imax(1)
write(KOUT,2000)'<<< User field MAX =',z(j),RLATLON(:,j),j

pfield(:) = 0

j = 0
do jlat = 1,NDGL
  i_grid_ptr = NLAT_PTR(jlat)
  do jlon = 1,NLOEN(jlat)
    pfield(j + jlon) = z(i_grid_ptr + jlon)
  enddo
  j = j + NLOEN(jlat)
enddo

if (cd_name == 'OROGRAPHY') then
  write(KOUT,'(1x,a,f5.2)')'### Multiplying by G=',G
  pfield(:) = pfield(:) * G
endif

if (LL_mm2m) then
  write(KOUT,*)'### Converting [mm] to [m] ...'
  pfield(:) = pfield(:) * 0.001_JPRB ! Millimeter to meter conversion
endif


!**   Check MIN & MAX of the GRIB-field


imin = minloc(pfield)
imax = maxloc(pfield)

j = imin(1)
write(KOUT,*)'>>> Output GRIB-field MIN =',pfield(j), RLATLON(:,j), j
j = imax(1)
write(KOUT,*)'>>> Output GRIB-field MAX =',pfield(j), RLATLON(:,j), j


!**   Print the field is requested


if (L_field_print) then
  call print_field(KOUT, cd_name, pfield)
endif


!**   Clean up


if (ALLOCATED(ztmpfield)) DEALLOCATE(ztmpfield)

2000 format(1x,a,f12.5,2x,' at (lat,lon)=',2f8.2,', index=',i10)

nullify(z)

END SUBROUTINE array2field
