SUBROUTINE field2array(KOUT, cd_name, pfield)

#include "tsmbkind.h"

USE YOMFIELDS, ONLY : NLEN_ONE_FIELD,NLEN_ONE_FIELD
USE YOMARRAYS, ONLY : LSMASK_ADJ,RLSMASK_ADJ,LSMASK   ,RLSMASK  ,&
            &TSURF    ,RLATLON  ,OROGRAPHY,T2M      ,TD2M     ,&
            &RH2M     ,SD_FIELD_PERS,SD_FIELD_CLIM,RGROWTH  ,&
            &FG_INPUT_FIELD,FG_CI,FG_SST,SNOW_DENSITY,&
            &REF_FIELD,SST_NMC,SICE_NMC,SST_CLIMATE,SICE_CLIMATE,&
            &RLAKEMASK,LAKEMASK
USE LIMITS   , ONLY : RSLECL
USE COMPHY   , ONLY : G        ,R_RKELVN ,R_RKELVN
USE COMRES   , ONLY : NDGL     ,NLOEN    ,NLAT_PTR
USE YOMSSA   , ONLY : L_SNOW_ANALYSIS,L_T2M_ANALYSIS,L_RH2M_ANALYSIS
use yomnumc
use yomiod, only : nstderr


IMPLICIT NONE

INTEGER_M, intent(in)       :: KOUT
character*(*), intent(in) :: cd_name
REAL_B, intent(in)          :: pfield(:)

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "polar_mirror.h"
#include "lon_wraps.h"
#include "memory_usage.h"
END INTERFACE

REAL_B, POINTER :: z(:)
INTEGER_M :: j, jlat, jlon, i_grid_ptr
INTEGER_M :: imin(1), imax(1)
logical LL_m2mm

#include "stmfunc.h"

write(KOUT,*)'FIELD2ARRAY: Creating field "'//cd_name//'" ...'

if (size(pfield) /= nlen_one_field) then
  write(NSTDERR,*)&
   &'*** Error in FIELD2ARRAY: Length of PFIELD '//&
   &'is inconsistent with assumed field len'
  write(NSTDERR,*)'    PFIELD-length = ',size(pfield)
  write(NSTDERR,*)'Assumed field len = ',nlen_one_field
  call ENDRUN
endif


!**   Assign pointer "z" to the corresponding variable


LL_m2mm = .FALSE.

if (cd_name == 'LAND_SEA_MASK') then
  z => RLSMASK
else if (cd_name == 'OROGRAPHY') then
  z => OROGRAPHY
else if (cd_name == 'T_SURF') then
  z => TSURF
else if (cd_name == 'T_2M') then
  z => T2M
else if (cd_name == 'TD_2M') then
  z => TD2M
else if (cd_name == 'SST_NMC') then
  z => SST_NMC
else if (cd_name == 'SICE_NMC') then
  z => SICE_NMC
else if (cd_name == 'SST_CLIMATE') then
  z => SST_CLIMATE
else if (cd_name == 'SICE_CLIMATE') then
  z => SICE_CLIMATE
else if (cd_name == 'LAKEMASK') then
  z => RLAKEMASK
else if (cd_name == 'PERSISTENT_SNOW_DEPTH') then
  z => SD_FIELD_PERS
  LL_m2mm = .TRUE.
else if (cd_name == 'CLIMATE_SNOW_DEPTH') then
  z => SD_FIELD_CLIM
  LL_m2mm = .TRUE.
else if (cd_name == 'REFERENCE_FIELD') then
  z => REF_FIELD
  LL_m2mm = L_snow_analysis
else if (cd_name == 'FG_INPUT_FIELD') then
  z => FG_INPUT_FIELD
  LL_m2mm = L_snow_analysis
else if (cd_name == 'FG_CI') then
  z => FG_CI
else if (cd_name == 'FG_SST') then
  z => FG_SST
else if (cd_name == 'SNOW_DENSITY') then
  z => SNOW_DENSITY
else
  WRITE(NSTDERR,*)'FIELD2ARRAY: Unknown field "'//cd_name//'"'
  call ENDRUN
endif


!**   Copy from GRIB-field to expanded "superfield" so that:

!     1) Grid points for referencing over the polar regions are available
!        - Lat rows 0 and NDGL + 1 stand for north and south poles,
!          respectively
!        - Lat row 0 is a mirror image of the lat row 1,
!          and NDGL+1 of the NDGL

!     2) Longitudal "wrap around" is handled by adding one extra longitude
!        at "NLOEN(jlat) + 1". It is a copy of the longitude number 1.
!        (This feature simplifies interpolation algorithm in the
!         FG2OBS-routine where the first guess from grid
!         points is interpolated into the obs. points)



!**   Check MIN & MAX of the GRIB-field


imin = minloc(pfield)
imax = maxloc(pfield)

j = imin(1)
write(KOUT,2000)'<<< Input GRIB-field MIN =',pfield(j), RLATLON(:,j), j
j = imax(1)
write(KOUT,2000)'<<< Input GRIB-field MAX =',pfield(j), RLATLON(:,j), j

z(:) = 0

j = 0
do jlat = 1,NDGL
  i_grid_ptr = NLAT_PTR(jlat)
  do jlon = 1,NLOEN(jlat)
    z(i_grid_ptr + jlon) = pfield(j + jlon)
  enddo
  j = j + NLOEN(jlat)
enddo

call POLAR_MIRROR(z)
call LON_WRAPS(z,1)

if (cd_name == 'OROGRAPHY') then
  write(KOUT,'(1x,a,f5.2)')'### Dividing by G=',G
  OROGRAPHY(:) = OROGRAPHY(:)/G
else if (cd_name == 'LAND_SEA_MASK') then
  write(KOUT,*) '### Creating logical land/sea -mask'
  write(KOUT,'(1x,a,f10.3)')'### Land/sea threshold value (RSLECL) =',RSLECL
  LSMASK(:) = (RLSMASK(:) > RSLECL)
else if (cd_name == 'LAKEMASK') then
  write(KOUT,*) '### Creating logical lake -mask'
  write(KOUT,'(1x,a,f10.3)')&
   &'### Lake threshold value (RSLECL) =',RSLECL
  LAKEMASK(:) = (RLAKEMASK(:) > RSLECL) .and. .not. LSMASK(:) 
else if (cd_name == 'T_2M' .and. L_snow_analysis) then
  write(KOUT,*) '### Creating RGROWTH'
  RGROWTH(:) =  max(0D0,40D0 - 4D0 * (T2M(:) - r_RKELVN))
else if (cd_name == 'FG_INPUT_FIELD' .and.&
        &(L_t2m_analysis .or. L_rh2m_analysis )) then
  write(KOUT,*) '### Creating T2M'
  T2M(:) = FG_INPUT_FIELD(:)
else if (cd_name == 'TD_2M' .and. L_rh2m_analysis) then
  write(KOUT,*) '### Creating RH2M (in %) from TD2M & T2M'
  do j=1,size(RH2M)
    RH2M(j) = 100D0*(FOEEWMO(TD2M(j)) / FOEEWMO(T2M(j)))
  enddo
else if (cd_name == 'T_SURF' .and. .not. L_snow_analysis) then
  write(KOUT,*) '### Adjusting land/sea -mask to account ice'
  write(KOUT,*) '    Creating adjusted LSMASK & RLSMASK'
  where (.not. LSMASK(:) .and. (TSURF(:) - r_RKELVN) < 1.7_JPRB)
    LSMASK_ADJ(:)  = .TRUE.
    RLSMASK_ADJ(:) = 1.05_JPRB
  else where
    LSMASK_ADJ(:)  = LSMASK(:)
    RLSMASK_ADJ(:) = RLSMASK(:)
  end where
endif

if (LL_m2mm) then
  write(KOUT,*)'### Converting [m] to [mm] ...'
  z(:) = z(:) * 1000.0_JPRB ! Meter to millimeter conversion
endif


!**   Check MIN & MAX of the USER-field (superfield)


imin = minloc(z)
imax = maxloc(z)

j = imin(1)
write(KOUT,2000)'>>> User field MIN =',z(j),RLATLON(:,j),j
j = imax(1)
write(KOUT,2000)'>>> User field MAX =',z(j),RLATLON(:,j),j

2000 format(1x,a,f12.5,2x,' at (lat,lon)=',2f8.2,', index=',i10)

nullify(z)

END SUBROUTINE field2array



