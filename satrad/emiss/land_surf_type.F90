SUBROUTINE LAND_SURF_TYPE (PLAT,PLON,PBATS_VEG)

! ROUTINE.
! --------
!    LAND_SURF_TYPE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     GET SURFACE TYPE FROM CLIMATOLOGY

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude


! OUTPUT.
! -------

!     PBATS_VEG- BATS vegetation type

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies   
! should be modified according to the emissivity atlas file format
! LF Meunier            07/09/12 : Optimization (using the grid index)
! LF Meunier            29/03/13 : use of ATLAS_INTERPOLATE

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMEMIS , ONLY : GRID_EMIS_AN1

!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
REAL(KIND=JPRB), INTENT(OUT) :: PBATS_VEG
!INTF_END

INTEGER(KIND=JPIM)  :: indice, min_index, IPBATS_IDX
REAL(KIND=JPRB)     :: E_RET_TMP(1)

REAL(KIND=JPRB)     :: ZHOOK_HANDLE

#include "atlas_interpolate.intfb.h"

IF (LHOOK) CALL DR_HOOK('LAND_SURF_TYPE',0,ZHOOK_HANDLE)

! Various atlas file formats are supported :
! File with 12 columns (standard deviations aren't used) :
!   lon lat 23.8 23.8_stdv 31.4 31.4_stdv 50.3 50.3_stdv 89.0 89.0_stv PBATS1 PBATS2
! File with 8 columns (without standard deviations) :
!   lon lat 23.8 31.4 50.3 89.0 PBATS1 PBATS2 
! File with 7 columns (without standard deviations) :
!   lon lat 23.8 31.4 50.3 89.0 PBATS1

CALL ATLAS_INTERPOLATE(PLAT,PLON,0.5_JPRB,GRID_EMIS_AN1,E_RET_TMP,indice,min_index)
IF (GRID_EMIS_AN1%n_cols == 12_JPIM) THEN
  IPBATS_IDX = 11_JPIM
ELSE ! 7-8 columns
  IPBATS_IDX = 7_JPIM
ENDIF

IF (indice > 0) THEN
  PBATS_VEG=GRID_EMIS_AN1%atlas(IPBATS_IDX,min_index)
  IF (PBATS_VEG == 21._JPRB) PBATS_VEG=14._JPRB
ELSE
  PBATS_VEG=-9.09_JPRB
ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_SURF_TYPE',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SURF_TYPE
