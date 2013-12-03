SUBROUTINE ATLAS_LAND_AMSUB (PLAT,PLON,PANGLE,PFOV,E_RET,PBATS_VEG)

! ROUTINE.
! --------
!    ATLAS_LAND_AMSUB

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     INTERPOLATE SURFACE EMISSIVITY FROM AN ATLAS

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude
!     PANGLE - observation zenital angle
!     PFOV - Field oF View


! OUTPUT.
! -------
!     E_RET- surface emissivity     
!     PBATS_VEG- BATS vegetation type

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies   
! should be modified according to the emissivity atlas file format
! LF Meunier            02/08/12 : high angle parametrization activation using
!                                  namelist key
! LF Meunier            07/09/12 : Optimization (using the grid index) + merge
!                                  of previous _an1 and _an2 routines
! LF Meunier            22/03/13 : Use atlas_interpolate

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMEMIS , ONLY : GRID_EMIS_AN1, GRID_EMIS_AN2, GRID_DATA_MODEL, & 
                      & CONST_PAR, LATLAS_PARAM_AMSU, &
                      & ATLAS_GRIDDEF

!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)     :: PLAT
REAL(KIND=JPRB), INTENT(IN)     :: PLON
REAL(KIND=JPRB), INTENT(IN)     :: PANGLE
INTEGER(KIND=JPIM), INTENT(IN)  :: PFOV
REAL(KIND=JPRB), INTENT(OUT)    :: E_RET
REAL(KIND=JPRB), INTENT(OUT)    :: PBATS_VEG
!INTF_END

TYPE(ATLAS_GRIDDEF), POINTER    :: ATLAS

INTEGER(KIND=JPIM)  :: jj, indice, min_index, IPBATS_IDX
INTEGER(KIND=JPIM)  :: indicev, FFOV

REAL(KIND=JPRB)     :: E_RET_TMP(1)

REAL(KIND=JPRB)     :: ZHOOK_HANDLE

#include "atlas_interpolate.intfb.h"

IF (LHOOK) CALL DR_HOOK('ATLAS_LAND_AMSUB',0,ZHOOK_HANDLE)

! Atlas to be used according to the zenithal angle
IF (PANGLE > 30._JPRB) THEN
  ATLAS => GRID_EMIS_AN2
ELSE
  ATLAS => GRID_EMIS_AN1
ENDIF

! Various atlas file formats are supported :
! File with 12 columns (standard deviations aren't used) :
!   lon lat 23.8 23.8_stdv 31.4 31.4_stdv 50.3 50.3_stdv 89.0 89.0_stv PBATS1 PBATS2
! File with 8 columns (without standard deviations) :
!   lon lat 23.8 31.4 50.3 89.0 PBATS1 PBATS2 
! File with 7 columns (without standard deviations) :
!   lon lat 23.8 31.4 50.3 89.0 PBATS1

IF (ATLAS%n_cols == 12_JPIM) THEN
  CALL ATLAS_INTERPOLATE(PLAT,PLON,0.5_JPRB,ATLAS,E_RET_TMP,indice,min_index, &
                       & NCOL_OFFSET=6)
  IPBATS_IDX = 11_JPIM
ELSE ! 7-8 columns
  CALL ATLAS_INTERPOLATE(PLAT,PLON,0.5_JPRB,ATLAS,E_RET_TMP,indice,min_index, &
                       & NCOL_OFFSET=3)
  IPBATS_IDX = 7_JPIM
ENDIF

E_RET=E_RET_TMP(1)

IF (indice > 0) THEN

  PBATS_VEG=ATLAS%atlas(IPBATS_IDX,min_index)
  IF (PBATS_VEG == 21._JPRB) PBATS_VEG=14._JPRB

  IF ( PANGLE > 30._JPRB .AND. LATLAS_PARAM_AMSU ) THEN

    FFOV= (AINT((PFOV*1._JPRB-1)/3)+1)-CONST_PAR

    ! here an angular parametrization is used to estimate the emissivity at high zenith angles
    indicev=0

    !CDIR NOVECTOR
    DO jj=1, GRID_DATA_MODEL%n_rows
      IF ((GRID_DATA_MODEL%atlas(2,jj) == PBATS_VEG) .AND. &
        & (GRID_DATA_MODEL%atlas(1,jj) == 4_JPIM)) THEN
        indicev=jj
      ENDIF
    ENDDO

    IF (indicev > 0) THEN
      E_RET=E_RET+ &
        & (GRID_DATA_MODEL%atlas(3,indicev)*FFOV**5)+&
        & (GRID_DATA_MODEL%atlas(4,indicev)*FFOV**4)+&
        & (GRID_DATA_MODEL%atlas(5,indicev)*FFOV**3)+&
        & (GRID_DATA_MODEL%atlas(6,indicev)*FFOV**2)+&
        & (GRID_DATA_MODEL%atlas(7,indicev)*FFOV)
      IF (E_RET >= 1.0_JPRB) E_RET=0.9999_JPRB
    ENDIF

  ENDIF

! No data found in the atlas file -> default values
ELSE

  PBATS_VEG=-9.09_JPRB
  IF (ABS(PLAT) > 78._JPRB) THEN
    E_RET=0.75_JPRB
  ELSE
    E_RET=0.95005_JPRB
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('ATLAS_LAND_AMSUB',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_LAND_AMSUB
