SUBROUTINE LAND_SSMI (PLAT,PLON,E_RET, PBATS_VEG)
 
! ROUTINE.
! --------
!    LAND_SSMI

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     INTERPOLATE SURFACE EMISSIVITY FROM AN ATLAS

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude


! OUTPUT.
! -------
!     E_RET- surface emissivity     
!     PBATS_VEG- BATS vegetation type

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies
! should be modified according to the atlas file format
! LF Meunier            07/09/12 : Optimization (using the grid index)
! LF Meunier            29/03/13 : use of ATLAS_INTERPOLATE
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK   

USE YOMEMIS , ONLY  : GRID_ATLAS_SSMI

!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)   :: PLAT
REAL(KIND=JPRB), INTENT(IN)   :: PLON
REAL(KIND=JPRB), INTENT(OUT)  :: PBATS_VEG
REAL(KIND=JPRB), INTENT(OUT)  :: E_RET(7)
!INTF_END

INTEGER(KIND=JPIM)  :: indice, min_index

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "atlas_interpolate.intfb.h"

IF (LHOOK) CALL DR_HOOK('LAND_SSMI',0,ZHOOK_HANDLE)

CALL ATLAS_INTERPOLATE(PLAT,PLON,0.5_JPRB,GRID_ATLAS_SSMI,E_RET,indice, &
                     & min_index, NCOL_OFFSET=0, NCOL_STEP=2)

IF (indice > 0) THEN
  PBATS_VEG=GRID_ATLAS_SSMI%atlas(17_JPIM, min_index)
ELSE
  PBATS_VEG=-9.09
  E_RET(:)=-9.09       
ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_SSMI',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SSMI
