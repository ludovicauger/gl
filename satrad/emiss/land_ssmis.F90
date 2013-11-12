SUBROUTINE LAND_SSMIS (PLAT,PLON,E_RET, PBATS_VEG)
 
! ROUTINE.
! --------
!    LAND_SSMIS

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
! LF Meunier            29/03/13 : use of ATLAS_INTERPOLATE and new format
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK   

USE YOMEMIS , ONLY  : GRID_ATLAS_SSMIS

!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)   :: PLAT
REAL(KIND=JPRB), INTENT(IN)   :: PLON
REAL(KIND=JPRB), INTENT(OUT)  :: PBATS_VEG
REAL(KIND=JPRB), INTENT(OUT)  :: E_RET(8)
!INTF_END

INTEGER(KIND=JPIM)  :: indice, min_index, IPABTS_IDX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "atlas_interpolate.intfb.h"

IF (LHOOK) CALL DR_HOOK('LAND_SSMIS',0,ZHOOK_HANDLE)

! Various atlas file formats are supported :
! File with 20 columns (standard deviations aren't used) :
!   lon lat 50v 50v_stdv 22v 22v_stdv 19h 19h_stdv 19v 19v_stv 37h 37h_stdv 37v 37v_stdv 91h 91h_stdv 91v 91v_stdv PBATS1 PBATS2
! File with 12 columns (without standard deviations) :
!   lon lat 50v 22v 19h 19v 37h 37v 91h 91v PBATS1 PBATS2
! File with 11 columns (without standard deviations) :
!   lon lat 50v 22v 19h 19v 37h 37v 91h 91v PBATS1


IF (GRID_ATLAS_SSMIS%n_cols == 20_JPIM) THEN
  CALL ATLAS_INTERPOLATE(PLAT,PLON,0.5_JPRB,GRID_ATLAS_SSMIS,E_RET,indice, &
                      & min_index, NCOL_OFFSET=0, NCOL_STEP=2)
  IPABTS_IDX = 19_JPIM
ELSE
  CALL ATLAS_INTERPOLATE(PLAT,PLON,0.5_JPRB,GRID_ATLAS_SSMIS,E_RET,indice, &
                      & min_index)
  IPABTS_IDX = 11_JPIM
ENDIF

IF (indice > 0) THEN
  PBATS_VEG=GRID_ATLAS_SSMIS%atlas(IPABTS_IDX,min_index)
ELSE
  PBATS_VEG=-9.09
  E_RET(:)=-9.09       
ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_SSMIS',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SSMIS
