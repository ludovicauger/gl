SUBROUTINE LAND_SEVIRI(PLAT,PLON,PE_SEV)

! ROUTINE.
! --------
!    LAND_SEVIRI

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
!     E_SEV- surface emissivity     

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies
! should be modified according to the atlas file format
! LF Meunier            29/03/13 : Optimization (using Atlas_interpolate)
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK   

USE YOMEMIS , ONLY  : GRID_ATLAS_SEVIRI
       
!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)   :: PLAT
REAL(KIND=JPRB), INTENT(IN)   :: PLON
REAL(KIND=JPRB), INTENT(OUT)  :: PE_SEV(5)
!INTF_END

INTEGER(KIND=JPIM)  :: indice, imin_index

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "atlas_interpolate.intfb.h"

IF (LHOOK) CALL DR_HOOK('LAND_SEVIRI',0,ZHOOK_HANDLE)

CALL ATLAS_INTERPOLATE(PLAT,PLON,0.1_JPRB,GRID_ATLAS_SEVIRI,PE_SEV,indice, &
                     & imin_index)

IF (indice <= 0) THEN
    PE_SEV(:)=-0.95005
ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_SEVIRI',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SEVIRI
