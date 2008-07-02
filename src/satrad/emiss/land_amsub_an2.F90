SUBROUTINE LAND_AMSUB_AN2 (PLAT,PLON,E_RET1,PBATS_VEG)

! ROUTINE.
! --------
!    LAND_AMSUA_AN2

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
! should be modified according to the emissivity atlas file format    
      
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK            

USE YOMLUN2 , ONLY : NULOUT
USE YOMEMIS , ONLY : DATA_EMIS_AN2

IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
REAL(KIND=JPRB), INTENT(OUT) :: PBATS_VEG
REAL(KIND=JPRB) E_RET1

INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
INTEGER(KIND=JPIM) indice, jj, indicev, cc
 
REAL(KIND=JPRB) r1,dx,dy
REAL(KIND=JPRB) dv,dc
            
REAL(KIND=JPRB) :: ZHOOK_HANDLE
          

IF (LHOOK) CALL DR_HOOK('LAND_AMSUB_AN2',0,ZHOOK_HANDLE)

r1 = 0.0
indice=0

do jj = 1, SIZE(DATA_EMIS_AN2(1,:))
          
  dx = abs(DATA_EMIS_AN2(1,jj)-PLON)
  dy = abs(DATA_EMIS_AN2(2,jj)-PLAT)
        
  IF ((dx <= 0.5).and.(dy <= 0.5)) THEN
    IF (DATA_EMIS_AN2(9,jj) > 0) THEN
      indice = indice+1
      PBATS_VEG=DATA_EMIS_AN2(11,jj)
      IF (PBATS_VEG == 21) PBATS_VEG=14   
      r1 = r1 + DATA_EMIS_AN2(9,jj)                 
    ENDIF
  ENDIF
enddo
if (indice > 0) then
  E_RET1=(r1/indice)
else
  PBATS_VEG=-9.09
  if (abs(PLAT).gt.78) THEN
    E_RET1=0.75
  else
    E_RET1=0.95005
  end if
endif

IF (LHOOK) CALL DR_HOOK('LAND_AMSUB_AN2',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_AMSUB_AN2
