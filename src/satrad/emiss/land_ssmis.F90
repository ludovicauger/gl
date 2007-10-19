SUBROUTINE LAND_SSMIS (PLAT,PLON,E_RET, PBATS_VEG)
 
! ROUTINE.
! --------
!    LAND_MF_AN1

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
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK   

USE YOMLUN2 , ONLY : NULOUT
USE YOMEMIS , ONLY : ATLAS_SSMIS
       
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
REAL(KIND=JPRB), INTENT(OUT)  :: PBATS_VEG
REAL(KIND=JPRB), INTENT(OUT)  ::  E_RET(8)

INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
INTEGER(KIND=JPIM) indice, jj, indicev, cc
 
REAL(KIND=JPRB) r19h,r19v,dx,dy,r22v,r37v,r37h,r50v,r91v,r91h
REAL(KIND=JPRB) dv,dc

REAL(KIND=JPRB) :: ZHOOK_HANDLE

            
IF (LHOOK) CALL DR_HOOK('LAND_SSMIS',0,ZHOOK_HANDLE)

r19v = 0.0
r19h = 0.0
r22v = 0.0
r37v = 0.0
r37h = 0.0
r50v = 0.0
r91h = 0.0
r91v = 0.0
  
indice=0

do jj = 1, SIZE(ATLAS_SSMIS(1,:))
          
  dx = abs(ATLAS_SSMIS(1,jj)-PLON)
  dy = abs(ATLAS_SSMIS(2,jj)-PLAT)
        
  if ((dx <= 0.5).and.(dy <= 0.5)) then
     indice = indice+1
     PBATS_VEG=ATLAS_SSMIS(3,jj)
              
     r19v = r19v + ATLAS_SSMIS(4,jj)
     r19h = r19h + ATLAS_SSMIS(6,jj)
     r22v = r22v + ATLAS_SSMIS(8,jj)
     r37v = r37v + ATLAS_SSMIS(10,jj)
     r37h = r37h + ATLAS_SSMIS(12,jj)
     r50v = r50v + ATLAS_SSMIS(14,jj)
     r91v = r91v + ATLAS_SSMIS(16,jj)
     r91h = r91h + ATLAS_SSMIS(18,jj) 
                          
   endif
enddo
if (indice > 0) then
  E_RET(1)=r19v/indice
  E_RET(2)=r19h/indice
  E_RET(3)=r22v/indice
  E_RET(4)=r37v/indice
  E_RET(5)=r37h/indice
  E_RET(6)=r50v/indice
  E_RET(7)=r91v/indice
  E_RET(8)=r91h/indice     
else
  PBATS_VEG=-9.09
  E_RET(:)=-9.09       
endif

IF (LHOOK) CALL DR_HOOK('LAND_SSMIS',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SSMIS

