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
          
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
            

USE YOMLUN2 , ONLY : NULOUT
USE YOMEMIS , ONLY : DATA_EMIS_AN1

IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
REAL(KIND=JPRB), INTENT(OUT) :: PBATS_VEG     

INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
INTEGER(KIND=JPIM) indice, jj, indicev, cc
 
REAL(KIND=JPRB) dx,dy
REAL(KIND=JPRB) dv,dc
            

indice=0

do jj = 1, SIZE(DATA_EMIS_AN1(1,:))
          
   dx = abs(DATA_EMIS_AN1(1,jj)-PLON)
   dy = abs(DATA_EMIS_AN1(2,jj)-PLAT)
        
   if ((dx <= 0.5).and.(dy <= 0.5)) then
      indice = indice+1
      PBATS_VEG=DATA_EMIS_AN1(11,jj)      
      IF (PBATS_VEG == 21) PBATS_VEG=14
   endif
enddo

if (indice == 0) then
   PBATS_VEG=-9.09      
endif  

RETURN
END SUBROUTINE LAND_SURF_TYPE
