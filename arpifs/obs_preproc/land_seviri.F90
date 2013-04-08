SUBROUTINE LAND_SEVIRI(PLAT,PLON,E_SEV)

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
! should be modified according to the emissivity atlas file format
    
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
    
USE YOMEMIS , ONLY : DATA_EMIS_SEVIRI     

       
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON

REAL(KIND=JPRB), INTENT(OUT) :: E_SEV(5)
 
INTEGER(KIND=JPIM) :: indice, jj, indicev, cc
     
REAL(KIND=JPRB) :: r1,r2,r3,r4,r5,dx,dy
REAL(KIND=JPRB) :: dv,dc

REAL(KIND=JPRB) :: ZHOOK_HANDLE
          

IF (LHOOK) CALL DR_HOOK('LAND_SEVIRI',0,ZHOOK_HANDLE)
! find within SEV mean emissivity map the closet emissivity sets to the observation
! 
          
r1 = 0.0
r2 = 0.0
r3 = 0.0
r4 = 0.0
r5 = 0.0
indice=0


do jj = 1, SIZE(DATA_EMIS_SEVIRI(1,:))
          
  dx = abs(DATA_EMIS_SEVIRI(1,jj)-PLON)
  dy = abs(DATA_EMIS_SEVIRI(2,jj)-PLAT)
        
  IF ((dx <= 0.2).and.(dy <= 0.2)) then
    IF ((DATA_EMIS_SEVIRI(3,jj) > 0).AND.(DATA_EMIS_SEVIRI(4,jj) > 0).AND. &
     & (DATA_EMIS_SEVIRI(5,jj) > 0).AND. (DATA_EMIS_SEVIRI(6,jj) > 0).AND. &
     & (DATA_EMIS_SEVIRI(7,jj) > 0)) THEN
       indice = indice+1
       r1 = r1 + DATA_EMIS_SEVIRI(3,jj)
       r2 = r2 + DATA_EMIS_SEVIRI(4,jj)
       r3 = r3 + DATA_EMIS_SEVIRI(5,jj)
       r4 = r4 + DATA_EMIS_SEVIRI(6,jj)
       r5 = r5 + DATA_EMIS_SEVIRI(7,jj)
    endif
 ENDIF

enddo

if (indice > 0) then
  E_SEV(1)=(r1/indice)
  E_SEV(2)=(r2/indice)
  E_SEV(3)=(r3/indice)
  E_SEV(4)=(r4/indice)   
  E_SEV(5)=(r5/indice)   
  else

    E_SEV(1)=-0.95005
    E_SEV(2)=-0.95005
    E_SEV(3)=-0.95005
    E_SEV(4)=-0.95005    
    E_SEV(5)=-0.95005     
endif

IF (LHOOK) CALL DR_HOOK('LAND_SEVIRI',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SEVIRI
