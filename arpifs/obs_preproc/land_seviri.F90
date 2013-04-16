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
!     PE_SEV- surface emissivity     


! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies   
! should be modified according to the emissivity atlas file format
! -----------------------------------------------------------------------------------
    
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
    
USE YOMEMIS , ONLY : DATA_EMIS_SEVIRI     

! -----------------------------------------------------------------------------------
       
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
REAL(KIND=JPRB), INTENT(OUT) :: PE_SEV(5)

! -----------------------------------------------------------------------------------
 
INTEGER(KIND=JPIM) :: indice, jj
REAL(KIND=JPRB) :: zr1,zr2,zr3,zr4,zr5,zdx,zdy

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAND_SEVIRI',0,ZHOOK_HANDLE)
! -----------------------------------------------------------------------------------

! find within SEV mean emissivity map the closet emissivity sets to the observation
! 
          
zr1 = 0.0
zr2 = 0.0
zr3 = 0.0
zr4 = 0.0
zr5 = 0.0
indice=0


do jj = 1, SIZE(DATA_EMIS_SEVIRI(1,:))
          
  zdx = abs(DATA_EMIS_SEVIRI(1,jj)-PLON)
  zdy = abs(DATA_EMIS_SEVIRI(2,jj)-PLAT)
        
  IF ((zdx <= 0.2).and.(zdy <= 0.2)) then
    IF ((DATA_EMIS_SEVIRI(3,jj) > 0).AND.(DATA_EMIS_SEVIRI(4,jj) > 0).AND. &
     & (DATA_EMIS_SEVIRI(5,jj) > 0).AND. (DATA_EMIS_SEVIRI(6,jj) > 0).AND. &
     & (DATA_EMIS_SEVIRI(7,jj) > 0)) THEN
       indice = indice+1
       zr1 = zr1 + DATA_EMIS_SEVIRI(3,jj)
       zr2 = zr2 + DATA_EMIS_SEVIRI(4,jj)
       zr3 = zr3 + DATA_EMIS_SEVIRI(5,jj)
       zr4 = zr4 + DATA_EMIS_SEVIRI(6,jj)
       zr5 = zr5 + DATA_EMIS_SEVIRI(7,jj)
    endif
  ENDIF

enddo

if (indice > 0) then
  PE_SEV(1)=(zr1/indice)
  PE_SEV(2)=(zr2/indice)
  PE_SEV(3)=(zr3/indice)
  PE_SEV(4)=(zr4/indice)   
  PE_SEV(5)=(zr5/indice)   
else
  PE_SEV(1)=-0.95005
  PE_SEV(2)=-0.95005
  PE_SEV(3)=-0.95005
  PE_SEV(4)=-0.95005    
  PE_SEV(5)=-0.95005     
endif

! -----------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAND_SEVIRI',1,ZHOOK_HANDLE)
END SUBROUTINE LAND_SEVIRI
