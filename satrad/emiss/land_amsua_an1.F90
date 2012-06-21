SUBROUTINE LAND_AMSUA_AN1 (PLAT,PLON,PFOV,E_RET,PBATS_VEG)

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
! should be modified according to the emissivity atlas file format
    
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
    
     
USE YOMLUN2 , ONLY : NULOUT
USE YOMEMIS , ONLY : DATA_EMIS_AN1, DATA_MODEL, CONST_PAR, TOT_PAR
       
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
INTEGER(KIND=JPIM), INTENT(IN)  :: PFOV
REAL(KIND=JPRB), INTENT(OUT) :: E_RET (4)
REAL(KIND=JPRB), INTENT(OUT) :: PBATS_VEG
REAL(KIND=JPRB)  EE_RET (4)
 
INTEGER(KIND=JPIM) indice, jj, indicev, cc, FFOV
     
REAL(KIND=JPRB) r1,r2,r3,r4,dx,dy,veg
REAL(KIND=JPRB) dv,dc

REAL(KIND=JPRB) :: ZHOOK_HANDLE
          

IF (LHOOK) CALL DR_HOOK('LAND_AMSUA_AN1',0,ZHOOK_HANDLE)
! find within AMSU mean emissivity map the closet emissivity sets to the observation
! 
          
r1 = 0.0
r2 = 0.0
r3 = 0.0
r4 = 0.0
indice=0
FFOV=PFOV-CONST_PAR

do jj = 1, SIZE(DATA_EMIS_AN1(1,:))
          
  dx = abs(DATA_EMIS_AN1(1,jj)-PLON)
  dy = abs(DATA_EMIS_AN1(2,jj)-PLAT)
        
  IF ((dx <= 0.5).and.(dy <= 0.5)) then
    IF ((DATA_EMIS_AN1(3,jj) > 0).AND.(DATA_EMIS_AN1(5,jj) > 0).AND. &
         & (DATA_EMIS_AN1(7,jj) > 0).AND. (DATA_EMIS_AN1(9,jj) > 0)) THEN
       indice = indice+1
       PBATS_VEG=DATA_EMIS_AN1(11,jj)
       IF (PBATS_VEG == 21) PBATS_VEG=14
       r1 = r1 + DATA_EMIS_AN1(3,jj)
       r2 = r2 + DATA_EMIS_AN1(5,jj)
       r3 = r3 + DATA_EMIS_AN1(7,jj)
       r4 = r4 + DATA_EMIS_AN1(9,jj)
    endif
 ENDIF
enddo
if (indice > 0) then
  E_RET(1)=(r1/indice)
  E_RET(2)=(r2/indice)
  E_RET(3)=(r3/indice)
  E_RET(4)=(r4/indice)   

! here an angular parametrization is used to estimate the emissivity at high zenith angles
!  do cc=1, 4
!          indicev=0
!          do jj=1, TOT_PAR
!             dv=PBATS_VEG-DATA_MODEL(2,jj)
!             dc=cc-DATA_MODEL(1,jj)
!             if ((dv.eq.0).and.(dc.eq.0)) then
!                indicev=jj
!             endif
!          enddo

!          if (indicev.ne.0) then
!             E_RET(cc)=(DATA_MODEL(3,indicev)*FFOV**5)+&
!              & (DATA_MODEL(4,indicev)*FFOV**4)+&
!              & (DATA_MODEL(5,indicev)*FFOV**3)+&
!              & (DATA_MODEL(6,indicev)*FFOV**2)+&
!              & (DATA_MODEL(7,indicev)*FFOV)+&
!              &  EE_RET(cc)
!             IF (E_RET(cc) >= 1.0_JPRB) E_RET(cc)=0.9999_JPRB
!          else
!            E_RET(cc)=EE_RET(cc)
!           IF (E_RET(cc) >= 1.0_JPRB) E_RET(cc)=0.9999_JPRB
!          endif
!   enddo         
else
  PBATS_VEG=-9.09
  if (abs(PLAT).gt.78) THEN
    E_RET(1)=0.75
    E_RET(2)=0.75
    E_RET(3)=0.75
    E_RET(4)=0.75
  else
    E_RET(1)=0.95005
    E_RET(2)=0.95005
    E_RET(3)=0.95005
    E_RET(4)=0.95005
  end if      
endif

IF (LHOOK) CALL DR_HOOK('LAND_AMSUA_AN1',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_AMSUA_AN1
