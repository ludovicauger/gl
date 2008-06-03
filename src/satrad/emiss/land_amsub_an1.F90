SUBROUTINE LAND_AMSUB_AN1 (PLAT,PLON,PFOV,E_RET1,PBATS_VEG)

! ROUTINE.
! --------
!    LAND_AMSUB_AN1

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
! should be modified accoring to the emissivity atlas file format
          
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK          

USE YOMLUN2 , ONLY : NULOUT
USE YOMEMIS , ONLY : DATA_EMIS_AN1, DATA_MODEL, CONST_PAR, TOT_PAR
       
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
INTEGER(KIND=JPIM), INTENT(IN)  :: PFOV

REAL(KIND=JPRB), INTENT(OUT) :: PBATS_VEG
REAL(KIND=JPRB), INTENT(OUT)  ::  E_RET1

INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
INTEGER(KIND=JPIM) indice, jj, indicev, cc, FFOV
 
REAL(KIND=JPRB) r1,dx,dy, EE_RET1
REAL(KIND=JPRB) dv,dc, FOVY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
          

IF (LHOOK) CALL DR_HOOK('LAND_AMSUB_AN1',0,ZHOOK_HANDLE)
r1 = 0.0
indice=0
FOVY=PFOV*1.0_JPRB

FFOV= (AINT((FOVY-1)/3)+1)-CONST_PAR

do jj = 1, SIZE(DATA_EMIS_AN1(1,:))
          
  dx = abs(DATA_EMIS_AN1(1,jj)-PLON)
  dy = abs(DATA_EMIS_AN1(2,jj)-PLAT)
        
  if ((dx <= 0.5).and.(dy <= 0.5)) then
     IF (DATA_EMIS_AN1(9,jj) > 0) THEN
     indice = indice+1
     PBATS_VEG=DATA_EMIS_AN1(11,jj)
     IF (PBATS_VEG == 21) PBATS_VEG=14
     r1 = r1 + DATA_EMIS_AN1(9,jj)
     ENDIF             
  endif
enddo
if (indice > 0) then
  E_RET1=(r1/indice)
!  EE_RET1=(r1/indice)

 ! here an angular parametrization is used to estimate the emissivity at high zenith angles
!          indicev=0
!          do jj=1, TOT_PAR
!             dv=PBATS_VEG-DATA_MODEL(2,jj)
!             dc=4-DATA_MODEL(1,jj)
!             if ((dv.eq.0).and.(dc.eq.0)) then
!                indicev=jj
!             endif
!          enddo

!          if (indicev.ne.0) then
!             E_RET1=(DATA_MODEL(3,indicev)*FFOV**5)+&
!              & (DATA_MODEL(4,indicev)*FFOV**4)+&
!              & (DATA_MODEL(5,indicev)*FFOV**3)+&
!              & (DATA_MODEL(6,indicev)*FFOV**2)+&
!              & (DATA_MODEL(7,indicev)*FFOV)+&
!              &  EE_RET1
!             IF (E_RET1 >= 1.0_JPRB) E_RET1=0.9999_JPRB
!          else
!            E_RET1=EE_RET1
!            IF (E_RET1 >= 1.0_JPRB) E_RET1=0.9999_JPRB
!          endif
else
  PBATS_VEG=-9.09
  if (abs(PLAT).gt.78) THEN
     E_RET1=0.75
  else
     E_RET1=0.95005
  end if
endif

IF (LHOOK) CALL DR_HOOK('LAND_AMSUB_AN1',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_AMSUB_AN1
