SUBROUTINE EMIS_IR_ATLAS(K_ISENSOR,PLS,PLAT,PLON,PEM)  

!     PURPOSE.
!     -------
!     Routine to get surface emissivity 
!     from an atlas into the ODB
!     INTERFACE.
!     ---------
!     call emis_ir_ATLAS()

!     ARGUMENTS
!     ---------
!     K_ISENSOR - input satellite sensor indicator
!     PLAT - observation latitude
!     PLON - observation longitude

!     PEM - output infrared surface emissivity        

!     EXTERNALS
!     ---------
                  

!     AUTHOR
!     ------
!     F Karbou 2006
!     N Bormann, bugfix 2007
!     C. Lupu Updates to sensors and platform lists from rttov_consts,2014
! 

!     MODIFICATIONS
!     -------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO   , ONLY : NMXTCH
USE YOMSATS   , ONLY : MSENSOR_CHANOFFL, MSENSOR_MSG_HR
USE YOMEMIS , ONLY : LATLAS_SEV, LSKIN_SEV, LDYN_SEV, RLSTH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: K_ISENSOR  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLS  
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEM(NMXTCH) 

REAL(KIND=JPRB) :: ZE_SEV(5)

INTEGER(KIND=JPIM) ::IOFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "land_seviri.intfb.h"
!#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('EMIS_IR_ATLAS',0,ZHOOK_HANDLE)

PEM(:) = 2.0_JPRB

IOFF=MSENSOR_CHANOFFL(K_ISENSOR)

IF (K_ISENSOR == MSENSOR_MSG_HR .AND. PLS > RLSTH .AND. &
  &  (LATLAS_SEV .OR. LDYN_SEV .OR. LSKIN_SEV)) THEN
  ! seviri land
        CALL LAND_SEVIRI(PLAT,PLON,ZE_SEV)

      !WRITE(NULOUT,*)'REMPLISSAGE TABLEAU SEVIRI':
      ! 1=IR10.8, 2=IR12.0, 3=IR3.9, 4=IR8.7, 5=BB
      PEM(IOFF+1)=ZE_SEV(3)
      PEM(IOFF+2:IOFF+3)=ZE_SEV(4)
      PEM(IOFF+4)=ZE_SEV(4)
      PEM(IOFF+5)=ZE_SEV(1)
      PEM(IOFF+6)=ZE_SEV(1)
      PEM(IOFF+7)=ZE_SEV(2)
      PEM(IOFF+8)=ZE_SEV(2)

      !WRITE(NULOUT,*)'REMPLISSAGE TABLEAU SEVIRI OK'
    
      !IF (LHOOK) CALL DR_HOOK('EMIS_IR_ATLAS',1,ZHOOK_HANDLE)
      !RETURN 
     
!  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('EMIS_IR_ATLAS',1,ZHOOK_HANDLE)
END SUBROUTINE EMIS_IR_ATLAS
