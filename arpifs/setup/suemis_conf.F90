SUBROUTINE SUEMIS_CONF

!**** *SUEMIS_CONF*  - 

!     PURPOSE.
!     --------
!     Set-up of variables for emissivity calculation (YOMEMIS and NAMEMIS_CONF
!      variables).

!**   INTERFACE.
!     ----------
!       *CALL* *SUEMIS_CONF*

!        EXPLICIT ARGUMENTS
!        --------------------
!         none

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     AUTHOR.
!     -------
!        ???

!     MODIFICATIONS.
!     --------------
!     K. Yessad (Dec 2008): add comments + cleanings
!     R. El Khatib 11-Apr-2010 dynamic allocations
!-----------------------------------------------------------------------------
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : LALLOPR  ,NPRINTLEV
USE YOMEMIS  , ONLY : LATLAS_AMSU, LDYN_AMSU, LICE_AMSU, LSKIN_AMSU, &
        &  LATLAS_SSMI, LSKIN_SSMI, LDYN_SSMI, LICE_SSMI, &
        &  LATLAS_SSMIS, LSKIN_SSMIS, LDYN_SSMIS, LICE_SSMIS,&
        &  LATLAS_TMI, LSKIN_TMI, LDYN_TMI, LICE_TMI, &
        &  LATLAS_AMSRE, LSKIN_AMSRE, LDYN_AMSRE, LICE_AMSRE, &
        &  MEMIS_CHAN, MTSKIN_CHAN, LDYN_EMIS, LDYN_TSKIN, &
        &  DATA_EMIS_AN1,DATA_EMIS_AN2,ATLAS_SSMIS,ATLAS_SSMI,&
        &  TOT_EM_AN1,TOT_EM_AN2,TOT_EM_SSMIS,TOT_EM_SSMI,&
        &  DATA_MODEL,TOT_PAR,&
        &  LATLAS_EMIS, LDYN_ICE
USE YOMTVRAD , ONLY : MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_MHS, &
 & MSENSOR_SSMI, MSENSOR_SSMIS, MSENSOR_AMSRE, MSENSOR_TMI, CHSENSOR,&
 & MSENSOR_CHANCOUNT, MXSENSOR

!-----------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL :: LLP
INTEGER(KIND=JPIM)  :: ISENSOR, IU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "namemis_conf.h"   

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEMIS_CONF',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------
  
LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

  ! Default values for switches

  LATLAS_AMSU=.FALSE.
  LDYN_AMSU=.FALSE.
  LSKIN_AMSU=.FALSE.
  LICE_AMSU=.FALSE.

  LATLAS_SSMI=.FALSE.
  LDYN_SSMI=.FALSE.
  LSKIN_SSMI=.FALSE.
  LICE_SSMI=.FALSE.

  LATLAS_SSMIS=.FALSE.
  LDYN_SSMIS=.FALSE.
  LSKIN_SSMIS=.FALSE.
  LICE_SSMIS=.FALSE.

  LATLAS_TMI=.FALSE.
  LDYN_TMI=.FALSE.
  LSKIN_TMI=.FALSE.
  LICE_TMI=.FALSE.

  LATLAS_AMSRE=.FALSE.
  LDYN_AMSRE=.FALSE.
  LSKIN_AMSRE=.FALSE.
  LICE_AMSRE=.FALSE.

  ! Also for general switches

  LATLAS_EMIS(:) = .FALSE.
  LDYN_EMIS(:)   = .FALSE.
  LDYN_TSKIN(:)  = .FALSE.
  LDYN_ICE(:)    = .FALSE.

  ! Set channels used for emissivity retrieval

  MEMIS_CHAN(:,:) = -1
  MEMIS_CHAN(MSENSOR_AMSUA,1:15) = 3
  MEMIS_CHAN(MSENSOR_AMSUB,1:5)  = 1
  MEMIS_CHAN(MSENSOR_MHS,1:5)    = 1
  MEMIS_CHAN(MSENSOR_SSMI,(/1,3,4,6/)) = 1
  MEMIS_CHAN(MSENSOR_SSMI,(/2,5,7/))   = 2
  MEMIS_CHAN(MSENSOR_SSMIS,1:7)   = 1
  MEMIS_CHAN(MSENSOR_SSMIS,8:11) = 18
  MEMIS_CHAN(MSENSOR_SSMIS,(/12,15/))       = 12
  MEMIS_CHAN(MSENSOR_SSMIS,(/13,14,16,17/)) = 13
  MEMIS_CHAN(MSENSOR_SSMIS,18)   = 18
  MEMIS_CHAN(MSENSOR_SSMIS,19:24) = 1
  MEMIS_CHAN(MSENSOR_TMI,(/1,3,5,6,8/))   = 1
  MEMIS_CHAN(MSENSOR_TMI,(/2,4,7,9/))     = 2
  MEMIS_CHAN(MSENSOR_AMSRE,(/1,3,5,7,9,11/))  = 1
  MEMIS_CHAN(MSENSOR_AMSRE,(/2,4,6,8,10,12/)) = 2

  ! Set channels used for skin temperature retrieval

  MTSKIN_CHAN(:) = -1
  MTSKIN_CHAN(MSENSOR_AMSUA) = 3
  MTSKIN_CHAN(MSENSOR_AMSUB) = 1
  MTSKIN_CHAN(MSENSOR_MHS)   = 1
  MTSKIN_CHAN(MSENSOR_SSMI)  = 1
  MTSKIN_CHAN(MSENSOR_SSMIS) = 13
  MTSKIN_CHAN(MSENSOR_AMSRE) = 5
  MTSKIN_CHAN(MSENSOR_TMI)   = 3

  !        1.2 Modify default values 
  CALL POSNAM(NULNAM,'NAMEMIS_CONF')
  READ(NULNAM,NAMEMIS_CONF)

  ! Set general switches if specific ones were used - overwrites settings
  ! in general switches.

  IF( LATLAS_AMSU )THEN
    LATLAS_EMIS(MSENSOR_AMSUA) = .TRUE.
    LATLAS_EMIS(MSENSOR_AMSUB) = .TRUE.
    LATLAS_EMIS(MSENSOR_MHS) = .TRUE.
  ENDIF
  IF( LDYN_AMSU )THEN
    LDYN_EMIS(MSENSOR_AMSUA) = .TRUE.
    LDYN_EMIS(MSENSOR_AMSUB) = .TRUE.
    LDYN_EMIS(MSENSOR_MHS) = .TRUE.
  ENDIF
  IF( LICE_AMSU )THEN
    LDYN_ICE(MSENSOR_AMSUA) = .TRUE.
    LDYN_ICE(MSENSOR_AMSUB) = .TRUE.
    LDYN_ICE(MSENSOR_MHS) = .TRUE.
  ENDIF
  IF( LSKIN_AMSU )THEN
    LDYN_TSKIN(MSENSOR_AMSUA) = .TRUE.
    LDYN_TSKIN(MSENSOR_AMSUB) = .TRUE.
    LDYN_TSKIN(MSENSOR_MHS) = .TRUE.
  ENDIF

  IF( LATLAS_SSMI ) LATLAS_EMIS(MSENSOR_SSMI) = .TRUE.
  IF( LDYN_SSMI )   LDYN_EMIS(MSENSOR_SSMI) = .TRUE.
  IF( LSKIN_SSMI )  LDYN_TSKIN(MSENSOR_SSMI) = .TRUE.
  IF( LICE_SSMI )   LDYN_ICE(MSENSOR_SSMI) = .TRUE.

  IF( LATLAS_SSMIS ) LATLAS_EMIS(MSENSOR_SSMIS) = .TRUE.
  IF( LDYN_SSMIS )   LDYN_EMIS(MSENSOR_SSMIS) = .TRUE.
  IF( LSKIN_SSMIS )  LDYN_TSKIN(MSENSOR_SSMIS) = .TRUE.
  IF( LICE_SSMIS )   LDYN_ICE(MSENSOR_SSMIS) = .TRUE.

  IF( LATLAS_TMI ) LATLAS_EMIS(MSENSOR_TMI) = .TRUE.
  IF( LDYN_TMI )   LDYN_EMIS(MSENSOR_TMI) = .TRUE.
  IF( LSKIN_TMI )  LDYN_TSKIN(MSENSOR_TMI) = .TRUE.
  IF( LICE_TMI )   LDYN_ICE(MSENSOR_TMI) = .TRUE.

  IF( LATLAS_AMSRE ) LATLAS_EMIS(MSENSOR_AMSRE) = .TRUE.
  IF( LDYN_AMSRE )   LDYN_EMIS(MSENSOR_AMSRE) = .TRUE.
  IF( LSKIN_AMSRE )  LDYN_TSKIN(MSENSOR_AMSRE) = .TRUE.
  IF( LICE_AMSRE )   LDYN_ICE(MSENSOR_AMSRE) = .TRUE.

  ! Check that only one switch is used

  DO ISENSOR = 0,MXSENSOR
    IF(COUNT((/LATLAS_EMIS(ISENSOR),LDYN_EMIS(ISENSOR),&
     &         LDYN_TSKIN(ISENSOR)/))>1)THEN
      CALL ABOR1('Conflicting emissivity/skin temperature switches for '//CHSENSOR(ISENSOR))
    ENDIF
  ENDDO

! Apparently not-used allocations :
 ALLOCATE(DATA_EMIS_AN1(12,TOT_EM_AN1))
 IF(LLP) WRITE(IU,9) 'DATA_EMIS_AN1',SIZE(DATA_EMIS_AN1),SHAPE(DATA_EMIS_AN1)
 ALLOCATE(DATA_EMIS_AN2(12,TOT_EM_AN2))
 IF(LLP) WRITE(IU,9) 'DATA_EMIS_AN2',SIZE(DATA_EMIS_AN2),SHAPE(DATA_EMIS_AN2)
 ALLOCATE(ATLAS_SSMIS(20,TOT_EM_SSMIS))
 IF(LLP) WRITE(IU,9) 'ATLAS_SSMIS  ',SIZE(ATLAS_SSMIS),SHAPE(ATLAS_SSMIS)
 ALLOCATE(ATLAS_SSMI(18,TOT_EM_SSMI))
 IF(LLP) WRITE(IU,9) 'ATLAS_SSMI   ',SIZE(ATLAS_SSMI),SHAPE(ATLAS_SSMI)
 ALLOCATE(DATA_MODEL(8,TOT_PAR))
 IF(LLP) WRITE(IU,9) 'DATA_MODEL   ',SIZE(DATA_MODEL),SHAPE(DATA_MODEL)

  ! Some output

  IF( ANY(LDYN_EMIS) .OR. ANY(LDYN_TSKIN) .OR. ANY(LATLAS_EMIS) .OR. ANY(LDYN_ICE)) THEN
    WRITE(NULOUT,*) '=============================================================================='
    WRITE(NULOUT,*) 'SUEMIS_CONF: Special configurations for emissivity/skin temperature treatment:'
    WRITE(NULOUT,*) '=============================================================================='
    DO ISENSOR=0,MXSENSOR
      IF( LATLAS_EMIS(ISENSOR) ) THEN
        WRITE(NULOUT,*) CHSENSOR(ISENSOR)//': Atlas emissivities used.'
      ENDIF
      IF( LDYN_EMIS(ISENSOR) ) THEN
        WRITE(NULOUT,*) CHSENSOR(ISENSOR)//': Dynamic emissivities used.'
        WRITE(NULOUT,*) ' Emissivity channel by channel:',&
         &   MEMIS_CHAN(ISENSOR,1:MSENSOR_CHANCOUNT(ISENSOR))
      ENDIF
      IF( LDYN_TSKIN(ISENSOR) ) THEN
        WRITE(NULOUT,*) CHSENSOR(ISENSOR)//': Dynamic skin temperature and atlas emissivities used.'
        WRITE(NULOUT,*) ' Skin temperature channel:',&
         &   MTSKIN_CHAN(ISENSOR)
      ENDIF
      IF( LDYN_ICE(ISENSOR) ) THEN
        WRITE(NULOUT,*) CHSENSOR(ISENSOR)//': Dynamic emissivities used for sea ice'
        WRITE(NULOUT,*) ' Emissivity channel by channel:',&
         &   MEMIS_CHAN(ISENSOR,1:MSENSOR_CHANCOUNT(ISENSOR))
      ENDIF
    ENDDO
    WRITE(NULOUT,*) '=============================================================================='
  ENDIF

!-----------------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEMIS_CONF',1,ZHOOK_HANDLE)
END SUBROUTINE SUEMIS_CONF
