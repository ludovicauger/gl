SUBROUTINE ATLAS_INIALL()
! Purpose :
! -------
!   *ATLAS_INIALL* : Initialize/read all the emissivity atlases

! Interface :
! ---------
!   *CALL* ATLAS_INIALL()

! Input :
! -----
!   None.

! Output :
! ------
!   None.

! Externals :
! ---------
!   ATLAS_READ, ATLAS_BCAST

! Method :
! ------
!   1. The atlas files are read concurently by different tasks
!   2. The atlas arrays are broadcasted at the end

! Reference :
! ---------

! Author :
! ------
!   31-Jul-2012 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

!INTF_OFF
USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULUSR3
USE YOMEMIS  , ONLY : LATLAS_EMIS, LDYN_EMIS, LDYN_TSKIN, MEMIS_CHAN, &
                    & GRID_EMIS_AN1, GRID_EMIS_AN2, GRID_DATA_MODEL, &
                    & GRID_ATLAS_SSMI, GRID_ATLAS_SSMIS, &
                    & LATLAS_PARAM_AMSU
USE YOMSATS  , ONLY : MSENSOR_AMSUA,MSENSOR_AMSUB,MSENSOR_SSMI,MSENSOR_SSMIS,&
                    & MSENSOR_MHS, MSENSOR_ATMS
USE YOMMP0   , ONLY : NPROC

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)     :: ZHOOK_HANDLE
LOGICAL             :: LLNEEDED
INTEGER(KIND=JPIM)  :: JPROC
INTEGER(KIND=JPIM)  :: IPROC_AN1, IPROC_AN2, IPROC_MODEL
INTEGER(KIND=JPIM)  :: IPROC_SSMI, IPROC_SSMIS

! ----------------------------------------------------------------------------

#include "atlas_read.intfb.h"
#include "atlas_bcast.intfb.h"

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_INIALL',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

JPROC = 0

!* 1.  For AMSU and ATMS

IPROC_AN1   = 0_jpim
IPROC_AN2   = 0_jpim
IPROC_MODEL = 0_jpim

LLNEEDED = LATLAS_EMIS(MSENSOR_AMSUA) .OR. LDYN_TSKIN(MSENSOR_AMSUA)  &
    & .OR. LATLAS_EMIS(MSENSOR_AMSUB) .OR. LDYN_TSKIN(MSENSOR_AMSUB)  &
    & .OR. LATLAS_EMIS(MSENSOR_MHS)   .OR. LDYN_TSKIN(MSENSOR_MHS)    &
    & .OR. LATLAS_EMIS(MSENSOR_ATMS)  .OR. LDYN_TSKIN(MSENSOR_ATMS)

IF(      LDYN_EMIS(MSENSOR_AMSUA) .OR. LDYN_EMIS(MSENSOR_AMSUB)   &
 &  .OR. LDYN_EMIS(MSENSOR_MHS)   .OR. LDYN_EMIS(MSENSOR_ATMS)   &
 &  .OR. LLNEEDED ) THEN

  JPROC = JPROC + 1
  IPROC_AN1 = JPROC
  CALL ATLAS_READ(NULUSR3,'ATLAS_AN1',IPROC_AN1,GRID_EMIS_AN1,LLNEEDED)

  JPROC = JPROC + 1
  IPROC_AN2 = JPROC
  CALL ATLAS_READ(NULUSR3,'ATLAS_AN2',IPROC_AN2,GRID_EMIS_AN2,LLNEEDED)

  IF ( LATLAS_PARAM_AMSU ) THEN
    JPROC = JPROC + 1
    IPROC_MODEL = JPROC
    CALL ATLAS_READ(NULUSR3,'COEF_MODEL',IPROC_MODEL,GRID_DATA_MODEL,LLNEEDED) 
  ENDIF

ENDIF

! ----------------------------------------------------------------------------

!* 2.  For SSMI

IPROC_SSMI  = 0_jpim

LLNEEDED = LATLAS_EMIS(MSENSOR_SSMI) .OR. LDYN_TSKIN(MSENSOR_SSMI)

IF(      LDYN_EMIS(MSENSOR_SSMI) .OR. LLNEEDED ) THEN 

  JPROC = JPROC + 1
  IPROC_SSMI = JPROC
  CALL ATLAS_READ(NULUSR3,'ATLAS_SSMI',IPROC_SSMI,GRID_ATLAS_SSMI,LLNEEDED)

ENDIF

! ----------------------------------------------------------------------------

!* 3.  For SSMIS

IPROC_SSMIS = 0_jpim

LLNEEDED = LATLAS_EMIS(MSENSOR_SSMIS) .OR. LDYN_TSKIN(MSENSOR_SSMIS)

IF(     LDYN_EMIS(MSENSOR_SSMIS) .OR. LLNEEDED ) THEN

  JPROC = JPROC + 1
  IPROC_SSMIS = JPROC
  CALL ATLAS_READ(NULUSR3,'ATLAS_SSMIS',IPROC_SSMIS,GRID_ATLAS_SSMIS,LLNEEDED)

ENDIF

! ----------------------------------------------------------------------------

!* Final step : Broadcast the atlases to all the tasks

IF( NPROC > 1 ) THEN
  IF ( IPROC_AN1   /= 0 .AND. IPROC_AN2   /= 0 ) THEN
    CALL ATLAS_BCAST('DATA_EMIS_AN1',IPROC_AN1  ,GRID_EMIS_AN1)
    CALL ATLAS_BCAST('DATA_EMIS_AN2',IPROC_AN2  ,GRID_EMIS_AN2)
  END IF
  IF ( IPROC_MODEL /= 0 ) CALL ATLAS_BCAST('DATA_MODEL'   ,IPROC_MODEL, &
                                & GRID_DATA_MODEL)
  IF ( IPROC_SSMI  /= 0 ) CALL ATLAS_BCAST('DATA_SSMI'    ,IPROC_SSMI , &
                                & GRID_ATLAS_SSMI)
  IF ( IPROC_SSMIS /= 0 ) CALL ATLAS_BCAST('DATA_SSMIS'   ,IPROC_SSMIS, &
                                & GRID_ATLAS_SSMIS)
ENDIF

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_INIALL',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_INIALL
