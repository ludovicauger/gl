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
!   25-Mar-2012 LF Meunier: Add SEVIRI Atlas
!   21-Nov-2013 LF Meunier, P Chambon:  Add SAPHIR
!   19-Nov-2014 C.Lupu Updates to sensors and platform lists from rttov_consts
!   17-Sep-2015 P Chambon: Add GMI / MWHS2
!   10-Oct-2016 V Guidard: Add IASI
!   06-Jul-2018 F. Suzat: Add AMSR2 and MWRI

! End Modifications
! ----------------------------------------------------------------------------

!INTF_OFF
USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULUSR3
USE YOMEMIS  , ONLY : LATLAS_EMIS, LDYN_EMIS, LDYN_TSKIN, MEMIS_CHAN, &
                    & GRID_EMIS_AN1, GRID_EMIS_AN2, GRID_DATA_MODEL, &
                    & GRID_ATLAS_SSMI, GRID_ATLAS_SSMIS, GRID_ATLAS_SEVIRI, &
                    & GRID_ATLAS_IASI, LATLAS_PARAM_AMSU
USE YOMSATS  , ONLY : MSENSOR_MSG_HR
USE RTTOV_CONST  , ONLY : INST_ID_AMSUA,INST_ID_AMSUB,INST_ID_SSMI,INST_ID_SSMIS,&
                    & INST_ID_MHS, INST_ID_ATMS, INST_ID_SAPHIR, INST_ID_GMI, &
                    & INST_ID_MWHS2, INST_ID_AMSR2, INST_ID_IASI, INST_ID_MWRI
USE YOMMP0   , ONLY : NPROC

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)     :: ZHOOK_HANDLE
LOGICAL             :: LLNEEDED_AMSU, LLOPT_AMSU
LOGICAL             :: LLNEEDED_SSMI, LLOPT_SSMI, LLNEEDED_SSMIS, LLOPT_SSMIS
LOGICAL             :: LLNEEDED_SEV, LLOPT_SEV
LOGICAL             :: LLNEEDED_IASI, LLOPT_IASI
INTEGER(KIND=JPIM)  :: JPROC
INTEGER(KIND=JPIM)  :: IPROC_AN1, IPROC_AN2, IPROC_MODEL
INTEGER(KIND=JPIM)  :: IPROC_SSMI, IPROC_SSMIS
INTEGER(KIND=JPIM)  :: IPROC_SEV, IPROC_IASI

! Maximum number of atlas to be read in (to distribute IOs)
INTEGER(KIND=JPIM)  :: NMAX_ATLASES

#define FINDPROC(n) (1+(NPROC * (n-1))/MIN(NMAX_ATLASES,NPROC))

! ----------------------------------------------------------------------------

#include "atlas_read.intfb.h"
#include "atlas_bcast.intfb.h"

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_INIALL',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

JPROC = 0

!* 0.  NUMBER OF ATLASES TO BE READ

LLNEEDED_AMSU = LATLAS_EMIS(INST_ID_AMSUA)  .OR. LDYN_TSKIN(INST_ID_AMSUA)  &
         & .OR. LATLAS_EMIS(INST_ID_AMSUB)  .OR. LDYN_TSKIN(INST_ID_AMSUB)  &
         & .OR. LATLAS_EMIS(INST_ID_MHS)    .OR. LDYN_TSKIN(INST_ID_MHS)    &
         & .OR. LATLAS_EMIS(INST_ID_ATMS)   .OR. LDYN_TSKIN(INST_ID_ATMS)   &
         & .OR. LATLAS_EMIS(INST_ID_SAPHIR) .OR. LDYN_TSKIN(INST_ID_SAPHIR) &
         & .OR. LATLAS_EMIS(INST_ID_GMI)    .OR. LDYN_TSKIN(INST_ID_GMI)    &     
         & .OR. LATLAS_EMIS(INST_ID_MWHS2)  .OR. LDYN_TSKIN(INST_ID_MWHS2)         

LLOPT_AMSU    = LDYN_EMIS(INST_ID_AMSUA)   .OR. LDYN_EMIS(INST_ID_AMSUB)   &
         & .OR. LDYN_EMIS(INST_ID_MHS)     .OR. LDYN_EMIS(INST_ID_ATMS)   &
         & .OR. LDYN_EMIS(INST_ID_SAPHIR)  .OR. LDYN_EMIS(INST_ID_GMI)    &
         & .OR. LDYN_EMIS(INST_ID_MWHS2)

LLNEEDED_SSMI = LATLAS_EMIS(INST_ID_SSMI)  .OR. LDYN_TSKIN(INST_ID_SSMI)
LLOPT_SSMI    = LDYN_EMIS(INST_ID_SSMI)

LLNEEDED_SSMIS= LATLAS_EMIS(INST_ID_SSMIS) .OR. LDYN_TSKIN(INST_ID_SSMIS) &
         & .OR. LATLAS_EMIS(INST_ID_GMI)    .OR. LDYN_TSKIN(INST_ID_GMI)    &
         & .OR. LATLAS_EMIS(INST_ID_AMSR2)  .OR. LDYN_TSKIN(INST_ID_AMSR2)  &
         & .OR. LATLAS_EMIS(INST_ID_MWRI)  .OR. LDYN_TSKIN(INST_ID_MWRI)

LLOPT_SSMIS   = LDYN_EMIS(INST_ID_SSMIS) .OR. LDYN_EMIS(INST_ID_MWRI) &
         & .OR. LDYN_EMIS(INST_ID_AMSR2) .OR. LDYN_EMIS(INST_ID_GMI)

LLNEEDED_SEV  = LATLAS_EMIS(MSENSOR_MSG_HR).OR. LDYN_TSKIN(MSENSOR_MSG_HR)
LLOPT_SEV     = LDYN_EMIS(MSENSOR_MSG_HR)

LLNEEDED_IASI = LATLAS_EMIS(INST_ID_IASI).OR. LDYN_TSKIN(INST_ID_IASI)
LLOPT_IASI    = LDYN_EMIS(INST_ID_IASI)

NMAX_ATLASES = 0_JPIM

IF (LLNEEDED_AMSU .OR. LLOPT_AMSU) THEN
  NMAX_ATLASES = NMAX_ATLASES + 2
  IF (LATLAS_PARAM_AMSU) NMAX_ATLASES = NMAX_ATLASES + 1
ENDIF

IF (LLNEEDED_SSMI .OR. LLOPT_SSMI) NMAX_ATLASES = NMAX_ATLASES + 1

IF (LLNEEDED_SSMIS .OR. LLOPT_SSMIS) NMAX_ATLASES = NMAX_ATLASES + 1

IF (LLNEEDED_SEV .OR. LLOPT_SEV) NMAX_ATLASES = NMAX_ATLASES + 1

IF (LLNEEDED_IASI .OR. LLOPT_IASI) NMAX_ATLASES = NMAX_ATLASES + 1

!* 1.  For AMSU and ATMS

IPROC_AN1   = 0_jpim
IPROC_AN2   = 0_jpim
IPROC_MODEL = 0_jpim

IF( LLOPT_AMSU .OR. LLNEEDED_AMSU ) THEN

  JPROC = JPROC + 1
  IPROC_AN1 = FINDPROC(JPROC)
  CALL ATLAS_READ(NULUSR3,'ATLAS_AN1',IPROC_AN1,GRID_EMIS_AN1,LLNEEDED_AMSU)

  JPROC = JPROC + 1
  IPROC_AN2 = FINDPROC(JPROC)
  CALL ATLAS_READ(NULUSR3,'ATLAS_AN2',IPROC_AN2,GRID_EMIS_AN2,LLNEEDED_AMSU)

  IF ( LATLAS_PARAM_AMSU ) THEN
    JPROC = JPROC + 1
    IPROC_MODEL = FINDPROC(JPROC)
    CALL ATLAS_READ(NULUSR3,'COEF_MODEL',IPROC_MODEL,GRID_DATA_MODEL,LLNEEDED_AMSU)
  ENDIF

ENDIF

! ----------------------------------------------------------------------------

!* 2.  For SSMI

IPROC_SSMI  = 0_jpim

IF( LLOPT_SSMI .OR. LLNEEDED_SSMI ) THEN 

  JPROC = JPROC + 1
  IPROC_SSMI = FINDPROC(JPROC)
  CALL ATLAS_READ(NULUSR3,'ATLAS_SSMI',IPROC_SSMI,GRID_ATLAS_SSMI,LLNEEDED_SSMI)

ENDIF

! ----------------------------------------------------------------------------

!* 3.  For SSMIS

IPROC_SSMIS = 0_jpim

IF( LLOPT_SSMIS .OR. LLNEEDED_SSMIS ) THEN

  JPROC = JPROC + 1
  IPROC_SSMIS = FINDPROC(JPROC)
  CALL ATLAS_READ(NULUSR3,'ATLAS_SSMIS',IPROC_SSMIS,GRID_ATLAS_SSMIS,LLNEEDED_SSMIS)

ENDIF

! ----------------------------------------------------------------------------

!* 4.  For SEVIRI

IPROC_SEV = 0_jpim

IF( LLOPT_SEV .OR. LLNEEDED_SEV ) THEN

  JPROC = JPROC + 1
  IPROC_SEV = FINDPROC(JPROC)
  CALL ATLAS_READ(NULUSR3,'ATLAS_SEVIRI',IPROC_SEV,GRID_ATLAS_SEVIRI,LLNEEDED_SEV)

ENDIF

! ----------------------------------------------------------------------------

!* 5.  For IASI

IPROC_IASI = 0_jpim

IF( LLOPT_IASI .OR. LLNEEDED_IASI ) THEN

  JPROC = JPROC + 1
  IPROC_IASI = FINDPROC(JPROC)
  CALL ATLAS_READ(NULUSR3,'ATLAS_IASI',IPROC_IASI,GRID_ATLAS_IASI,LLNEEDED_IASI)

ENDIF

! ----------------------------------------------------------------------------

!* Final step : Broadcast the atlases to all the tasks

IF( NPROC > 1 ) THEN
  IF ( IPROC_AN1   > 0 .AND. IPROC_AN2   > 0 ) THEN
    CALL ATLAS_BCAST('DATA_EMIS_AN1',IPROC_AN1  ,GRID_EMIS_AN1)
    CALL ATLAS_BCAST('DATA_EMIS_AN2',IPROC_AN2  ,GRID_EMIS_AN2)
  END IF
  IF ( IPROC_MODEL > 0 ) CALL ATLAS_BCAST('DATA_MODEL'   ,IPROC_MODEL, &
                                & GRID_DATA_MODEL)
  IF ( IPROC_SSMI  > 0 ) CALL ATLAS_BCAST('DATA_SSMI'    ,IPROC_SSMI , &
                                & GRID_ATLAS_SSMI)
  IF ( IPROC_SSMIS > 0 ) CALL ATLAS_BCAST('DATA_SSMIS'   ,IPROC_SSMIS, &
                                & GRID_ATLAS_SSMIS)
  IF ( IPROC_SEV   > 0 ) CALL ATLAS_BCAST('DATA_SEVIRI'  ,IPROC_SEV, &
                                & GRID_ATLAS_SEVIRI)
  IF ( IPROC_IASI  > 0 ) CALL ATLAS_BCAST('DATA_IASI'   ,IPROC_IASI, &
                                & GRID_ATLAS_IASI)
ENDIF

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_INIALL',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_INIALL


