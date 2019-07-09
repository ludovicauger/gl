MODULE VARBC_RAD
!-----------------------------------------------------------------------
!   VARBC_RAD - Module for variational bias correction (radiance data)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (radiance data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   Qifeng Lu   2009/Mar/11  Add FY3A IRAS, MWTS, MWHS and MWRI
!   11/03/2009   W. Bell  Windsat changes
!   Paul Poli   2011/03/03   Specify quality control parameters, RAD-only coldstart
!   22/03/2011   Niels Bormann  Add ATMS
!   23/11/2011  C. Lupu Add ch8 for Met-9 ASR
!   01/10/2012   LF Meunier  New predictors for ATMS and SSMIS window channels
!   21/11/2013   LF Meunier P Chambon: Add SAPHIR
!   24/02/2014   V Guidard   New predictors for all sensors for low model top
!   06/03/2014   LF Meunier  Add the cos(solar zenith angle) predictor for SSMI/S
!   25/04/2014   LF Meunier  New predictors for all sensors for low model top (bugfix)
!   01/09/2014   LF Meunier  Add llincr (incremental solution for VarBC params)
!   19/11/2014  C. Lupu       Updates to sensors and platform lists from rttov_consts
!   04/08/2015   J. Letertre-Danczak add AHI
!   17/09/2015   P Chambon Add GMI
!   23/09/2015   V. GUidard  Add AHI
!   01/08/2016   N. Bormann  CVarBC
!   12/02/2016   F Suzat Add MWHS2
!   28/09/2018   V. Guidard  Add ABI
!------------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE PARCMA  , ONLY : JPMXTOCH 
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMLUN  , ONLY : NULOUT, NULNAM
USE YOMANCS , ONLY : RMDI 
USE YOMCOCTP, ONLY : NSATEM, NGTHRB
USE YOMCT0  , ONLY : LECMWF
USE YOMSATS , ONLY : SATGRP_TABLE, NSATGRP, AIRSCHAN, IASICHAN, &
                   & M__NUMIASICHANS, CRISCHAN, M__NUMCRISCHANS, MSENSOR_MSG_HR
USE RTTOV_CONST, ONLY : INST_ID_HIRS, INST_ID_MSU, INST_ID_SSU, &
                   & INST_ID_IRAS, INST_ID_MWTS, INST_ID_MWHS, INST_ID_MWRI, &
                   & INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS, INST_ID_SSMI, &
                   & INST_ID_MVIRI, INST_ID_GOESIM, INST_ID_AIRS, &
                   & INST_ID_MTSATIM, INST_ID_SEVIRI, INST_ID_VISSR, &
                   & INST_ID_SSMIS, INST_ID_AMSRE, INST_ID_AMSR2, INST_ID_TMI, &
                   & INST_ID_IASI, INST_ID_CRIS, INST_ID_WINDSAT, INST_ID_ATMS, &
                   & INST_ID_SAPHIR, INST_ID_MWTS2, INST_ID_GMI, INST_ID_MWHS2, &
                   & INST_ID_AHI,INST_ID_ABI,INST_ID_MTVZAGY, NINST
USE VARBC_PRED, ONLY: JPMXNPARAM
USE VARBC_TABLE, ONLY: JPSTART_ZERO, JPSTART_MODE, JPMXNQCPARMS 

USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_RAD, LCOLDSTART_RAD
PUBLIC VARBC_RAD_CONFIG, VARBC_RAD_GROUPS
PUBLIC VARBC_RAD_VARBCIX, VARBC_RAD_PRED
PUBLIC VARBC_RAD_MIN, VARBC_RAD_GROUPDESCR

PUBLIC NCLD_AIRS
PUBLIC TYPE_CONFIG, YCONFIG

INTERFACE VARBC_RAD_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_RAD_CONFIG

INTERFACE VARBC_RAD_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_RAD_GROUPS

INTERFACE VARBC_RAD_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_RAD_GROUPDESCR

INTERFACE VARBC_RAD_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_RAD_PRED

INTERFACE VARBC_RAD_VARBCIX
  MODULE PROCEDURE SET_VARBCIX
END INTERFACE VARBC_RAD_VARBCIX

INTERFACE VARBC_RAD_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_RAD_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_RAD'

! Table for available satellite/sensor combinations 
! -------------------------------------------------
TYPE TYPE_SENSORS
  INTEGER(KIND=JPIM) :: NBUFRID 
  INTEGER(KIND=JPIM) :: NSENSOR 
END TYPE TYPE_SENSORS

INTEGER(KIND=JPIM), PARAMETER :: JPMXNS = 1000   ! max number of sat/sensor combinations
TYPE(TYPE_SENSORS) :: YSENSORS(1:JPMXNS)

! Table for settings by sensor/channel
! ------------------------------------
TYPE :: TYPE_CONFIG
  INTEGER(KIND=JPIM) :: NPARAM            ! number of parameters
  INTEGER(KIND=JPIM) :: NPREDCS(JPMXNPARAM)   ! list of predictors
  LOGICAL            :: LLCONST(JPMXNPARAM)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: ZPARAMS(JPMXNPARAM)   ! a priori parameter values
  REAL(KIND=JPRB)    :: DFGDEP            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: QCPARMS(JPMXNQCPARMS)  ! quality control parameters
  INTEGER(KIND=JPIM) :: NCSTART           ! cold start option
  INTEGER(KIND=JPIM) :: NBGSTDV           ! eqv #obs for background constraint
  LOGICAL            :: LRESET            ! flag to reset parameters
  LOGICAL            :: LLINCR            ! flag for incremental solution
  LOGICAL            :: LLMASKRS          ! flag for radiosonde masking
  LOGICAL            :: LLMASKCLD         ! flag for AIRS VISNIR cloud-cover masking
  LOGICAL            :: LCVARBC           ! flag for constrained VarBC
  REAL(KIND=JPRB)    :: BIASCOR_CON ! prescribed bias value for CVarBC
  REAL(KIND=JPRB)    :: BIASERR_CON ! error for the size of the bias correction
  REAL(KIND=JPRB)    :: ALPHA_CON   ! tuning factor for the CVARBC cost function
END TYPE TYPE_CONFIG

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(TYPE_CONFIG)  :: YCONFIG(0:NINST-1,1:JPMXTOCH)
LOGICAL            :: LBC_RAD, LCOLDSTART_RAD
LOGICAL            :: LBC_HIRS,  LBC_MSU,      LBC_SSU,   LBC_AMSUA, LBC_AMSUB, &
                    & LBC_IRAS,  LBC_MWTS,     LBC_MWHS,  LBC_MWRI, &
                    & LBC_SSMI,  LBC_MVIRI, LBC_AIRS,  LBC_IASI, LBC_CRIS, LBC_GOESIM, &
                    & LBC_SEVIRI,   LBC_MTSATIM, LBC_VISSR, LBC_MHS,   LBC_SSMIS, &
                    & LBC_AMSRE, LBC_TMI,      LBC_MSG_HR, LBC_WINDSAT, LBC_ATMS, &
                    & LBC_MWTS2, LBC_SAPHIR,LBC_AMSR2, LBC_GMI, LBC_MWHS2, &
                    & LBC_AHI, LBC_ABI, LBC_MTVZAGY
INTEGER(KIND=JPIM) :: NBG_HIRS,  NBG_MSU,      NBG_SSU,   NBG_AMSUA, NBG_AMSUB, &
                    & NBG_IRAS,  NBG_MWTS,     NBG_MWHS,  NBG_MWRI, &
                    & NBG_SSMI,  NBG_MVIRI, NBG_AIRS,  NBG_IASI, NBG_CRIS,  NBG_GOESIM, &
                    & NBG_SEVIRI,   NBG_MTSATIM, NBG_VISSR, NBG_MHS,   NBG_SSMIS, &
                    & NBG_AMSRE, NBG_TMI,      NBG_MSG_HR, NBG_WINDSAT, NBG_ATMS, &
                    & NBG_MWTS2, NBG_SAPHIR,NBG_AMSR2, NBG_GMI, NBG_MWHS2, &
                    & NBG_AHI, NBG_ABI, NBG_MTVZAGY
LOGICAL            :: LCONST             ! Keep all VarBC parameters fixed
LOGICAL            :: LINCR              ! Incremental solution for VarBC parameters
                                         ! (i.e in 2nd and later minimisation we start
                                         ! from the latest estimates of the bias
                                         ! parameters). If false, we start from the
                                         ! background bias parameters.
LOGICAL            :: LMASKRS            ! Radiosonde vicinity masking
LOGICAL            :: LCLD_AIRS          ! AIRS VISNIR cloud cover masking
INTEGER(KIND=JPIM) :: NCLD_AIRS          ! AIRS VISNIR cloud cover percentage
INTEGER(KIND=JPIM) :: NCSTART_RAD        ! Global cold start configuration

NAMELIST /NAMVARBC_RAD/ YCONFIG, &
                & LBC_RAD, &
                & LCOLDSTART_RAD, &
                & LBC_HIRS,  LBC_MSU,      LBC_SSU,   LBC_AMSUA, LBC_AMSUB, &
                & LBC_IRAS,  LBC_MWTS,     LBC_MWTS2, LBC_MWHS,  LBC_MWRI, &
                & LBC_SSMI,  LBC_MVIRI, LBC_AIRS,  LBC_IASI,   LBC_CRIS, LBC_GOESIM, &
                & LBC_SEVIRI,   LBC_MTSATIM, LBC_VISSR, LBC_MHS,   LBC_SSMIS, &
                & LBC_AMSRE, LBC_TMI,      LBC_MSG_HR, LBC_WINDSAT, LBC_ATMS, & 
                & LBC_SAPHIR, LBC_AMSR2, LBC_GMI, LBC_AHI, LBC_ABI, LBC_MWHS2, & 
                & LBC_MTVZAGY, &
                & NBG_HIRS,  NBG_MSU,      NBG_SSU,   NBG_AMSUA, NBG_AMSUB, &
                & NBG_IRAS,  NBG_MWTS,     NBG_MWTS2, NBG_MWHS,  NBG_MWRI, &
                & NBG_SSMI,  NBG_MVIRI, NBG_AIRS,  NBG_IASI,  NBG_CRIS, NBG_GOESIM, &
                & NBG_SEVIRI,   NBG_MTSATIM, NBG_VISSR, NBG_MHS,   NBG_SSMIS, &
                & NBG_AMSRE, NBG_TMI,      NBG_MSG_HR, NBG_WINDSAT, NBG_ATMS,&
                & NBG_SAPHIR, NBG_AMSR2, NBG_GMI, NBG_AHI, NBG_ABI, NBG_MWHS2, &
                & NBG_MTVZAGY, &
                & LCONST, LINCR, LMASKRS, LCLD_AIRS, NCLD_AIRS, NCSTART_RAD
!-----------------------------------------------------------------------

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "read_iasichans.intfb.h"
#include "read_crischans.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE CONFIG

!-----------------------------------------------------------------------
!   config - Configure radiance VarBC

!   Interface.
!   ----------
!   CALL config

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: I, IS, IC, IERR
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (config)'

IF (LHOOK) CALL DR_HOOK('VarBC_rad:config',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') MYNAME//': Configuring radiance VarBC'


! default settings:
! ----------------

DO IS = 0, NINST-1
  DO IC = 1, JPMXTOCH
    YCONFIG(IS,IC)%NPARAM     = 0  
    YCONFIG(IS,IC)%NPREDCS(:) = 0
    YCONFIG(IS,IC)%ZPARAMS(:) = RMDI
    YCONFIG(IS,IC)%LLCONST(:) = .FALSE.
    YCONFIG(IS,IC)%DFGDEP     = 20.0_JPRB
    YCONFIG(IS,IC)%QCPARMS    = (/999.0_JPRB,30.0_JPRB/)  ! quality control parameters
    YCONFIG(IS,IC)%NBGSTDV    = 0
    YCONFIG(IS,IC)%LRESET     = .FALSE.
    YCONFIG(IS,IC)%LLINCR     = .FALSE. 
    YCONFIG(IS,IC)%LLMASKRS   = .FALSE. 
    YCONFIG(IS,IC)%LLMASKCLD  = .FALSE.
    YCONFIG(IS,IC)%LCVARBC    = .false.
    YCONFIG(IS,IC)%BIASCOR_CON = 0.0_JPRB
    YCONFIG(IS,IC)%BIASERR_CON = 1.0e7
    YCONFIG(IS,IC)%ALPHA_CON   = 1.0_JPRB
  ENDDO
ENDDO

IF (LECMWF) THEN
  DO IC = 1, 15
    SELECT CASE (IC)
    CASE (1:7,9:13)
      YCONFIG(INST_ID_HIRS, IC)%NPARAM = 8
      YCONFIG(INST_ID_HIRS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    CASE (14,15)
      YCONFIG(INST_ID_HIRS, IC)%NPARAM = 9
      YCONFIG(INST_ID_HIRS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
    CASE (8)
      YCONFIG(INST_ID_HIRS,  8)%NPARAM = 4
      YCONFIG(INST_ID_HIRS,  8)%NPREDCS(1:4) = (/0,8,9,10/)
    END SELECT 
  ENDDO
ELSE
  DO IC = 1, 15
    SELECT CASE (IC)
    CASE (1:7,9,12)
      YCONFIG(INST_ID_HIRS, IC)%NPARAM = 8
      YCONFIG(INST_ID_HIRS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    CASE(10,11,13)
      YCONFIG(INST_ID_HIRS, IC)%NPARAM = 6
      YCONFIG(INST_ID_HIRS, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
    CASE (14)
      YCONFIG(INST_ID_HIRS, IC)%NPARAM = 7
      YCONFIG(INST_ID_HIRS, IC)%NPREDCS(1:7) = (/0,1,2,8,9,10,12/)
    CASE (15)
      YCONFIG(INST_ID_HIRS, IC)%NPARAM = 9
      YCONFIG(INST_ID_HIRS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
    CASE (8)
      YCONFIG(INST_ID_HIRS,  8)%NPARAM = 4
      YCONFIG(INST_ID_HIRS,  8)%NPREDCS(1:4) = (/0,8,9,10/)
    END SELECT
  ENDDO
ENDIF

DO IC = 1, 4
  YCONFIG(INST_ID_MSU, IC)%NPARAM = 8
  YCONFIG(INST_ID_MSU, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
ENDDO

DO IC = 1, 3
  YCONFIG(INST_ID_SSU, IC)%NPARAM = 8
  YCONFIG(INST_ID_SSU, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
ENDDO

DO IC = 1, 20
  SELECT CASE (IC)
  ! For 1:3 predictor 12 is used due to instrument biases.
  ! For the other channels it's RT biases.
  CASE (1:3,16:17,19,20)
    YCONFIG(INST_ID_IRAS, IC)%NPARAM = 9
    YCONFIG(INST_ID_IRAS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
  CASE (4:8,10:15,18)
    YCONFIG(INST_ID_IRAS, IC)%NPARAM = 8
    YCONFIG(INST_ID_IRAS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  CASE (9)
  ! Qifeng used the 8-predictor model for channel 9
    YCONFIG(INST_ID_IRAS, IC)%NPARAM = 4
    YCONFIG(INST_ID_IRAS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
  END SELECT
ENDDO

DO IC = 1, 4
  YCONFIG(INST_ID_MWTS, IC)%NPARAM = 8
  YCONFIG(INST_ID_MWTS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
ENDDO

DO IC = 1, 5
  SELECT CASE (IC)
  CASE (1:2)
    YCONFIG(INST_ID_MWHS, IC)%NPARAM = 4
    YCONFIG(INST_ID_MWHS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
  CASE (3:5)
    YCONFIG(INST_ID_MWHS, IC)%NPARAM = 8
    YCONFIG(INST_ID_MWHS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT
ENDDO

DO IC = 1, 23
  SELECT CASE (IC)
  CASE (1:2)
    YCONFIG(INST_ID_MWTS2, IC)%NPARAM = 4
    YCONFIG(INST_ID_MWTS2, IC)%NPREDCS(1:4) = (/0,8,9,10/)
  CASE (3)
    YCONFIG(INST_ID_MWTS2, IC)%NPARAM = 8
    YCONFIG(INST_ID_MWTS2, IC)%NPREDCS(1:8) = (/0,8,9,10,15,16,17,18/)
  CASE (4)
    YCONFIG(INST_ID_MWTS2, IC)%NPARAM = 12
    YCONFIG(INST_ID_MWTS2, IC)%NPREDCS(1:12) = (/0,1,2,5,6,8,9,10,15,16,17,18/)
  CASE (5:13)
    YCONFIG(INST_ID_MWTS2, IC)%NPARAM = 8
    YCONFIG(INST_ID_MWTS2, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT 
ENDDO

DO IC = 1, 10
  YCONFIG(INST_ID_MWRI, IC)%NPARAM = 7
  YCONFIG(INST_ID_MWRI, IC)%NPREDCS(1:7) = (/0,3,4,7,8,9,10/)
ENDDO

IF (LECMWF) THEN
  DO IC = 3, 14
    SELECT CASE (IC)
    CASE (3)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 4
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (4)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 8
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:8) = (/0,8,9,10,15,16,17,18/)
    CASE (5)
!     yconfig(INST_ID_AMSUA, ic)%nparam = 10
!     yconfig(INST_ID_AMSUA, ic)%npredcs(1:10) = (/0,1,2,8,9,10,15,16,17,18/)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 12
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:12) = (/0,1,2,5,6,8,9,10,15,16,17,18/) 
    CASE (6:14)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 8
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT 
  ENDDO
ELSE
  DO IC = 3, 14
    SELECT CASE (IC)
    CASE (3)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 4
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (4)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 8
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:8) = (/0,8,9,10,15,16,17,18/)
    CASE (5)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 10
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:10) = (/0,1,2,8,9,10,15,16,17,18/)
    CASE (6:8)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 6
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
    CASE (9:14)
      YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 8
      YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT
  ENDDO
ENDIF

IF (LECMWF) THEN
  DO IC = 2, 5
    SELECT CASE (IC)
    CASE (2)
      YCONFIG(INST_ID_AMSUB, IC)%NPARAM = 4
      YCONFIG(INST_ID_AMSUB, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (3:5)
      YCONFIG(INST_ID_AMSUB, IC)%NPARAM = 8
      YCONFIG(INST_ID_AMSUB, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT 
  ENDDO
ELSE
  DO IC = 2, 5
    SELECT CASE (IC)
    CASE (2)
      YCONFIG(INST_ID_AMSUB, IC)%NPARAM = 4
      YCONFIG(INST_ID_AMSUB, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (3:5)
      YCONFIG(INST_ID_AMSUB, IC)%NPARAM = 6
      YCONFIG(INST_ID_AMSUB, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
    END SELECT
  ENDDO
ENDIF

IF (LECMWF) THEN
  DO IC = 2, 5
    SELECT CASE (IC)
    CASE (2)
      YCONFIG(INST_ID_MHS, IC)%NPARAM = 4
      YCONFIG(INST_ID_MHS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (3:5)
      YCONFIG(INST_ID_MHS, IC)%NPARAM = 8
      YCONFIG(INST_ID_MHS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT 
  ENDDO
ELSE
  DO IC = 2, 5
    SELECT CASE (IC)
    CASE (2)
      YCONFIG(INST_ID_MHS, IC)%NPARAM = 4
      YCONFIG(INST_ID_MHS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (3:5)
      YCONFIG(INST_ID_MHS, IC)%NPARAM = 6
      YCONFIG(INST_ID_MHS, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
    END SELECT
  ENDDO
ENDIF

DO IC = 1, 7
  YCONFIG(INST_ID_SSMI, IC)%NPARAM = 7
  YCONFIG(INST_ID_SSMI, IC)%NPREDCS(1:7) = (/0,3,4,7,8,9,10/)
ENDDO

YCONFIG(INST_ID_MVIRI, 1)%NPARAM = 4
YCONFIG(INST_ID_MVIRI, 1)%NPREDCS(1:4) = (/0,1,2,4/)
YCONFIG(INST_ID_MVIRI, 2)%NPARAM = 1
YCONFIG(INST_ID_MVIRI, 2)%NPREDCS(1:1) = (/0/)

DO IC = 2, 8
  SELECT CASE (IC)
  CASE (2:3)
    YCONFIG(INST_ID_SEVIRI, IC)%NPARAM = 3
    YCONFIG(INST_ID_SEVIRI, IC)%NPREDCS(1:3) = (/0,1,2/)
  CASE (6,8)
    YCONFIG(INST_ID_SEVIRI, IC)%NPARAM = 1
    YCONFIG(INST_ID_SEVIRI, IC)%NPREDCS(1:1) = (/0/)
  CASE (4,7)
    IF (.NOT. LECMWF) THEN
      YCONFIG(INST_ID_SEVIRI, IC)%NPARAM = 1
      YCONFIG(INST_ID_SEVIRI, IC)%NPREDCS(1:1) = (/0/)
    ENDIF
  CASE (5)
    IF (.NOT. LECMWF) THEN
      YCONFIG(INST_ID_SEVIRI, IC)%NPARAM = 5
      YCONFIG(INST_ID_SEVIRI, IC)%NPREDCS(1:5) = (/0,1,2,5,6/)
    ENDIF
  END SELECT 
ENDDO

DO IC = 2, 8
  SELECT CASE (IC)
  CASE (2:4,6:8)
    YCONFIG(MSENSOR_MSG_HR, IC)%NPARAM = 5
    YCONFIG(MSENSOR_MSG_HR, IC)%NPREDCS(1:5) = (/0,1,2,3,4/)
  END SELECT 
ENDDO

YCONFIG(INST_ID_GOESIM,  2)%NPARAM = 4
YCONFIG(INST_ID_GOESIM,  2)%NPREDCS(1:4) = (/0,1,2,36/)
DO IC=3,4
  YCONFIG(INST_ID_GOESIM, IC)%NPARAM = 2
  YCONFIG(INST_ID_GOESIM, IC)%NPREDCS(1:2) = (/0,36/)
ENDDO

YCONFIG(INST_ID_MTSATIM, 1)%NPARAM = 1
YCONFIG(INST_ID_MTSATIM, 1)%NPREDCS(1:1) = (/0/)
YCONFIG(INST_ID_MTSATIM, 3)%NPARAM = 4
YCONFIG(INST_ID_MTSATIM, 3)%NPREDCS(1:4) = (/0,1,2,4/)

DO IC = 2, 10
  SELECT CASE (IC)
  CASE (2:4)
    YCONFIG(INST_ID_ABI, IC)%NPARAM = 4
    YCONFIG(INST_ID_ABI, IC)%NPREDCS(1:4) = (/0,1,2,36/)
  CASE (6)
    IF (.NOT.LECMWF) THEN
      YCONFIG(INST_ID_ABI, ic)%NPARAM = 6
      YCONFIG(INST_ID_ABI, ic)%NPREDCS(1:6) = (/0,1,2,5,6,36/)
    ENDIF
  CASE (7:10)
    YCONFIG(INST_ID_ABI, IC)%NPARAM = 2
    YCONFIG(INST_ID_ABI, IC)%NPREDCS(1:2) = (/0,36/)
  END SELECT
ENDDO

DO IC = 2, 10
  SELECT CASE (IC)
  CASE (2:4)
    YCONFIG(INST_ID_AHI, IC)%NPARAM = 4
    YCONFIG(INST_ID_AHI, IC)%NPREDCS(1:4) = (/0,1,2,36/)
  CASE (6)
    IF (.NOT.LECMWF) THEN
      YCONFIG(INST_ID_AHI, ic)%NPARAM = 6
      YCONFIG(INST_ID_AHI, ic)%NPREDCS(1:6) = (/0,1,2,5,6,36/)
    ENDIF
  CASE (7:10)
    YCONFIG(INST_ID_AHI, IC)%NPARAM = 2
    YCONFIG(INST_ID_AHI, IC)%NPREDCS(1:2) = (/0,36/)
  END SELECT
ENDDO

YCONFIG(INST_ID_VISSR,    3)%NPARAM = 4
YCONFIG(INST_ID_VISSR,    3)%NPREDCS(1:4) = (/0,1,2,4/)

DO I = 1, SIZE(AIRSCHAN)
  IC = AIRSCHAN(I)
  SELECT CASE (IC)
  CASE (325:914)
! case (325:1286)
    YCONFIG(INST_ID_AIRS, IC)%NPARAM = 4
    YCONFIG(INST_ID_AIRS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
  CASE (1921:1928)
    YCONFIG(INST_ID_AIRS, IC)%NPARAM = 9
    YCONFIG(INST_ID_AIRS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
  CASE DEFAULT
    YCONFIG(INST_ID_AIRS, IC)%NPARAM = 8
    YCONFIG(INST_ID_AIRS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT
ENDDO

IF (.NOT.(ALLOCATED(IASICHAN))) THEN
  CALL READ_IASICHANS(IERR)        ! Get the IASI channels if required
  IF (IERR==1) CALL ABOR1(MYNAME//': Problem reading IASICHAN')
ENDIF

IF (M__NUMIASICHANS > 0) THEN
  IF (LECMWF) THEN
    DO I = 1, SIZE(IASICHAN)
      IC = IASICHAN(I)
      SELECT CASE (IC)
      CASE (380:1400,1700:2400)
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 4
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:4) = (/0,8,9,10/)
      CASE DEFAULT
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 8
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
      END SELECT
    ENDDO
  ELSE
    DO I = 1, SIZE(IASICHAN)
      IC = IASICHAN(I)
      SELECT CASE (IC)
      CASE (380:426,432,439,445,559,2119)
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 4
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:4) = (/0,8,9,10/)
      CASE (428,434,457:552,566:1133,1820:2094)
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 5
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:5) = (/0,8,9,10,15/)
      CASE (327,345,350,356,375,2213,2271:3093,3105:3165,3175:3244,&
       &3252:3263,3303,3312:3375,3411:3440,3446,3458:3484,3497:3504,3509:3518,&
       &3527:3540,3580,3586,3599,3658,3943,5371:5397,5485,8492,6003,6982:6997)
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 6
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
      CASE (1191:1271,1786:1805,2239,2245,5130,5368,5399:5483,5502:5994,7267:8007)
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 7
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:7) = (/0,1,2,8,9,10,15/)
      CASE(1479:1536,1639,1652:1671)
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 9
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,15/)
      CASE DEFAULT
        YCONFIG(INST_ID_IASI, IC)%NPARAM = 8
        YCONFIG(INST_ID_IASI, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
      END SELECT
    ENDDO
  ENDIF
ENDIF

IF (.NOT.(ALLOCATED(CRISCHAN))) THEN
  CALL READ_CRISCHANS(IERR)        ! Get the cris channels if required
  IF (IERR==1) CALL ABOR1(MYNAME//': Problem reading crisCHAN')
ENDIF

IF (M__NUMCRISCHANS > 0) THEN
  IF (LECMWF) THEN
    DO I = 1, SIZE(CRISCHAN)
      IC = CRISCHAN(I)
      SELECT CASE (IC)
      CASE (149:733)
        YCONFIG(INST_ID_CRIS, IC)%NPARAM = 4
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
      CASE (1147:1305)
        YCONFIG(INST_ID_CRIS, IC)%NPARAM = 9
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
      CASE DEFAULT
        YCONFIG(INST_ID_CRIS, IC)%NPARAM = 8
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
      END SELECT
    ENDDO
  ELSE
    DO I = 1, SIZE(CRISCHAN)
      IC = CRISCHAN(I)
      SELECT CASE (IC)
      CASE (149:733)
        YCONFIG(INST_ID_CRIS, IC)%NPARAM = 4
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
      CASE (734:785,793:877,885:909,917,921,929,933,941,949,957:969,&
          & 985,989,997,1005:1041,1049:1061,1073:1077,1085,1089,1097,&
          & 1101,1109,1113,1125,1129,1137,1141)
       YCONFIG(INST_ID_CRIS, IC)%NPARAM = 6
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
      CASE (1147:1305)
        YCONFIG(INST_ID_CRIS, IC)%NPARAM = 7
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:7) = (/0,1,2,8,9,10,12/)
      CASE DEFAULT
        YCONFIG(INST_ID_CRIS, IC)%NPARAM = 8
        YCONFIG(INST_ID_CRIS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
      END SELECT
    ENDDO
  ENDIF
ENDIF

IF (LECMWF) THEN
  DO IC = 1, 24
    SELECT CASE (IC)
    CASE (1,3:7,9:11,19:24)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 9
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,11/)
    CASE (2,8)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 2
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:2) = (/0,15/)
    CASE (12:18)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 8
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
    END SELECT 
  ENDDO
ELSE
  DO IC = 1, 24
    SELECT CASE (IC)
    CASE (1,4,9:11)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 8
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:8) = (/0,1,2,8,9,10,11,36/)
    CASE (3,5:7,19:24)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 10
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:10) = (/0,1,2,5,6,8,9,10,11,36/)
    CASE (2,8)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 5
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:5) = (/0,8,9,15,36/)
    CASE (12:18)
      YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 9
      YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:9) = (/0,3,4,7,8,9,10,11,36/)
    END SELECT
  ENDDO
ENDIF

IF (.NOT. LECMWF) THEN
  DO IC = 1, 29
    SELECT CASE (IC)
    CASE (1:10)
      YCONFIG(INST_ID_MTVZAGY, IC)%NPARAM = 8
      YCONFIG(INST_ID_MTVZAGY, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
    CASE (11:24)
      YCONFIG(INST_ID_MTVZAGY, IC)%NPARAM = 9
      YCONFIG(INST_ID_MTVZAGY, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,11/)
    CASE (25:26)
      YCONFIG(INST_ID_MTVZAGY, IC)%NPARAM = 8
      YCONFIG(INST_ID_MTVZAGY, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
    CASE (27:29)
      YCONFIG(INST_ID_MTVZAGY, IC)%NPARAM = 7
      YCONFIG(INST_ID_MTVZAGY, IC)%NPREDCS(1:7) = (/0,1,2,8,9,10,11/)
    END SELECT
  ENDDO
ENDIF



DO IC = 1, 12
  YCONFIG(INST_ID_AMSRE, IC)%NPARAM = 8
  YCONFIG(INST_ID_AMSRE, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
ENDDO

DO IC = 1, 14
  YCONFIG(INST_ID_AMSR2, IC)%NPARAM = 8
  YCONFIG(INST_ID_AMSR2, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
ENDDO

DO IC = 1, 9
  YCONFIG(INST_ID_TMI, IC)%NPARAM = 8
  YCONFIG(INST_ID_TMI, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
ENDDO

DO IC = 1, 16
  YCONFIG(INST_ID_WINDSAT, IC)%NPARAM = 8
  YCONFIG(INST_ID_WINDSAT, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
ENDDO

IF (LECMWF) THEN
  DO IC = 1, 22
    SELECT CASE (IC)
    CASE (1:4,16)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 4
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (5,17)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 8
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:8) = (/0,8,9,10,15,16,17,18/)
    CASE (6)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 12
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:12) = (/0,1,2,5,6,8,9,10,15,16,17,18/)
    CASE (7:15,18:22)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 8
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT 
  ENDDO
ELSE
  DO IC = 1, 22
    SELECT CASE (IC)
    CASE (1:4,16)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 4
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (5,17)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 2
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:2) = (/0,15/)
    CASE (6)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 10
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:10) = (/0,1,2,8,9,10,15,16,17,18/)
    CASE (7:9,18:22)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 6 
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:6) = (/0,1,2,8,9,10/)
    CASE (10:15)
      YCONFIG(INST_ID_ATMS, IC)%NPARAM = 8
      YCONFIG(INST_ID_ATMS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT
  ENDDO
ENDIF

DO IC = 1, 6 
  YCONFIG(INST_ID_SAPHIR, IC)%NPARAM = 8
  YCONFIG(INST_ID_SAPHIR, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
ENDDO


DO IC = 1, 13
  SELECT CASE (IC)
  CASE (1:9)
    YCONFIG(INST_ID_GMI, IC)%NPARAM = 8
    YCONFIG(INST_ID_GMI, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
  case (10:13)
    YCONFIG(INST_ID_GMI, IC)%NPARAM = 8
    YCONFIG(INST_ID_GMI, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT
ENDDO

DO IC = 1, 15
    SELECT CASE (IC)
    CASE (1,10)
      YCONFIG(INST_ID_MWHS2, IC)%NPARAM = 4
      YCONFIG(INST_ID_MWHS2, IC)%NPREDCS(1:4) = (/0,8,9,10/)
    CASE (2:9,11:15)
      YCONFIG(INST_ID_MWHS2, IC)%NPARAM = 8
      YCONFIG(INST_ID_MWHS2, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
    END SELECT
ENDDO

! Switches by sensor:
! ------------------
LBC_HIRS     = .TRUE.    
LBC_MSU      = .TRUE.
LBC_SSU      = .TRUE.
LBC_IRAS     = .TRUE.
LBC_MWTS     = .TRUE.
LBC_MWHS     = .TRUE.
LBC_MWRI     = .TRUE.
LBC_MWTS2    = .TRUE.
LBC_AMSUA    = .TRUE.
LBC_AMSUB    = .TRUE.
LBC_MHS      = .TRUE.
LBC_SSMI     = .TRUE.
LBC_MVIRI = .TRUE.
LBC_GOESIM  = .TRUE.
LBC_SEVIRI      = .TRUE.
LBC_MSG_HR   = .TRUE.
LBC_MTSATIM = .TRUE.
LBC_VISSR    = .TRUE.
LBC_AIRS     = .TRUE.
LBC_IASI     = .TRUE.
LBC_CRIS     = .TRUE.
LBC_SSMIS    = .TRUE.
LBC_MTVZAGY  = .TRUE.
LBC_AMSRE    = .TRUE.
LBC_AMSR2    = .TRUE.
LBC_TMI      = .TRUE.
LBC_WINDSAT  = .TRUE.
LBC_ATMS     = .TRUE.
LBC_SAPHIR   = .TRUE.
LBC_GMI      = .TRUE.
LBC_AHI      = .TRUE.
LBC_RAD      = .TRUE.
LBC_MWHS2    = .TRUE.
LBC_ABI      = .TRUE.

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
LCOLDSTART_RAD = .FALSE. ! If this is true, then force cold-start

! Background error parameters by sensor:
! -------------------------------------
NBG_HIRS     = 5000    
NBG_MSU      = 5000
NBG_SSU      = 5000
NBG_IRAS     = 5000
NBG_MWTS     = 5000
NBG_MWHS     = 5000
NBG_MWRI     = 5000
NBG_MWTS2    = 5000
NBG_AMSUA    = 5000
NBG_AMSUB    = 5000
NBG_MHS      = 5000
NBG_SSMI     = 5000
NBG_MVIRI = 5000
NBG_GOESIM  = 5000
NBG_SEVIRI      = 5000
NBG_MSG_HR   = 5000
NBG_MTSATIM = 5000
NBG_VISSR    = 5000
NBG_AIRS     = 5000
NBG_IASI     = 5000
NBG_CRIS     = 5000
NBG_SSMIS    = 5000
NBG_AMSRE    = 5000
NBG_AMSR2    = 5000
NBG_TMI      = 5000
NBG_WINDSAT  = 5000
NBG_ATMS     = 5000
NBG_SAPHIR   = 5000
NBG_GMI      = 5000
NBG_AHI      = 5000
NBG_MWHS2    = 5000
NBG_MTVZAGY  = 5000
NBG_ABI      = 5000

! All parameters constant:
! -----------------------
LCONST = .FALSE.

! Incremental solution for VarBC parameters:
! -----------------------------------------
LINCR = .FALSE.

! Radiosonde vicinity masking:
! ---------------------------
LMASKRS = .FALSE.

! AIRS VISNIR cloud cover masking:
! -------------------------------
LCLD_AIRS = .FALSE.

! Cold start option:
! ------------------
IF(LECMWF)THEN
  NCSTART_RAD = JPSTART_MODE
ELSE
  ! Meteo France
  NCSTART_RAD = JPSTART_ZERO
ENDIF

WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC_RAD, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC_RAD')
READ(NULNAM,NAMVARBC_RAD)

IF (.NOT. LBC_HIRS    ) YCONFIG(INST_ID_HIRS    ,:)%NPARAM = 0
IF (.NOT. LBC_MSU     ) YCONFIG(INST_ID_MSU     ,:)%NPARAM = 0       
IF (.NOT. LBC_SSU     ) YCONFIG(INST_ID_SSU     ,:)%NPARAM = 0  
IF (.NOT. LBC_IRAS    ) YCONFIG(INST_ID_IRAS    ,:)%NPARAM = 0
IF (.NOT. LBC_MWTS    ) YCONFIG(INST_ID_MWTS    ,:)%NPARAM = 0
IF (.NOT. LBC_MWTS2   ) YCONFIG(INST_ID_MWTS2   ,:)%NPARAM = 0
IF (.NOT. LBC_MWHS    ) YCONFIG(INST_ID_MWHS    ,:)%NPARAM = 0
IF (.NOT. LBC_MWHS2   ) YCONFIG(INST_ID_MWHS2   ,:)%NPARAM = 0
IF (.NOT. LBC_MWRI    ) YCONFIG(INST_ID_MWRI    ,:)%NPARAM = 0
IF (.NOT. LBC_AMSUA   ) YCONFIG(INST_ID_AMSUA   ,:)%NPARAM = 0  
IF (.NOT. LBC_AMSUB   ) YCONFIG(INST_ID_AMSUB   ,:)%NPARAM = 0  
IF (.NOT. LBC_MHS     ) YCONFIG(INST_ID_MHS     ,:)%NPARAM = 0  
IF (.NOT. LBC_SSMI    ) YCONFIG(INST_ID_SSMI    ,:)%NPARAM = 0 
IF (.NOT. LBC_MVIRI) YCONFIG(INST_ID_MVIRI,:)%NPARAM = 0
IF (.NOT. LBC_GOESIM ) YCONFIG(INST_ID_GOESIM ,:)%NPARAM = 0
IF (.NOT. LBC_SEVIRI     ) YCONFIG(INST_ID_SEVIRI     ,:)%NPARAM = 0
IF (.NOT. LBC_MSG_HR  ) YCONFIG(MSENSOR_MSG_HR  ,:)%NPARAM = 0
IF (.NOT. LBC_MTSATIM) YCONFIG(INST_ID_MTSATIM,:)%NPARAM = 0
IF (.NOT. LBC_VISSR   ) YCONFIG(INST_ID_VISSR   ,:)%NPARAM = 0
IF (.NOT. LBC_AIRS    ) YCONFIG(INST_ID_AIRS    ,:)%NPARAM = 0  
IF (.NOT. LBC_IASI    ) YCONFIG(INST_ID_IASI    ,:)%NPARAM = 0  
IF (.NOT. LBC_CRIS    ) YCONFIG(INST_ID_CRIS    ,:)%NPARAM = 0  
IF (.NOT. LBC_SSMIS   ) YCONFIG(INST_ID_SSMIS   ,:)%NPARAM = 0 
IF (.NOT. LBC_MTVZAGY ) YCONFIG(INST_ID_MTVZAGY ,:)%NPARAM = 0 
IF (.NOT. LBC_AMSRE   ) YCONFIG(INST_ID_AMSRE   ,:)%NPARAM = 0 
IF (.NOT. LBC_AMSR2   ) YCONFIG(INST_ID_AMSR2   ,:)%NPARAM = 0 
IF (.NOT. LBC_TMI     ) YCONFIG(INST_ID_TMI     ,:)%NPARAM = 0
IF (.NOT. LBC_WINDSAT ) YCONFIG(INST_ID_WINDSAT ,:)%NPARAM = 0
IF (.NOT. LBC_ATMS )    YCONFIG(INST_ID_ATMS    ,:)%NPARAM = 0
IF (.NOT. LBC_SAPHIR )  YCONFIG(INST_ID_SAPHIR  ,:)%NPARAM = 0
IF (.NOT. LBC_GMI    )  YCONFIG(INST_ID_GMI     ,:)%NPARAM = 0
IF (.NOT. LBC_AHI     ) YCONFIG(INST_ID_AHI     ,:)%NPARAM = 0
IF (.NOT. LBC_ABI     ) YCONFIG(INST_ID_ABI     ,:)%NPARAM = 0

YCONFIG(INST_ID_HIRS    ,:)%NBGSTDV = NBG_HIRS    
YCONFIG(INST_ID_MSU     ,:)%NBGSTDV = NBG_MSU     
YCONFIG(INST_ID_SSU     ,:)%NBGSTDV = NBG_SSU     
YCONFIG(INST_ID_IRAS    ,:)%NBGSTDV = NBG_IRAS
YCONFIG(INST_ID_MWTS    ,:)%NBGSTDV = NBG_MWTS
YCONFIG(INST_ID_MWTS2   ,:)%NBGSTDV = NBG_MWTS2
YCONFIG(INST_ID_MWHS    ,:)%NBGSTDV = NBG_MWHS
YCONFIG(INST_ID_MWHS2   ,:)%NBGSTDV = NBG_MWHS2
YCONFIG(INST_ID_MWRI    ,:)%NBGSTDV = NBG_MWRI
YCONFIG(INST_ID_AMSUA   ,:)%NBGSTDV = NBG_AMSUA   
YCONFIG(INST_ID_AMSUB   ,:)%NBGSTDV = NBG_AMSUB   
YCONFIG(INST_ID_MHS     ,:)%NBGSTDV = NBG_MHS     
YCONFIG(INST_ID_SSMI    ,:)%NBGSTDV = NBG_SSMI    
YCONFIG(INST_ID_MVIRI,:)%NBGSTDV = NBG_MVIRI
YCONFIG(INST_ID_GOESIM ,:)%NBGSTDV = NBG_GOESIM 
YCONFIG(INST_ID_SEVIRI     ,:)%NBGSTDV = NBG_SEVIRI     
YCONFIG(MSENSOR_MSG_HR  ,:)%NBGSTDV = NBG_MSG_HR  
YCONFIG(INST_ID_MTSATIM,:)%NBGSTDV = NBG_MTSATIM
YCONFIG(INST_ID_VISSR   ,:)%NBGSTDV = NBG_VISSR   
YCONFIG(INST_ID_AIRS    ,:)%NBGSTDV = NBG_AIRS    
YCONFIG(INST_ID_IASI    ,:)%NBGSTDV = NBG_IASI    
YCONFIG(INST_ID_CRIS    ,:)%NBGSTDV = NBG_CRIS    
YCONFIG(INST_ID_SSMIS   ,:)%NBGSTDV = NBG_SSMIS   
YCONFIG(INST_ID_MTVZAGY ,:)%NBGSTDV = NBG_MTVZAGY   
YCONFIG(INST_ID_AMSRE   ,:)%NBGSTDV = NBG_AMSRE   
YCONFIG(INST_ID_AMSR2   ,:)%NBGSTDV = NBG_AMSR2   
YCONFIG(INST_ID_TMI     ,:)%NBGSTDV = NBG_TMI     
YCONFIG(INST_ID_WINDSAT ,:)%NBGSTDV = NBG_WINDSAT     
YCONFIG(INST_ID_ATMS    ,:)%NBGSTDV = NBG_ATMS   
YCONFIG(INST_ID_SAPHIR  ,:)%NBGSTDV = NBG_SAPHIR
YCONFIG(INST_ID_GMI     ,:)%NBGSTDV = NBG_GMI   
YCONFIG(INST_ID_AHI     ,:)%NBGSTDV = NBG_AHI
YCONFIG(INST_ID_ABI     ,:)%NBGSTDV = NBG_ABI

DO IS = 0, NINST-1
  DO IC = 1, JPMXTOCH
    YCONFIG(IS,IC)%LLCONST(:) = LCONST 
    YCONFIG(IS,IC)%LLINCR     = LINCR
    YCONFIG(IS,IC)%LLMASKRS   = LMASKRS   
    YCONFIG(IS,IC)%LLMASKCLD  = LCLD_AIRS
    YCONFIG(IS,IC)%NCSTART    = NCSTART_RAD
  ENDDO
ENDDO

! Override settings for individual channels/predictors:
! ----------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC_RAD, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC_RAD')
READ(NULNAM,NAMVARBC_RAD)

IF (LHOOK) CALL DR_HOOK('VarBC_rad:config',1,ZHOOK_HANDLE)

END SUBROUTINE CONFIG
!-----------------------------------------------------------------------

SUBROUTINE ENCODE_GROUPKEY (CDKEY, KBUFRID, KSENSOR, KCHANNL)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of radiance data

!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KBUFRID, KSENSOR, KCHANNL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VarBC_rad:encode_groupkey',0,ZHOOK_HANDLE)

WRITE(CDKEY,'(3(i0,x))') KBUFRID, KSENSOR, KCHANNL

IF (LHOOK) CALL DR_HOOK('VarBC_rad:encode_groupkey',1,ZHOOK_HANDLE)

END SUBROUTINE ENCODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE DECODE_GROUPKEY (CDKEY, KBUFRID, KSENSOR, KCHANNL)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of radiance data

!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(OUT) :: KBUFRID, KSENSOR, KCHANNL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VarBC_rad:decode_groupkey',0,ZHOOK_HANDLE)

READ(CDKEY,*) KBUFRID, KSENSOR, KCHANNL

IF (LHOOK) CALL DR_HOOK('VarBC_rad:decode_groupkey',1,ZHOOK_HANDLE)

END SUBROUTINE DECODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE GROUPDESCR (CDKEY, CDESCR)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of radiance data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(IN)  :: CDKEY
CHARACTER(LEN=*), INTENT(OUT) :: CDESCR

CHARACTER(LEN=80)  :: CLDESC
INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL, J, ILEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VarBC_rad:groupdescr',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR, ICHANNL)

! Fallback string

WRITE(CLDESC,'(a,4x,3(a,i0))') 'Tb', &
           & ' satid=', IBUFRID, ' sensor=', ISENSOR, ' channel=', ICHANNL

! Try to get string from SATGRP_TABLE

DO J = 1, NSATGRP
  IF (SATGRP_TABLE(J)%CODETYPE/=NGTHRB ) CYCLE  
  IF (SATGRP_TABLE(J)%BUFRID  /=IBUFRID) CYCLE  
  IF (SATGRP_TABLE(J)%SENSOR  /=ISENSOR) CYCLE 
  WRITE(CLDESC,'(a,4x,a,4x,a,i0)') 'Tb', &
           &  TRIM(SATGRP_TABLE(J)%SNAME), 'channel=', ICHANNL 
ENDDO

ILEN = LEN(CLDESC)
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase string length')

CDESCR(1:ILEN) = CLDESC

IF (LHOOK) CALL DR_HOOK('VarBC_rad:groupdescr',1,ZHOOK_HANDLE)

END SUBROUTINE GROUPDESCR
!-----------------------------------------------------------------------

SUBROUTINE FIND_GROUPS (CDKEYS, KNG)

!-----------------------------------------------------------------------
!   find_groups - Find data groups present in ODB requiring VarBC

!   Interface.
!   ----------
!   CALL find_groups (cdkeys, kng)

!       cdkeys(1:kng)    group descriptions

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEYS(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KNG

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
INTEGER(KIND=JPIM) :: IS, INS
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_groups)'

IF (LHOOK) CALL DR_HOOK('VarBC_rad:find_groups',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') MYNAME//': Looking for radiance data groups..'

! Find all satellite/sensor combinations in the present data 
! ----------------------------------------------------------
CALL FIND_SENSORS (INS)

! Return group descriptions for VarBC
! -----------------------------------
KNG = 0
IF (INS>0) THEN

  DO IS = 1, INS  ! Look at each sensor

    IBUFRID = YSENSORS(IS)%NBUFRID
    ISENSOR = YSENSORS(IS)%NSENSOR

    DO ICHANNL = 1, JPMXTOCH

      IF (YCONFIG(ISENSOR,ICHANNL)%NPARAM==0) CYCLE

!     This group requires bias correction; add it to the list of keys

      KNG = KNG + 1
      IF (KNG>SIZE(CDKEYS)) CALL ABOR1(MYNAME//': Insufficient allocation.')

      CALL ENCODE_GROUPKEY (CDKEYS(KNG), IBUFRID, ISENSOR, ICHANNL)

    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i3,a)') MYNAME//': ', KNG, ' radiance data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_rad:find_groups',1,ZHOOK_HANDLE)

END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, &
                   & LDCONST, KBGSTDV, LDMASKRS, LDINCR, PDFGDEP, LDMASKLD,&
                   & LDCVARBC, PDBIASCOR_CON, PDBIASERR_CON, PDALPHA_CON )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of radiance data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KNPARAM
INTEGER(KIND=JPIM), INTENT(OUT) :: KBGSTDV
LOGICAL           , INTENT(OUT) :: LDCONST(KNPARAM), LDMASKRS, LDINCR, LDMASKLD
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP
LOGICAL           , INTENT(OUT) :: LDCVARBC
REAL(KIND=JPRB)   , INTENT(OUT) :: PDBIASCOR_CON 
REAL(KIND=JPRB)   , INTENT(OUT) :: PDBIASERR_CON, PDALPHA_CON

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VarBC_rad:get_min',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR, ICHANNL)

IF (KNPARAM/=YCONFIG(ISENSOR,ICHANNL)%NPARAM) THEN
  WRITE(NULOUT,'(a)'   ) MYNAME//': Parameter mismatch!'
  WRITE(NULOUT,'(2a)'  ) ' groupkey=', CDKEY
  WRITE(NULOUT,'(a,i0)') ' nparam=', KNPARAM
  WRITE(NULOUT,'(a,i0)') ' yconfig(isensor,ichannl)%nparam=', YCONFIG(ISENSOR,ICHANNL)%NPARAM  
  CALL ABOR1(MYNAME//': Number of parameters does not match.')
ENDIF

LDCONST(:) = YCONFIG(ISENSOR,ICHANNL)%LLCONST(1:KNPARAM)
KBGSTDV    = YCONFIG(ISENSOR,ICHANNL)%NBGSTDV
LDINCR     = YCONFIG(ISENSOR,ICHANNL)%LLINCR
PDFGDEP    = YCONFIG(ISENSOR,ICHANNL)%DFGDEP
LDMASKRS   = YCONFIG(ISENSOR,ICHANNL)%LLMASKRS
LDMASKLD   = YCONFIG(ISENSOR,ICHANNL)%LLMASKCLD
LDCVARBC   = YCONFIG(ISENSOR,ICHANNL)%LCVARBC
PDBIASCOR_CON = YCONFIG(ISENSOR,ICHANNL)%BIASCOR_CON
PDBIASERR_CON = YCONFIG(ISENSOR,ICHANNL)%BIASERR_CON
PDALPHA_CON   =  YCONFIG(ISENSOR,ICHANNL)%ALPHA_CON

IF (LHOOK) CALL DR_HOOK('VarBC_rad:get_min',1,ZHOOK_HANDLE)

END SUBROUTINE GET_MIN
!-----------------------------------------------------------------------------

SUBROUTINE FIND_SENSORS (KNS)

INTEGER(KIND=JPIM), INTENT(OUT) :: KNS

! Finds all distinct bufrid/sensor combinations in ODB

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR
INTEGER(KIND=JPIM) :: IRET, INFO(1), IC, J
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_sensors)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBC_rad:find_sensors',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') &
 &   MYNAME//': Checking ODB for available bufrid/sensor combinations'

CALL GETDB('GETSATID', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  

! ROBSU(:,MDB_SATID_AT_SAT   ) contains bufrid
! ROBSU(:,MDBSSIA            ) contains sensor
! ROBSU(:,MDB_CODETYPE_AT_HDR) contains codetype

IC = 0
DO ISENSOR = 0, NINST-1 ! For each sensor, ..
  IBUFRID = -1
  DO J = 1, NROWS_ROBSU ! .. find all distinct bufrid's
    IF (ROBSU(J,MDBSSIA            )/=ISENSOR) CYCLE
    IF (ROBSU(J,MDB_CODETYPE_AT_HDR)/= NGTHRB) CYCLE
    IF (ROBSU(J,MDB_SATID_AT_SAT)   ==IBUFRID) CYCLE ! duplicate
    IBUFRID = ROBSU(J,MDB_SATID_AT_SAT)
    IC = IC + 1
    IF (IC>JPMXNS) &
      & CALL ABOR1(MYNAME//': Insufficient allocation - increase jpmxns')
    YSENSORS(IC)%NBUFRID = IBUFRID
    YSENSORS(IC)%NSENSOR = ISENSOR
    WRITE(NULOUT,'(2(a,i0))') MYNAME//': bufrid=', IBUFRID, ' sensor=', ISENSOR
  ENDDO
ENDDO
KNS = IC

CALL PUTDB('GETSATID', 0, IRET, INFO, 0)

IF (LHOOK) CALL DR_HOOK('VarBC_rad:find_sensors',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE FIND_SENSORS
!-----------------------------------------------------------------------------

SUBROUTINE GET_PREDICTORS ( CDKEY, KNPARAM, &
                          & KPREDCS, PPARAMS, LDRESET, KCSTART, PDFGDEP, PQCPARMS,&
                          & LDCVARBC, PDBIASCOR_CON, PDBIASERR_CON, PDALPHA_CON)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(OUT) :: KNPARAM, KCSTART
LOGICAL           , INTENT(OUT) :: LDRESET
INTEGER(KIND=JPIM), INTENT(OUT) :: KPREDCS(JPMXNPARAM)
REAL(KIND=JPRB)   , INTENT(OUT) :: PPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP
REAL(KIND=JPRB)   , INTENT(OUT) :: PQCPARMS(JPMXNQCPARMS)
LOGICAL           , INTENT(OUT) :: LDCVARBC
REAL(KIND=JPRB)   , INTENT(OUT) :: PDBIASCOR_CON
REAL(KIND=JPRB)   , INTENT(OUT) :: PDBIASERR_CON
REAL(KIND=JPRB)   , INTENT(OUT) :: PDALPHA_CON

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_predictors)'

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBC_rad:get_predictors',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR, ICHANNL)

IF ( (ISENSOR>=0 .AND. ISENSOR<=NINST-1) .AND. &
   & (ICHANNL>=1 .AND. ICHANNL<=JPMXTOCH) ) THEN

  KNPARAM = YCONFIG(ISENSOR,ICHANNL)%NPARAM
  IF (KNPARAM>0) THEN
    KPREDCS(1:KNPARAM) = YCONFIG(ISENSOR,ICHANNL)%NPREDCS(1:KNPARAM)
    PPARAMS(1:KNPARAM) = YCONFIG(ISENSOR,ICHANNL)%ZPARAMS(1:KNPARAM)
  ENDIF 
  KCSTART = YCONFIG(ISENSOR,ICHANNL)%NCSTART
  LDRESET = YCONFIG(ISENSOR,ICHANNL)%LRESET
  PDFGDEP = YCONFIG(ISENSOR,ICHANNL)%DFGDEP
  PQCPARMS(1:JPMXNQCPARMS)= YCONFIG(ISENSOR,ICHANNL)%QCPARMS(1:JPMXNQCPARMS)

  LDCVARBC      = YCONFIG(ISENSOR,ICHANNL)%LCVARBC
  PDBIASCOR_CON = YCONFIG(ISENSOR,ICHANNL)%BIASCOR_CON
  PDBIASERR_CON = YCONFIG(ISENSOR,ICHANNL)%BIASERR_CON
  PDALPHA_CON   = YCONFIG(ISENSOR,ICHANNL)%ALPHA_CON

ELSE

  WRITE(NULOUT,'(a)') MYNAME//': Invalid key '//CDKEY 
  KNPARAM = 0

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_rad:get_predictors',1,ZHOOK_HANDLE)

END SUBROUTINE GET_PREDICTORS
!-----------------------------------------------------------------------------

SUBROUTINE SET_VARBCIX (CDKEYS, KIX, KNG)

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: KNG
INTEGER(KIND=JPIM), INTENT(IN) :: KIX(KNG)
CHARACTER(LEN=*)  , INTENT(IN) :: CDKEYS(KNG)

INTEGER(KIND=JPIM) :: IRET, ILEN, JG, INFO(1), JOBS, ILEV, JLEV
INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBC_rad:set_varbcix',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') MYNAME//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_RAD',0,iret,info,0, -1, -1, -1, -1, -1, -1)  

ILEN = IRET
DO JG = 1, KNG

  CALL DECODE_GROUPKEY (CDKEYS(JG), IBUFRID, ISENSOR, ICHANNL)

  DO JOBS = 1, ILEN

    IF (ROBHDR(JOBS,MDB_SATID_AT_SAT) == IBUFRID .AND. &
      & ROBHDR(JOBS,MDBSSIA         ) == ISENSOR       ) THEN  

      DO JLEV = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
        ILEV = NINT(ROBODY(JLEV,MDBPPP))
        IF (ILEV==ICHANNL) THEN
          ROBODY(JLEV,MDB_VARBC_IX_AT_BODY) = KIX(JG)
        ENDIF
      ENDDO

    ENDIF

  ENDDO
  
ENDDO

CALL PUTDB('VARBC_RAD',0,iret,info,0)

IF (LHOOK) CALL DR_HOOK('VarBC_rad:set_varbcix',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_RAD
