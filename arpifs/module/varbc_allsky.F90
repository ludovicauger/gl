MODULE VARBC_ALLSKY
!-----------------------------------------------------------------------
!   VARBC_ALLSKY - Module for variational bias correction (allsky radiance data)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (allsky radiance data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   Qifeng Lu   2009/Mar/11 Add fy3a MWTS, MWHS and MWRI
!   10-Jun-2009    Alan Geer   Make allsky parameter estimation more responsive
!   23-Oct-2009    WB/AJG      Add TMI (& thickness) predictor to SSMIS chs
!   03-Mar-2011    Paul Poli   Specify quality control parameters, allsky-only coldstart
!   03-Jan-2012    Alan Geer   New all-sky obstype
!   01-May-2013    F. Baordo   Add SAPHIR
!   19-Nove-2014   C. Lupu     Updates to sensors and platform lists from rttov_consts
!   03-Jun-2014    Niels Bormann  ATMS all-sky
!   21-Nov-2014    H. Lawrence Add MWHS-2
!   14-Jul-2016    P. Weston   Use extra land specific preds for AMSU-A all sky
!-------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMLUN  , ONLY : NULOUT, NULNAM
USE YOMANCS , ONLY : RMDI 
USE YOMCOSJO, ONLY : JOT
USE YOMCOCTP, ONLY : NALLSKY, NSSMI
USE YOMSATS,  ONLY : SATGRP_TABLE, NSATGRP, MSENSOR_CHANCOUNT
USE RTTOV_CONST, ONLY : INST_ID_MSU, INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_SSMI, &
                   & INST_ID_MHS, INST_ID_SSMIS, INST_ID_AMSRE, INST_ID_TMI, &
                   & INST_ID_MWTS, INST_ID_MWHS, INST_ID_MWHS2, INST_ID_MWRI, &
                   & INST_ID_ATMS, INST_ID_SAPHIR, &
                   & INST_ID_WINDSAT, INST_ID_AMSR2, INST_ID_GMI, NINST
                  

USE VARBC_TABLE, ONLY: CSTART_MODE, JPMXNQCPARMS
USE VARBC_PRED, ONLY: JPMXNPARAM

USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_ALLSKY, LCOLDSTART_ALLSKY
PUBLIC VARBC_ALLSKY_CONFIG, VARBC_ALLSKY_GROUPS
PUBLIC VARBC_ALLSKY_VARBCIX, VARBC_ALLSKY_PRED
PUBLIC VARBC_ALLSKY_MIN, VARBC_ALLSKY_GROUPDESCR
PUBLIC LBC_SAPHIR

INTERFACE VARBC_ALLSKY_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_ALLSKY_CONFIG

INTERFACE VARBC_ALLSKY_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_ALLSKY_GROUPS

INTERFACE VARBC_ALLSKY_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_ALLSKY_GROUPDESCR

INTERFACE VARBC_ALLSKY_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_ALLSKY_PRED

INTERFACE VARBC_ALLSKY_VARBCIX
  MODULE PROCEDURE SET_VARBCIX
END INTERFACE VARBC_ALLSKY_VARBCIX

INTERFACE VARBC_ALLSKY_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_ALLSKY_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_ALLSKY'

! Table for available satellite/sensor combinations 
! -------------------------------------------------
TYPE TYPE_SENSORS
  INTEGER(KIND=JPIM) :: NBUFRID 
  INTEGER(KIND=JPIM) :: NSENSOR 
END TYPE TYPE_SENSORS

INTEGER(KIND=JPIM), PARAMETER :: JPMXNS = 1000   ! max number of sat/sensor combinations
TYPE(TYPE_SENSORS) :: YSENSORS(1:JPMXNS)

INTEGER(KIND=JPIM), PARAMETER :: JPMXCH_VARBC_ALLSKY = 24

! Table for settings by sensor/channel
! ------------------------------------
TYPE TYPE_CONFIG
  INTEGER(KIND=JPIM) :: NPARAM            ! number of parameters
  INTEGER(KIND=JPIM) :: NPREDCS(JPMXNPARAM)   ! list of predictors
  LOGICAL            :: LLCONST(JPMXNPARAM)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: ZPARAMS(JPMXNPARAM)   ! a priori parameter values
  REAL(KIND=JPRB)    :: DFGDEP            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: QCPARMS(JPMXNQCPARMS)  ! quality control parameters
  INTEGER(KIND=JPIM) :: NCSTART           ! cold start option
  INTEGER(KIND=JPIM) :: NBGSTDV           ! eqv #obs for background constraint
  LOGICAL            :: LRESET            ! flag to reset parameters
  LOGICAL            :: LLMASKRS          ! flag for radiosonde masking
END TYPE TYPE_CONFIG

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(TYPE_CONFIG)  :: YCONFIG(0:NINST-1,1:JPMXCH_VARBC_ALLSKY)
LOGICAL            :: LBC_ALLSKY, LCOLDSTART_ALLSKY
LOGICAL            :: LBC_MSU,  LBC_AMSUA, LBC_AMSUB, LBC_SSMI,  &
                    & LBC_MWTS, LBC_MWHS,  LBC_MWHS2, LBC_MWRI, LBC_ATMS, &
                    & LBC_MHS,  LBC_SSMIS, LBC_AMSRE, LBC_TMI,   &
                    & LBC_WINDSAT, LBC_AMSR2, LBC_GMI, LBC_SAPHIR
INTEGER(KIND=JPIM) :: NBG_MSU,  NBG_AMSUA, NBG_AMSUB, NBG_SSMI,  & 
                    & NBG_MWTS, NBG_MWHS,  NBG_MWHS2, NBG_MWRI, NBG_ATMS, &
                    & NBG_MHS,  NBG_SSMIS, NBG_AMSRE, NBG_TMI,   &
                    & NBG_WINDSAT, NBG_AMSR2, NBG_GMI, NBG_SAPHIR
LOGICAL            :: LCONST             ! Keep all VarBC parameters fixed
LOGICAL            :: LMASKRS            ! Radiosonde vicinity masking
INTEGER(KIND=JPIM) :: NCSTART_ALLSKY     ! Global cold start configuration

NAMELIST /NAMVARBC_ALLSKY/ YCONFIG, &
                      & LBC_ALLSKY, &
                      & LCOLDSTART_ALLSKY, &
                      & LBC_MSU,  LBC_AMSUA, LBC_AMSUB, LBC_SSMI,  &
                      & LBC_MWTS, LBC_MWHS,  LBC_MWHS2, LBC_MWRI, LBC_ATMS, &
                      & LBC_MHS,  LBC_SSMIS, LBC_AMSRE, LBC_TMI,   & 
                      & LBC_WINDSAT, LBC_AMSR2, LBC_GMI, LBC_SAPHIR, &
                      & NBG_MSU,  NBG_AMSUA, NBG_AMSUB, NBG_SSMI,  & 
                      & NBG_MHS,  NBG_SSMIS, NBG_AMSRE, NBG_TMI,   & 
                      & NBG_WINDSAT, NBG_AMSR2, NBG_MWHS2, NBG_ATMS, & 
                      & NBG_GMI, NBG_SAPHIR, LCONST, LMASKRS, NCSTART_ALLSKY 
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE CONFIG

!-----------------------------------------------------------------------
!   config - Configure allsky radiance VarBC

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

INTEGER(KIND=JPIM) :: IS, IC
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (config)'

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:config',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') MYNAME//': Configuring allsky radiance VarBC'

IF(JPMXCH_VARBC_ALLSKY < MSENSOR_CHANCOUNT(INST_ID_SSMIS)) &
 &  CALL ABOR1(MYNAME//': Increase jpmxch_varbc_allsky to MSENSOR_CHANCOUNT(INST_ID_SSMIS)')

! default settings:
! ----------------
DO IS = 0, NINST-1
  DO IC = 1, JPMXCH_VARBC_ALLSKY
    YCONFIG(IS,IC)%NPARAM     = 0  
    YCONFIG(IS,IC)%NPREDCS(:) = 0
    YCONFIG(IS,IC)%ZPARAMS(:) = RMDI
    YCONFIG(IS,IC)%LLCONST(:) = .FALSE.
    YCONFIG(IS,IC)%DFGDEP     = 50.0_JPRB
    YCONFIG(IS,IC)%QCPARMS    = (/999.0_JPRB,30.0_JPRB/)  ! quality control parameters
    YCONFIG(IS,IC)%NBGSTDV    = 0
    YCONFIG(IS,IC)%LLMASKRS   = .FALSE. 
  ENDDO
ENDDO

DO IC = 1, 4
  YCONFIG(INST_ID_MSU, IC)%NPARAM = 8
  YCONFIG(INST_ID_MSU, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
ENDDO

DO IC = 1, 15
  SELECT CASE (IC)
  CASE (1:3)
    YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 7
    YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:7) = (/0,3,4,7,8,9,10/)
  CASE (4)
    YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 11
    YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:11) = (/0,3,4,7,8,9,10,15,16,17,18/)
  CASE (5)
    YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 12
    YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:12) = (/0,1,2,5,6,8,9,10,15,16,17,18/)
  CASE (6:14)
    YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 8
    YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  CASE (15)
    YCONFIG(INST_ID_AMSUA, IC)%NPARAM = 7
    YCONFIG(INST_ID_AMSUA, IC)%NPREDCS(1:7) = (/0,3,4,7,8,9,10/)
  END SELECT 
ENDDO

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

DO IC = 1, 5
  SELECT CASE (IC)
  CASE (1:2)
    YCONFIG(INST_ID_AMSUB, IC)%NPARAM = 8
    YCONFIG(INST_ID_AMSUB, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
  CASE (3:5)
    YCONFIG(INST_ID_AMSUB, IC)%NPARAM = 8
    YCONFIG(INST_ID_AMSUB, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT 
ENDDO

DO IC = 1, 5
  SELECT CASE (IC)
  CASE (1:2)
    YCONFIG(INST_ID_MHS, IC)%NPARAM = 8
    YCONFIG(INST_ID_MHS, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
  CASE (3:5)
    YCONFIG(INST_ID_MHS, IC)%NPARAM = 8
    YCONFIG(INST_ID_MHS, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT 
ENDDO

DO IC = 1, 15
  SELECT CASE (IC)
  
  ! window channels like mhs
  CASE (1, 10)
    YCONFIG(INST_ID_MWHS2, IC)%NPARAM = 8
    YCONFIG(INST_ID_MWHS2, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
!  ! if window channels like ATMS
!  case (1)
!    yconfig(INST_ID_MWHS2, ic)%nparam = 4
!    yconfig(INST_ID_MWHS2, ic)%npredcs(1:4) = (/0,8,9,10/)

!  case (10)
!    yconfig(INST_ID_MWHS2, ic)%nparam = 8
!    yconfig(INST_ID_MWHS2, ic)%npredcs(1:8) = (/0,8,9,10,15,16,17,18/)
  CASE (2:7)
    ! new 118 GHz channels like AMSU-A 5 - 14 and mhs 3 - 5
    YCONFIG(INST_ID_MWHS2, IC)%NPARAM = 8
    YCONFIG(INST_ID_MWHS2, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/) 
  CASE (8:9)
    ! new 118 GHz channels like AMSU-A 5 - 14 and mhs 3 - 5
    YCONFIG(INST_ID_MWHS2, IC)%NPARAM = 9
    YCONFIG(INST_ID_MWHS2, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,11/) 
  CASE (11:15)
    ! 183 GHz varbc predictors same as mhs 3 - 5 and atms 18 - 22
    YCONFIG(INST_ID_MWHS2, IC)%NPARAM = 8
    YCONFIG(INST_ID_MWHS2, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
  END SELECT 
ENDDO

DO IC = 1, 7
  YCONFIG(INST_ID_SSMI, IC)%NPARAM = 7
  YCONFIG(INST_ID_SSMI, IC)%NPREDCS(1:7) = (/0,3,4,7,8,9,10/)
ENDDO

DO IC = 1, 24
  SELECT CASE (IC)
  CASE (1,3:11,19:24)
    YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 10
    YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:10) = (/0,1,2,5,6,8,9,10,11,14/)
  CASE (2)
    YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 6
    YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:6) = (/0,1,8,9,10,14/)
  CASE (12:18)
    YCONFIG(INST_ID_SSMIS, IC)%NPARAM = 8
    YCONFIG(INST_ID_SSMIS, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
  END SELECT 
ENDDO

DO IC = 1, 12
  YCONFIG(INST_ID_AMSRE, IC)%NPARAM = 8
  YCONFIG(INST_ID_AMSRE, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
ENDDO

DO IC = 1, 14
  YCONFIG(INST_ID_AMSR2, IC)%NPARAM = 8
  YCONFIG(INST_ID_AMSR2, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
ENDDO

DO IC = 1, 9
  YCONFIG(INST_ID_TMI, IC)%NPARAM = 9
  YCONFIG(INST_ID_TMI, IC)%NPREDCS(1:9) = (/0,3,4,7,8,9,10,11,14/) 
ENDDO

DO IC = 1, 13
  SELECT CASE (IC)
  CASE (1:9)
    YCONFIG(INST_ID_GMI, IC)%NPARAM = 8
    YCONFIG(INST_ID_GMI, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
  CASE (10:13)
    YCONFIG(INST_ID_GMI, IC)%NPARAM = 9
    YCONFIG(INST_ID_GMI, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,11/)
  END SELECT 
ENDDO


DO IC = 1, 4
  YCONFIG(INST_ID_MWTS, IC)%NPARAM = 9
  YCONFIG(INST_ID_MWTS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
ENDDO

DO IC = 1, 5
  SELECT CASE (IC)
  CASE (1:2)
    YCONFIG(INST_ID_MWHS, IC)%NPARAM = 5
    YCONFIG(INST_ID_MWHS, IC)%NPREDCS(1:5) = (/0,8,9,10,12/)
  CASE (3:5)
    YCONFIG(INST_ID_MWHS, IC)%NPARAM = 9
    YCONFIG(INST_ID_MWHS, IC)%NPREDCS(1:9) = (/0,1,2,5,6,8,9,10,12/)
  END SELECT
ENDDO

DO IC = 1, 10
  YCONFIG(INST_ID_MWRI, IC)%NPARAM = 8
  YCONFIG(INST_ID_MWRI, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/)
ENDDO

DO IC = 1, 16
  SELECT CASE (IC)
  CASE (5,6,9,10,15,16)
    YCONFIG(INST_ID_WINDSAT, IC)%NPARAM = 1
    YCONFIG(INST_ID_WINDSAT, IC)%NPREDCS(1) = 0
  CASE (1:4,7,8,11:14)
    YCONFIG(INST_ID_WINDSAT, IC)%NPARAM = 8
    YCONFIG(INST_ID_WINDSAT, IC)%NPREDCS(1:8) = (/0,3,4,7,8,9,10,11/) 
  END SELECT 
ENDDO

DO IC = 1, 6
  YCONFIG(INST_ID_SAPHIR, IC)%NPARAM = 8
  YCONFIG(INST_ID_SAPHIR, IC)%NPREDCS(1:8) = (/0,1,2,5,6,8,9,10/)
ENDDO

! Switches by sensor:
! ------------------
LBC_MSU      = .TRUE.
LBC_AMSUA    = .TRUE.
LBC_ATMS     = .TRUE.
LBC_AMSUB    = .TRUE.
LBC_MHS      = .TRUE.
LBC_SSMI     = .TRUE.
LBC_SSMIS    = .TRUE.
LBC_AMSRE    = .TRUE.
LBC_AMSR2    = .TRUE.
LBC_TMI      = .TRUE.
LBC_GMI      = .TRUE.
LBC_MWTS     = .TRUE.
LBC_MWHS     = .TRUE.
LBC_MWHS2    = .TRUE.
LBC_MWRI     = .TRUE.
LBC_WINDSAT  = .TRUE.
LBC_SAPHIR   = .TRUE.

! Background error parameters by sensor:
! -------------------------------------
NBG_MSU      = 5000
NBG_AMSUA    = 5000
NBG_ATMS     = 5000
NBG_AMSUB    = 5000
NBG_MHS      = 5000
NBG_MWTS     = 2000
NBG_MWHS     = 2000
NBG_MWHS2    = 2000
NBG_MWRI     = 2000
NBG_SSMI     = 2000 
NBG_SSMIS    = 2000 
NBG_AMSRE    = 2000 
NBG_AMSR2    = 2000 
NBG_TMI      = 2000 
NBG_GMI      = 2000
NBG_WINDSAT  = 2000
nbg_SAPHIR   = 5000
! Panic button:
! ------------
LBC_ALLSKY = .TRUE. ! If this is false then no bias correction

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
LCOLDSTART_ALLSKY = .FALSE. ! If this is true, then force cold-start

! All parameters constant:
! -----------------------
LCONST = .FALSE.

! Radiosonde vicinity masking:
! ---------------------------
LMASKRS = .FALSE.

! Cold start option:
! ------------------
NCSTART_ALLSKY = CSTART_MODE

WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC_ALLSKY, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC_ALLSKY')
READ(NULNAM,NAMVARBC_ALLSKY)

IF (.NOT. (LBC_ALLSKY .AND. LBC_MSU  )) YCONFIG(INST_ID_MSU  ,:)%NPARAM = 0       
IF (.NOT. (LBC_ALLSKY .AND. LBC_AMSUA)) YCONFIG(INST_ID_AMSUA,:)%NPARAM = 0  
IF (.NOT. (LBC_ALLSKY .AND. LBC_ATMS))  YCONFIG(INST_ID_ATMS,:)%NPARAM = 0  
IF (.NOT. (LBC_ALLSKY .AND. LBC_AMSUB)) YCONFIG(INST_ID_AMSUB,:)%NPARAM = 0  
IF (.NOT. (LBC_ALLSKY .AND. LBC_MHS  )) YCONFIG(INST_ID_MHS  ,:)%NPARAM = 0  
IF (.NOT. (LBC_ALLSKY .AND. LBC_SSMI )) YCONFIG(INST_ID_SSMI ,:)%NPARAM = 0 
IF (.NOT. (LBC_ALLSKY .AND. LBC_SSMIS)) YCONFIG(INST_ID_SSMIS,:)%NPARAM = 0 
IF (.NOT. (LBC_ALLSKY .AND. LBC_AMSRE)) YCONFIG(INST_ID_AMSRE,:)%NPARAM = 0 
IF (.NOT. (LBC_ALLSKY .AND. LBC_AMSR2)) YCONFIG(INST_ID_AMSR2,:)%NPARAM = 0 
IF (.NOT. (LBC_ALLSKY .AND. LBC_TMI  )) YCONFIG(INST_ID_TMI  ,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_GMI  )) YCONFIG(INST_ID_GMI  ,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_MWTS )) YCONFIG(INST_ID_MWTS ,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_MWHS )) YCONFIG(INST_ID_MWHS ,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_MWHS2)) YCONFIG(INST_ID_MWHS2,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_MWRI )) YCONFIG(INST_ID_MWRI ,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_WINDSAT  )) YCONFIG(INST_ID_WINDSAT  ,:)%NPARAM = 0
IF (.NOT. (LBC_ALLSKY .AND. LBC_SAPHIR  )) YCONFIG(INST_ID_SAPHIR  ,:)%NPARAM = 0

YCONFIG(INST_ID_MSU  ,:)%NBGSTDV = NBG_MSU     
YCONFIG(INST_ID_AMSUA,:)%NBGSTDV = NBG_AMSUA   
YCONFIG(INST_ID_ATMS ,:)%NBGSTDV = NBG_ATMS   
YCONFIG(INST_ID_AMSUB,:)%NBGSTDV = NBG_AMSUB   
YCONFIG(INST_ID_MHS  ,:)%NBGSTDV = NBG_MHS     
YCONFIG(INST_ID_SSMI ,:)%NBGSTDV = NBG_SSMI    
YCONFIG(INST_ID_SSMIS,:)%NBGSTDV = NBG_SSMIS   
YCONFIG(INST_ID_AMSRE,:)%NBGSTDV = NBG_AMSRE   
YCONFIG(INST_ID_AMSR2,:)%NBGSTDV = NBG_AMSR2   
YCONFIG(INST_ID_TMI  ,:)%NBGSTDV = NBG_TMI 
YCONFIG(INST_ID_GMI  ,:)%NBGSTDV = NBG_GMI     
YCONFIG(INST_ID_MWTS ,:)%NBGSTDV = NBG_MWTS
YCONFIG(INST_ID_MWHS ,:)%NBGSTDV = NBG_MWHS
YCONFIG(INST_ID_MWHS2,:)%NBGSTDV = NBG_MWHS2
YCONFIG(INST_ID_MWRI ,:)%NBGSTDV = NBG_MWRI
YCONFIG(INST_ID_WINDSAT  ,:)%NBGSTDV = NBG_WINDSAT  
YCONFIG(INST_ID_SAPHIR  ,:)%NBGSTDV = NBG_SAPHIR 

DO IS = 0, NINST-1
  DO IC = 1, JPMXCH_VARBC_ALLSKY
    YCONFIG(IS,IC)%LLCONST(:) = LCONST
    YCONFIG(IS,IC)%LLMASKRS   = LMASKRS  
    YCONFIG(IS,IC)%NCSTART    = NCSTART_ALLSKY
  ENDDO
ENDDO

! Override settings for individual channels/predictors:
! ----------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC_ALLSKY, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC_ALLSKY')
READ(NULNAM,NAMVARBC_ALLSKY)

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:config',1,ZHOOK_HANDLE)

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

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:encode_groupkey',0,ZHOOK_HANDLE)

WRITE(CDKEY,'(3(i0,x))') KBUFRID, KSENSOR, KCHANNL

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:encode_groupkey',1,ZHOOK_HANDLE)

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

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:decode_groupkey',0,ZHOOK_HANDLE)

READ(CDKEY,*) KBUFRID, KSENSOR, KCHANNL

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:decode_groupkey',1,ZHOOK_HANDLE)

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

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:groupdescr',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR, ICHANNL)

! Fallback string

WRITE(CLDESC,'(a,4x,3(a,i0))') 'allsky radiance', &
          & ' satid=', IBUFRID, ' sensor=', ISENSOR, ' channel=', ICHANNL

! Try to get string from SATGRP_TABLE

DO J = 1, NSATGRP
  IF (SATGRP_TABLE(J)%CODETYPE/=NSSMI ) CYCLE  
  IF (SATGRP_TABLE(J)%BUFRID  /=IBUFRID) CYCLE  
  IF (SATGRP_TABLE(J)%SENSOR  /=ISENSOR) CYCLE 
  WRITE(CLDESC,'(a,4x,a,4x,a,i0)') 'allsky radiance', &
          &  TRIM(JOT(NALLSKY)%JOST(J)%SNAME), 'channel=', ICHANNL 
ENDDO

ILEN = LEN(CLDESC)
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase string length')

CDESCR(1:ILEN) = CLDESC

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:groupdescr',1,ZHOOK_HANDLE)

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

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:find_groups',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') MYNAME//': Looking for allsky radiance data groups..'

! Find all satellite/sensor combinations in the present data 
! ----------------------------------------------------------
CALL FIND_SENSORS (INS)

! Return group descriptions for VarBC
! -----------------------------------
KNG = 0
IF (LBC_ALLSKY .AND. INS>0) THEN

  DO IS = 1, INS  ! Look at each sensor

    IBUFRID = YSENSORS(IS)%NBUFRID
    ISENSOR = YSENSORS(IS)%NSENSOR

    DO ICHANNL = 1, JPMXCH_VARBC_ALLSKY

      IF (YCONFIG(ISENSOR,ICHANNL)%NPARAM==0) CYCLE

!     This group requires bias correction; add it to the list of keys

      KNG = KNG + 1
      IF (KNG>SIZE(CDKEYS)) CALL ABOR1(MYNAME//': Insufficient allocation.')

      CALL ENCODE_GROUPKEY (CDKEYS(KNG), IBUFRID, ISENSOR, ICHANNL)

    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i3,a)') MYNAME//': ', KNG, ' allsky radiance data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:find_groups',1,ZHOOK_HANDLE)

END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, &
                   & LDCONST, KBGSTDV, LDMASKRS, PDFGDEP )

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
LOGICAL           , INTENT(OUT) :: LDCONST(KNPARAM), LDMASKRS
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:get_min',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR, ICHANNL)

IF(ISENSOR == -1 .OR. ICHANNL == -1 )THEN
  IF (LHOOK) CALL DR_HOOK('VarBC_allsky:get_min',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (KNPARAM/=YCONFIG(ISENSOR,ICHANNL)%NPARAM) THEN
  WRITE(NULOUT,'(a)'   ) MYNAME//': Parameter mismatch!'
  WRITE(NULOUT,'(2a)'  ) ' groupkey=', CDKEY
  WRITE(NULOUT,'(a,i0)') ' nparam=', KNPARAM
  WRITE(NULOUT,'(a,i0)') ' yconfig(isensor,ichannl)%nparam=', YCONFIG(ISENSOR,ICHANNL)%NPARAM  
  CALL ABOR1(MYNAME//': Number of parameters does not match.')
ENDIF

LDCONST(:) = YCONFIG(ISENSOR,ICHANNL)%LLCONST(1:KNPARAM)
KBGSTDV    = YCONFIG(ISENSOR,ICHANNL)%NBGSTDV
PDFGDEP    = YCONFIG(ISENSOR,ICHANNL)%DFGDEP
LDMASKRS   = YCONFIG(ISENSOR,ICHANNL)%LLMASKRS

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:get_min',1,ZHOOK_HANDLE)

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

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:find_sensors',0,ZHOOK_HANDLE)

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
    IF (ROBSU(J,MDB_CODETYPE_AT_HDR)/= NSSMI ) CYCLE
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

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:find_sensors',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE FIND_SENSORS
!-----------------------------------------------------------------------------

SUBROUTINE GET_PREDICTORS ( CDKEY, KNPARAM, &
                          & KPREDCS, PPARAMS, LDRESET, KCSTART, PDFGDEP, PQCPARMS)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(OUT) :: KNPARAM, KCSTART
LOGICAL           , INTENT(OUT) :: LDRESET
INTEGER(KIND=JPIM), INTENT(OUT) :: KPREDCS(JPMXNPARAM)
REAL(KIND=JPRB)   , INTENT(OUT) :: PPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP
REAL(KIND=JPRB)   , INTENT(OUT) :: PQCPARMS(JPMXNQCPARMS)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_predictors)'

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:get_predictors',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR, ICHANNL)

IF ( (ISENSOR>=0 .AND. ISENSOR<=NINST-1) .AND. &
   & (ICHANNL>=1 .AND. ICHANNL<=JPMXCH_VARBC_ALLSKY) ) THEN

  KNPARAM = YCONFIG(ISENSOR,ICHANNL)%NPARAM
  IF (KNPARAM>0) THEN
    KPREDCS(1:KNPARAM) = YCONFIG(ISENSOR,ICHANNL)%NPREDCS(1:KNPARAM)
    PPARAMS(1:KNPARAM) = YCONFIG(ISENSOR,ICHANNL)%ZPARAMS(1:KNPARAM)
  ENDIF 
  KCSTART = YCONFIG(ISENSOR,ICHANNL)%NCSTART
  LDRESET = YCONFIG(ISENSOR,ICHANNL)%LRESET
  PDFGDEP = YCONFIG(ISENSOR,ICHANNL)%DFGDEP
  PQCPARMS(1:JPMXNQCPARMS)= YCONFIG(ISENSOR,ICHANNL)%QCPARMS(1:JPMXNQCPARMS)

ELSE

  WRITE(NULOUT,'(a)') MYNAME//': Invalid key '//CDKEY 
  KNPARAM = 0

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:get_predictors',1,ZHOOK_HANDLE)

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

INTEGER(KIND=JPIM), INTENT(IN) :: KIX(KNG), KNG
CHARACTER(LEN=*)  , INTENT(IN) :: CDKEYS(KNG)

INTEGER(KIND=JPIM) :: IRET, ILEN, JG, INFO(1), JOBS, ILEV, JLEV
INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, ICHANNL
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:set_varbcix',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') MYNAME//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_ALLSKY',0,iret,info,0, -1, -1, -1, -1, -1, -1)  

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

CALL PUTDB('VARBC_ALLSKY',0,iret,info,0)

IF (LHOOK) CALL DR_HOOK('VarBC_allsky:set_varbcix',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_ALLSKY
