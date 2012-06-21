SUBROUTINE FGCHK(KOBS,KBODY,KGRP)

!**** SUBROUTINE FGCHK - FIRST GUESS CHECK FOR FOLLOWING VARIABLES:
!                        Z/PS/DZ/T/Q/RH/RH2M

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        FIRST GUESS CHECK FOR Z/T/Q/RH/TD/T2M/TD2M/RH2M/APD/

!**   INTERFACE
!     ---------

!     ***CALL*FGCHK(KOBS,KBODY)
!     WHERE KOBS  = CURRENT REP. POINTER
!           KBODY = CURRENT LEV POINTER

!        FGCHK IS CALLED BY SUBROUTINE FIRST

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!        ABOR1   - ABORT
!        NFLGDSE - SET DATUM FLAG

!**   MODIFICATIONS
!     -------------
!     H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     98-05-15 E. Andersson - Changed BgQC limits (in namelist)
!     J.N. Thepaut 26 august 98 : use geographical coordinate for diagnostics.
!     98-12-04 E. Andersson - BgQC for TCWV and TCO3
!     99-04-25 R. Munro - Altered BqQC for Geo radiances
!     01-11-29 A. Dethof - Set fg-err for ozone layers to 20% of fg-value. This is 
!                          a rough first-guess check until the background errors for
!                          ozone layers are calculated properly
!     02-07-03 A. Dethof - Set fg-err for PWC layers to 50% of fg-value. This is a
!                          preliminary value in preparation for ENVISAT data. 
!     12-11-03 S. Healy    set the fg-error to ob error for GPSRO 
!     23-12-04 N. Bormann  Introduce limb radiances; fg-err set to 2.5*obs-err 
!     16-03-06 G. Desroziers: Specify constant sigmabs for only not yet assimilated channels
!     R. El Khatib & NEC 01-Aug-2006 Optimization (initialize a saved ZFGERR
!       only at first call)
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCOCTP , ONLY :     NGTHRB    ,NSTRO3
USE YOMCT0B  , ONLY : LECMWF
USE YOMANCS  , ONLY : RMDI     ,NMDI     ,RDEGREES
USE YOMALIM  , ONLY : NFLLIM
USE YOMVNMB  , ONLY : NVNUMB
USE YOMSCC   , ONLY : LSCDPR
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMCOSJO , ONLY : RBGQC    ,RBGQC_RAD1C,NVAR_T,NVAR_Z    ,&
 & NVAR_PS  ,NVAR_DZ  ,NVAR_Q   ,NVAR_H   ,&
 & NVAR_RAD ,NVAR_PWC ,NVAR_TO3, NVAR_APD ,NVAR_RO ,NVAR_LRA ,&  
 & NVAR_RFL
USE YOMDB
USE YOMDIMO  , ONLY : NMXTCH
USE YOMTVRAD , ONLY : MXSENSOR,MSENSOR_HIRS,MSENSOR_AMSUA,MSENSOR_AMSUB, &
                    & MSENSOR_SSMI,MSENSOR_MSG_HR,MSENSOR_METEOSAT,MSENSOR_AIRS, &
                    & SATGRP_TABLE
USE YOMVAR   , ONLY : LVARBC
USE YOMVARBC , ONLY : LCOLDSTART,NCS_CONFIG   ,AOMF    ,ZBIN     , &
                    & MPREDXHST ,YVARBC

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRP 
#include "fcobs.h"

INTEGER(KIND=JPIM) :: ICDTYP,ICMVNM,IFLAG,&
 & IOBTYP,IVAR,IVCO,ISENSOR,ICHAN, ICH, ICHRT, IX 
INTEGER(KIND=JPIM) :: JFLAG

REAL(KIND=JPRB) :: Z, ZDEP, ZFAC, ZFG, ZFGE, ZFOE, ZLEFT, ZOBLAT,&
 & ZOBLON, ZPPP, ZRHSIDE, ZRIGHT 

REAL(KIND=JPRB),ALLOCATABLE,SAVE :: ZFGERR(:,:)
LOGICAL :: LLFGERR_EMPTY=.TRUE.

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "nflgdse.intfb.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

IF (LHOOK) CALL DR_HOOK('FGCHK',0,ZHOOK_HANDLE)
ICDTYP = ROBHDR(KOBS,MDB_CODETYPE_AT_HDR)

!* Definition du sigma B dans l espace des obs pour le QC
IF(ICDTYP == NGTHRB .AND..NOT.LECMWF) THEN
IF(LLFGERR_EMPTY)THEN
  ALLOCATE(ZFGERR(0:MXSENSOR,NMXTCH))
  LLFGERR_EMPTY = .FALSE.
ENDIF
!* We only specify constant sigmabs for a subset of (generally not yet assimilated) channels
  ZFGERR(MSENSOR_HIRS, 1: 3)=(/0.239_JPRB,0.1498_JPRB,0.1265_JPRB/)
  ZFGERR(MSENSOR_HIRS, 8:10)=(/2.448_JPRB,1.4259_JPRB,2.1223_JPRB/)
  ZFGERR(MSENSOR_HIRS, 13)=1.3064_JPRB
  ZFGERR(MSENSOR_HIRS,16:19)=(/0.1_JPRB,0.1_JPRB,0.1_JPRB,0.1_JPRB/)
  ZFGERR(MSENSOR_AMSUA, 1: 4)=(/4.09_JPRB,3.00_JPRB,2.34_JPRB,0.97_JPRB/)
  ZFGERR(MSENSOR_AMSUA,14:15)=(/0.6079_JPRB,4.738_JPRB /)
  ZFGERR(MSENSOR_AMSUB,1:2)=(/4.28_JPRB,3.97_JPRB/)
  ZFGERR(MSENSOR_SSMI,1:7)=RMDI
  ZFGERR(MSENSOR_AIRS,1:28)       =1.0_JPRB
  ZFGERR(MSENSOR_AIRS,29:168)     =0.9_JPRB
  ZFGERR(MSENSOR_AIRS,169:256)    =0.42_JPRB
  ZFGERR(MSENSOR_AIRS,257:1500)   =1.0_JPRB
  ZFGERR(MSENSOR_AIRS,1501:1852)  =1.2_JPRB
  ZFGERR(MSENSOR_AIRS,1853:NMXTCH)=0.9_JPRB
  ZFGERR(MSENSOR_METEOSAT,1:2)=(/2.0_JPRB,1.0_JPRB /)
  ZFGERR(MSENSOR_MSG_HR,1:8)=(/0.25_JPRB,1.05_JPRB,1.05_JPRB,0.25_JPRB, &
                         &     0.25_JPRB,0.25_JPRB,0.25_JPRB,0.25_JPRB /)
ENDIF

!*          1.1   DATUM POINTER

!*          1.2   FOR EXTENDED CMA

!*          1.3   FOR COMPRESSED CMA

!*
!     ------------------------------------------------------------------

!        2.       FIND OUT OBSERVATION
!                 --------------------
!*
!           2.1   WHICH VARIABLE

2 CONTINUE
ICMVNM = ROBODY(KBODY,MDBVNM)
!*
!           2.2   COLLECT REPORT/VARIABLE INFORMATION

!              2.2.1   OBS.AND CODE TYPE, LATITUDE, STATION ID

IOBTYP = ROBHDR(KOBS,MDBOTP)

ISENSOR = NMDI
IF(ICDTYP == NGTHRB) ISENSOR = ROBHDR(KOBS,MDBSSIA)
!*
!              2.2.2   OBSERVATION

Z    = ROBODY(KBODY,MDBVAR)         ! OBSERVED VARIABLE
ZDEP = ROBODY(KBODY,MDBOMF)         ! FIRST GUESS DEPARTURE
ZFOE = ROBODY(KBODY,MDBFOE)         ! FINAL OBSERVATION ERROR
ZFGE = ROBODY(KBODY,MDBFGE)         ! FIRST GUESS ERROR
ZFG  = Z - ZDEP                     ! FIRST GUESS VALUE
IVCO = ROBODY(KBODY,MDBVCO)         ! VERTICAL COORDINATE TYPE
ZPPP = ROBODY(KBODY,MDBPPP)         ! VERTICAL COORDINATE

IF(ICDTYP == NGTHRB .AND. .NOT. LECMWF ) THEN
  IF(ZFGERR(ISENSOR,NINT(ZPPP)) /= RMDI) THEN
    ZFGE = ZFGERR(ISENSOR,NINT(ZPPP))
    ROBODY(KBODY,MDBFGE) = ZFGE
  ENDIF
ENDIF

!           2.2.3   FOR OZONE set fg-error = 0.20*ZFG
IF(ICMVNM == NVNUMB(68)) THEN
  ZFGE = 0.20_JPRB*ZFG            ! FIRST GUESS ERROR
ENDIF
!           2.2.4   FOR reo3 PWC set fg-error = 0.50*ZFG
IF(ICDTYP == NSTRO3 .AND. ICMVNM == NVNUMB(6)) THEN
  ZFGE = 0.50_JPRB*ZFG            ! FIRST GUESS ERROR 
ENDIF

!           2.2.5   FOR GPSRO set fg-error = 2*obs-error
IF(ICMVNM == NVNUMB(76)) THEN
  ZFGE = 2.0_JPRB*ZFOE            ! FIRST GUESS ERROR
ENDIF

!           2.2.6   FOR limb radiances set fg-error = 2.0*obs-error
IF(ICMVNM == NVNUMB(79)) THEN
  ZFGE = 2._JPRB*ZFOE            ! FIRST GUESS ERROR
ENDIF
!*

!            2.2.7   FOR Radar reflectivities set fg-error = 3.0
! eric wattrelot temporary  for radar reflectivity
IF(ICMVNM == NVNUMB(74)) THEN
   ZFGE = 3.0_JPRB               ! FIRST GUESS ERROR
   ROBODY(KBODY,MDBFGE) = ZFGE
ENDIF

!*
!           2.3   SPECIFIC COLD START FOR VARIATIONAL BIAS CORRECTION

  IF (LVARBC .AND. LCOLDSTART .AND. (NCS_CONFIG==2)) THEN
    DO ICH = 1, satgrp_table(KGRP)%nrtchannels
      ICHRT = satgrp_table(KGRP)%rtchan_list(ICH)  ! RTTOV channel number
      IX = satgrp_table(KGRP)%varbc_ix(ICH)
      IF ((NINT(ZPPP)==ICHRT) .AND. (IX>0)) THEN   ! found it 
        YVARBC(ix)%APARAMS(1:1) = MAXLOC(MPREDXHST(IX,:))*ZBIN - AOMF ! Max of FG_depar histogram
        IF (ABS(YVARBC(ix)%APARAMS(1)) >= AOMF) YVARBC(ix)%APARAMS(1) = 0.0_JPRB
        MPREDXHST(IX,:)=RMDI
        ZDEP = ZDEP - YVARBC(ix)%APARAMS(1)
        ROBODY(KBODY,MDBTORB) = YVARBC(ix)%APARAMS(1)
        ROBODY(KBODY,MDBOMF)  = ZDEP
      ENDIF
    ENDDO
  ENDIF

!*
!           2.4   CHECK IF SOMETHING IS MISSING

IF(ZDEP == RMDI .OR.ZFOE == RMDI .OR.ZFGE == RMDI) GOTO 4
!*
!     ------------------------------------------------------------------

!        3.       FIRST GUESS CHECK
!                 -----------------
!*
!           3.0   INITIALIZE FLAG VALUE

IFLAG = NFLLIM(0)
!*
!           3.1   SETUP EQUATION WITH NORMALIZED ERRORS AND DEPARTURES

ZLEFT  = ZDEP*ZDEP
ZRIGHT = ZFOE*ZFOE + ZFGE*ZFGE
ZFAC=1.0_JPRB

!*
!           3.2   FIND FLAG VALUE FOR DIFFERENT VARIABLES

FLAG_LOOP: DO JFLAG = 1, 3
!*
!              3.2.1   GEOPOTENTIAL
  IF(ICMVNM == NVNUMB( 3)) THEN
    IVAR=NVAR_Z

!              3.2.2   SURFACE PRESSURE
  ELSEIF(ICMVNM == NVNUMB(47)) THEN
    IVAR=NVAR_PS
!*
!              3.2.3   THICKNESS
!                      - MODIFY REJECTION LIMITS BY ZFAC
  ELSEIF(ICMVNM == NVNUMB( 4)) THEN
    IVAR=NVAR_DZ
!*
!              3.2.4   TEMPERATURE
  ELSEIF(ICMVNM == NVNUMB( 8) .OR. ICMVNM == NVNUMB(10)) THEN
    IVAR=NVAR_T
!*
!              3.2.5   SPECIFIC HUMIDITY
  ELSEIF(ICMVNM == NVNUMB(63)) THEN
    IVAR=NVAR_Q
!*
!              3.2.6   RELATIVE HUMIDITY
  ELSEIF(ICMVNM == NVNUMB( 5) .OR. ICMVNM == NVNUMB( 7)) THEN
    IVAR=NVAR_H
!*
!              3.2.7   RADIANCE
  ELSEIF(ICMVNM == NVNUMB(50)) THEN
    IVAR=NVAR_RAD
!*
!              3.2.8   TOTAL COLUMN WATER VAPOUR/PWC
  ELSEIF(ICMVNM == NVNUMB(6)) THEN
    IVAR=NVAR_PWC
    
!*
!              3.2.9   TOTAL COLUMN OZONE
  ELSEIF(ICMVNM == NVNUMB(68)) THEN
    IVAR=NVAR_TO3

!              3.2.10   GPS ATMOSPHERIC PATH DELAY
  ELSEIF(ICMVNM == NVNUMB(75)) THEN
    IVAR=NVAR_APD

!              3.2.11   GPS RO measurements
  ELSEIF(ICMVNM == NVNUMB(76)) THEN
    IVAR=NVAR_RO       
                     
!              3.2.12   Limb radiances
  ELSEIF(ICMVNM == NVNUMB(79)) THEN
    IVAR=NVAR_LRA                            

!*
!              3.2.13 REFLECTIVITY RADAR
  ELSEIF(ICMVNM == NVNUMB(74)) THEN
    IVAR=NVAR_RFL
!*
!              3.2.14  VARIABLE MISSING FROM F.G. TEST

  ELSE
    WRITE(NULOUT,'('' IN FGCHK: NO FG. DEFINITION FOR '',I2)') ICMVNM
    EXIT FLAG_LOOP
  ENDIF
!*
!           3.3   MODIFY FLAG LIMITS

  IF(ICDTYP == NGTHRB) THEN
    ICHAN = NINT(ZPPP)
    ZRHSIDE = ZRIGHT*RBGQC_RAD1C(ISENSOR,ICHAN,JFLAG)
  ELSE 
    ZRHSIDE = ZRIGHT*RBGQC(IVAR,IOBTYP,JFLAG)*ZFAC
  ENDIF
  
!*
!           3.4   EVALUATE EQUATION

  IF(ZLEFT > ZRHSIDE) IFLAG = JFLAG
  
!*
!           3.5   CLOSE THE LOOP

ENDDO FLAG_LOOP
!*
!           3.6   SET FIRST GUESS DATUM FLAG AND AN EVENT

IF(IFLAG > NFLLIM(0)) THEN
  CALL NFLGDSE(KBODY,'FIRST',IFLAG)
  ROBODY(KBODY,MDBDEV1) = ZCHEV1( ROBODY(KBODY,MDBDEV1),ND1EVENT(10))
!  IF(LSCDPR) THEN
!    ZOBLAT = ROBHDR(KOBS,MDBLAT)*RDEGREES
!    ZOBLON = ROBHDR(KOBS,MDBLON)*RDEGREES
!    WRITE(NULOUT,'(''FG CHECK FLAG'',I2,&
!     & '' FOR OBSTYP '',I2,'' AT '',2(F7.2,1X),&
!     & '' OBS. VARIABLE '',I3,'' OBS./F.G. '',2(F9.2,1X))')&
!     & IFLAG,IOBTYP,ZOBLAT,ZOBLON,ICMVNM,Z,ZFG  
!  ENDIF
ENDIF

!*
!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------
4 CONTINUE
IF (LHOOK) CALL DR_HOOK('FGCHK',1,ZHOOK_HANDLE)
END SUBROUTINE FGCHK
