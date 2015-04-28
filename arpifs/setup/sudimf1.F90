SUBROUTINE SUDIMF1

!     ----------------------------------------------------------------------
!**** *SUDIMF1 * - Set up number of fields dimensions

!     Purpose.
!     --------
!           Initialization of YOMDIMF and YOMDPHY with some prints

!**   Interface.
!     ----------
!        *CALL* *SUDIMF1*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Tomas Wilhelmsson *ECMWF* 
!      Original based on SUDIM1 : 2013-08-01 

!     Modifications.
!     --------------
!      K. Yessad (July 2014): Move some variables.
!     ----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULOUT, NULNAM, NULERR
USE YOMCT0   , ONLY : LR3D, LR2D, NCONF, LSLAG, LNHDYN, LECMWF
USE YOMDPHY  , ONLY : YRDPHY
USE YOMVAR   , ONLY : LJC
USE YOMMCC   , ONLY : YRMCC
USE YOMPHY   , ONLY : YRPHY
USE YOMPHYDS , ONLY : YRPHYDS
USE YOEPHY   , ONLY : YREPHY
USE YOMDYNA  , ONLY : LSLHD, LSLHD_STATIC, L3DTURB, LCOMAD, LVERCOR

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), POINTER :: NVXP, NVXP2, NVEXTR,  NVEXTRRAD,  NVEXTRDYN,  &
 & NVXTR2, NCEXTR,  NVCLIS,  NTOZ1D,  NTOZ2D,  NTOZ3D,  NTSSG, NVECOUT
LOGICAL, POINTER :: LTPROF, LDIRCLSMOD

#include "namdphy.nam.h"

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIMF1',0,ZHOOK_HANDLE)
ASSOCIATE(LADER=>YRDIMF%LADER, LSPT=>YRDIMF%LSPT, LUVDER=>YRDIMF%LUVDER, &
 & LVOR=>YRDIMF%LVOR, NFC2D=>YRDIMF%NFC2D, NPPM=>YRDIMF%NPPM, &
 & NCOM=>YRDPHY%NCOM, NCSI=>YRDPHY%NCSI, NCSNEC=>YRDPHY%NCSNEC, &
 & NCSS=>YRDPHY%NCSS, NCXP=>YRDPHY%NCXP, NTILES=>YRDPHY%NTILES, &
 & LEFLAKE=>YREPHY%LEFLAKE, LEO3CH=>YREPHY%LEO3CH, LEOCML=>YREPHY%LEOCML, &
 & LO3CH_BMS=>YREPHY%LO3CH_BMS, LOCMLTKE=>YREPHY%LOCMLTKE, &
 & LMCC01=>YRMCC%LMCC01, &
 & LOZONE=>YRPHY%LOZONE, LSOLV=>YRPHY%LSOLV, &
 & JPCXP=>YRPHYDS%JPCXP, JPVXP=>YRPHYDS%JPVXP)
! Associate pointers for variables in namelist
NVXP       => YRDPHY%NVXP
NVXP2      => YRDPHY%NVXP2
NVEXTR     => YRDPHY%NVEXTR
NVEXTRRAD  => YRDPHY%NVEXTRRAD
NVEXTRDYN  => YRDPHY%NVEXTRDYN
NVXTR2     => YRDPHY%NVXTR2
NVECOUT    => YRDPHY%NVECOUT
NCEXTR     => YRDPHY%NCEXTR
NVCLIS     => YRDPHY%NVCLIS
NTOZ1D     => YRDPHY%NTOZ1D
NTOZ2D     => YRDPHY%NTOZ2D
NTOZ3D     => YRDPHY%NTOZ3D
NTSSG      => YRDPHY%NTSSG
LTPROF     => YRDPHY%LTPROF
LDIRCLSMOD => YRDPHY%LDIRCLSMOD

!     ------------------------------------------------------------------
!*       1. SET DEFAULT VALUES FOR NAMDPHY VARIABLES, AND READ NAMDPHY.
!           -----------------------------------------------------------

NVXP=0
NCXP=0 ! not in NAMDPHY for the time being, but could be in the future

IF (LECMWF) THEN
  NVXP2=0
  NVECOUT=1
ELSE
  NVECOUT=0
  IF (NCONF == 701) THEN
    IF (LSOLV) THEN
      NVXP2=11
    ELSE
      NVXP2=8
    ENDIF
  ELSE
    NVXP2=0
  ENDIF
ENDIF

NVEXTR=0
NVEXTRRAD=0
NVEXTRDYN=0
NVXTR2=0
NCEXTR=0
NTSSG=0
LTPROF=.FALSE.
LDIRCLSMOD=.FALSE.

! - set number of reservoirs: NCSS
IF(.NOT. LR2D) THEN
  IF (LECMWF) THEN
    NCSS=4
  ELSE
    IF (LTPROF) THEN
      NCSS=3
    ELSE
      NCSS=1
    ENDIF
  ENDIF
ELSE
  NCSS=0
ENDIF

IF (LECMWF) THEN
  IF ((NCONF == 1.OR.NCONF == 302).AND.LEO3CH) THEN
    NTOZ3D=0
    NTOZ2D=1
    NTOZ1D=0
IF (LO3CH_BMS) THEN
     NVCLIS=7
ELSE
     NVCLIS=8
ENDIF
  ELSE
    NTOZ3D=0
    NTOZ2D=0
    NTOZ1D=0
    NVCLIS=0
  ENDIF
ELSE
  NTOZ3D=0
  NTOZ2D=0
  NTOZ1D=0
  NVCLIS=0
ENDIF

CALL POSNAM(NULNAM,'NAMDPHY')
READ(NULNAM,NAMDPHY)

!     ------------------------------------------------------------------
!*       2. CHECKINGS AND RESETTINGS FOR YOMDPHY VARIABLES.
!           -----------------------------------------------

!        2.1    Checking and resettings on NAMDPHY variables.

! Reset NVXP2.
IF (NCONF == 701) THEN
  IF (LSOLV) THEN
    NVXP2=11
  ELSE
    NVXP2=8
  ENDIF
ENDIF

! Wrong value for NTSSG?
IF (NTSSG == 1) THEN
  WRITE(UNIT=NULERR,FMT='('' SUDIMF1: NTSSG == 1 IS NOT IMPLEMENTED'')')
  CALL ABOR1('SUDIMF1: NTSSG == 1 IS NOT IMPLEMENTED ')
ENDIF
IF (NTSSG > 0.AND..NOT.LMCC01)THEN
  WRITE(UNIT=NULERR,FMT='('' SUDIMF1: NTSSG MUST BE 0 IF LMCC01=F '')')
  CALL ABOR1('SUDIMF1: NTSSG MUST BE 0 IF LMCC01=F ')
ENDIF

! Reset NTSSG to 0 for some configurations.
IF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) NTSSG=0

! Inconsistent values for NVCLIS, NTOZ1D, NTOZ2D, NTOZ3D?
IF (LOZONE) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 4) THEN
    WRITE(UNIT=NULERR,FMT='('' SUDIMF1: LOZONE INCONSISTENT WITH YOMDPHY'')')
    WRITE(UNIT=NULERR,FMT='('' SUDIMF1: LOZONE=T => NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) must be >= 4 '')')
    CALL ABOR1('SUDIMF1: LOZONE INCONSISTENT WITH YOMDPHY ')
  ENDIF
ENDIF
IF (LEO3CH) THEN
! nvclis 7 for BMS O3 scheme
 IF (LO3CH_BMS) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 7) THEN
    WRITE(UNIT=NULERR,FMT='('' SUDIMF1: LEO3CH INCONSISTENT WITH YOMDPHY'')')
    WRITE(UNIT=NULERR,FMT='('' SUDIMF1: LEO3CH=T => NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) must be >= 7 '')')
    CALL ABOR1('SUDIMF1: LEO3CH INCONSISTENT WITH YOMDPHY ')
  ENDIF
 ELSE
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 8) THEN
    WRITE(UNIT=NULERR,FMT='('' SUDIMF1: LEO3CH INCONSISTENT WITH YOMDPHY'')')
    WRITE(UNIT=NULERR,FMT='('' SUDIMF1: LEO3CH=T => NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) must be >= 8 '')')
    CALL ABOR1('SUDIMF1: LEO3CH INCONSISTENT WITH YOMDPHY ')
  ENDIF
 ENDIF ! end of YOEPHY%LO3CH_BMS
ENDIF ! end of LEO3CH

! Reset NVCLIS to 0 for some configurations.
IF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) NVCLIS=0

! Inconsistent values for NVEXTR and NVEXTRDYN?
IF(NVEXTR < NVEXTRDYN) THEN
  WRITE(NULERR,*) ' SUDIMF1: NVEXTR=',NVEXTR,' NVEXTRDYN=',NVEXTRDYN
  CALL ABOR1('SUDIMF1: NVEXTR cannot be < NVEXTRDYN')
ENDIF

! Wrong values for NVXP and NCXP?
IF(NVXP > JPVXP) THEN
  WRITE(NULERR,'(''NVXP MUST BE SMALLER OR EQ. TO JPVXP'')')
  CALL ABOR1(' SUDIMF1: PROBLEM WITH NVXP ')
ENDIF
IF(NCXP > JPCXP) THEN
  WRITE(NULERR,'(''NCXP MUST BE SMALLER OR EQ. TO JPCXP'')')
  CALL ABOR1(' SUDIMF1: PROBLEM WITH NCXP ')
ENDIF

!        2.2    Other YOMDPHY variables: NCSI, NCSNEC, NTILES, NCOM

IF (LECMWF) THEN
  NCSI=0
  NCSNEC=0
  NTILES=0
  NCOM=0
  IF(ANY(SPREAD(NCONF,1,4) == (/1,302,601,801/))) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
    IF (LEFLAKE) NTILES=9 !FLAKE
    IF (LEOCML) NCOM=35 !KPP
    IF (LOCMLTKE) NCOM=9 !TKE
  ELSEIF (NCONF == 501.OR.NCONF == 401.OR.NCONF == 901) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
    IF (LEFLAKE) NTILES=9 !FLAKE
    IF (LEOCML) NCOM=35 !KPP
    IF (LOCMLTKE) NCOM=9 !TKE
  ELSEIF (NCONF == 131) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
    IF (LEFLAKE) NTILES=9 !FLAKE
    IF (LEOCML) NCOM=35 !KPP
    IF (LOCMLTKE) NCOM=9 !TKE
  ENDIF
ELSE
  NCSI=0
  NCSNEC=0
  NTILES=0
  NCOM=0
ENDIF

!     ------------------------------------------------------------------
!*       3. CHECKINGS AND RESETTINGS FOR YOMDIMF VARIABLES.
!           -----------------------------------------------

NPPM=4

IF(LR3D .OR. ANY(SPREAD(NCONF,1,2) == (/701,901/))) THEN  
  NFC2D=1
  LSPT=.TRUE.
  IF( LECMWF.AND.NCONF==1..AND.(.NOT.LNHDYN) ) THEN
    LVOR=.FALSE.
  ELSE
    LVOR=.TRUE.
  ENDIF
  IF(LSLAG) THEN
    IF (LVERCOR.OR.LNHDYN.OR.(LSLHD.AND..NOT.LSLHD_STATIC) &
      & .OR.(NCONF == 131.AND.LJC).OR.L3DTURB.OR.LCOMAD) THEN
      LUVDER=.TRUE.
    ELSE
      LUVDER=.FALSE.
    ENDIF
  ELSE
    LUVDER=.TRUE.
  ENDIF
  IF(NCONF == 701)THEN
    LADER=.FALSE.
  ELSE
    LADER=.TRUE.
  ENDIF
ELSEIF(LR2D) THEN  
  NFC2D=1
  LSPT=.FALSE.
  LVOR=.TRUE.
  LUVDER=.NOT.LSLAG
  LADER=.TRUE.
ELSEIF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  NFC2D=0
  LSPT=.FALSE.
  LVOR=.FALSE.
  LUVDER=.FALSE.
  LADER=.FALSE.
ELSE
  WRITE(UNIT=NULERR,FMT='('' SUDIMF1: CONFIGURATION NOT EXPECTED'')')
  CALL ABOR1('SUDIMF1: part 3 CONFIGURATION NOT EXPECTED')
ENDIF

!     ------------------------------------------------------------------
!*       4. PRINTINGS.
!           ----------

WRITE(NULOUT,*) ' PRINTINGS IN SUDIMF1: PHYSICS DIMENSIONING (YOMDPHY) '
WRITE(NULOUT,*) ' -- PHYSICS DIMENSIONING (YOMDPHY) '
WRITE(NULOUT,*) ' NCSS = ',NCSS
WRITE(NULOUT,*) ' NVXP = ',NVXP,' NVXP2 = ',NVXP2
WRITE(NULOUT,*) ' NCXP = ',NCXP,' NTILES = ',NTILES  
WRITE(NULOUT,*)& 
 & ' NVEXTR = ',NVEXTR,' NVEXTRRAD = ',NVEXTRRAD,' NVXTR2 = ',NVXTR2,&
 & ' NVEXTRDYN = ',NVEXTRDYN,' NVECOUT = ',NVECOUT
WRITE(NULOUT,*) ' NCEXTR= ',NCEXTR
WRITE(NULOUT,*)' NVCLIS = ',NVCLIS,' NTSSG = ',NTSSG, &
 & ' NTOZ1D = ',NTOZ1D,' NTOZ2D = ',NTOZ2D,' NTOZ3D = ',NTOZ3D, &
 & ' LTPROF = ',LTPROF
WRITE(NULOUT,*) ' LDIRCLSMOD = ',LDIRCLSMOD

! ky: for the time being, final values of LVOR, LUVDER and LADER
!     are provided in SUDIMF2, and printed in SUDIMF2.
!     Moving SUDIMF2 code into SUDIMF1 must be studied.

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUDIMF1',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIMF1
