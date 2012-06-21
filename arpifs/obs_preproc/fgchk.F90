SUBROUTINE FGCHK(KOBS,KBODY)

!**** SUBROUTINE FGCHK - FIRST GUESS CHECK FOR FOLLOWING VARIABLES:
!                        Z/PS/DZ/T/Q/RH/RH2M

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        FIRST GUESS CHECK FOR Z/T/Q/RH/TD/T2M/TD2M/RH2M/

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
!        MODRL  -
!        NFLGDSE - SET DATUM FLAG

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     98-05-15 E. Andersson - Changed BgQC limits (in namelist)
!     98-12-04 E. Andersson - BgQC for TCWV and TCO3
!     99-04-25 R. Munro - Altered BqQC for Geo radiances

!      J.N. Thepaut 26 august 98 : use geographical coordinate for diagnostics.
!     -------------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMLUN   , ONLY : NULOUT
USE YOMCOCTP , ONLY : NSSMI    ,NGTHRB
USE YOMANCS  , ONLY : RMDI     ,NMDI     ,RDEGREES
USE YOMALIM  , ONLY : NFLLIM
USE YOMVNMB  , ONLY : NVNUMB
USE YOMSCC   , ONLY : LSCDPR
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMCOSJO , ONLY : RBGQC    ,RBGQC_RAD1C,NVAR_T,NVAR_Z    ,&
            &         NVAR_PS  ,NVAR_DZ  ,NVAR_Q   ,NVAR_H   ,&
            &         NVAR_RAD ,NVAR_PWC ,NVAR_TO3
USE YOMTVRAD , ONLY : MXSENSOR
USE YOMDB    , ONLY : ROBHDR   ,MOBHDR   ,ROBODY   ,MOBODY   ,&
            &         MDBOTP   ,MDBOCH   ,MDBLAT   ,MDBLON   ,&
            &         MDBSSIA  ,MDBVNM   ,MDBVCO             ,&
            &         MDBPPP   ,MDBVAR   ,MDBOMF   ,MDBFOE   ,&
            &         MDBFGE   ,MDBDEV1  ,MDBFLG

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBS, KBODY

#include "fcobs.h"


!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDTYP,ICMOCH,ICMVNM,IFLAG,&
            &IOBTYP,IVAR,IVCO,ISENSOR,ICHAN
INTEGER_M :: JFLAG

!     LOCAL REAL SCALARS
REAL_B :: Z, ZDEP, ZFAC, ZFG, ZFGE, ZFOE, ZLEFT, ZOBLAT,&
          &ZOBLON, ZPPP, ZRHSIDE, ZRIGHT

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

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
ICMVNM = MOBODY(KBODY,MDBVNM)
!*
!           2.2   COLLECT REPORT/VARIABLE INFORMATION

!              2.2.1   OBS.AND CODE TYPE, LATITUDE, STATION ID

IOBTYP = MOBHDR(KOBS,MDBOTP)
ICMOCH = MOBHDR(KOBS,MDBOCH)
ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)

ISENSOR = NMDI
IF(ICDTYP == NGTHRB) ISENSOR = MOBHDR(KOBS,MDBSSIA)
!*
!              2.2.2   OBSERVATION

Z    = ROBODY(KBODY,MDBVAR)         ! OBSERVED VARIABLE
ZDEP = ROBODY(KBODY,MDBOMF)         ! FIRST GUESS DEPARTURE
ZFOE = ROBODY(KBODY,MDBFOE)         ! FINAL OBSERVATION ERROR
ZFGE = ROBODY(KBODY,MDBFGE)         ! FIRST GUESS ERROR
ZFG  = Z - ZDEP                       ! FIRST GUESS VALUE
IVCO = MOBODY(KBODY,MDBVCO)         ! VERTICAL COORDINATE TYPE
ZPPP = ROBODY(KBODY,MDBPPP)         ! VERTICAL COORDINATE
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
ZFAC=_ONE_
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
    CALL MODRL(KOBS,KBODY,ZFAC)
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
!*
!              3.2.10  VARIABLE MISSING FROM F.G. TEST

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
  CALL NFLGDSE(MOBODY(KBODY,MDBFLG),'FIRST',IFLAG)
  MOBODY(KBODY,MDBDEV1) = ICHEV1( MOBODY(KBODY,MDBDEV1),ND1EVENT(10))
  IF(LSCDPR) THEN
    ZOBLAT = ROBHDR(KOBS,MDBLAT)*RDEGREES
    ZOBLON = ROBHDR(KOBS,MDBLON)*RDEGREES
    WRITE(NULOUT,'('' - F.G. CHECK FLAG '',I2,&
     &'' FOR OBSTYP '',I2,'' AT '',2(F7.2,1X),&
     &'' OBS. VARIABLE '',I3,'' OBS./F.G. '',2(F9.2,1X))')&
     &IFLAG,IOBTYP,ZOBLAT,ZOBLON,ICMVNM,Z,ZFG
  ENDIF
ENDIF

!*
!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------
4 CONTINUE
RETURN
END SUBROUTINE FGCHK
