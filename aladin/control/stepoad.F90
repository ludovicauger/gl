SUBROUTINE STEPOAD(CDCONF)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LCRAYPVP ,&
            &LOPDIS   ,LOBS     ,LOBSREF  ,LMESSP   ,LELAM    ,&
            &LNHDYN
USE YOMCT3   , ONLY : NSTEP
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOMDYN   , ONLY : NSITER

#ifdef DOC

!**** *STEPOAD*  - Controls adjoint integration at lowest level

!     Purpose.
!     --------
!     Controls the adjoint integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOAD(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF
!   1 : configuration of IOPACK      write or read the trajectory
!   2 : configuration of LTINVAD    inverse Legendre transform
!   3 : configuration of FTINVAD    inverse Fourier transform
!   4 : configuration of GPCAD      grid point computations
!  (5 : configuration of POS        post processing           )
!  (6 : configuration of OBS        grid point calculations for analysis)
!   7 : configuration of FTDIRAD    direct Fourier transform
!   8 : configuration of LTDIRAD    direct Legendre transform
!   9 : configuration of SPCAD      spectral space computations


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    IOPACK   - input/output
!     ----------    LTINVHAD  - inverse Legendre transform - adjoint
!                   LTDIRhAD  - direct Legendre transform - adjoint
!                   SPCHAD    - spectral space computations - adjoint
!                   USER_CLOCK-timing
!        Called by CNT4AD and:
!                   COVOPOB,CVAR2AD,CVAR2INAD,CVARBLAD.
!                   NMIJC,NNMI2AD,NNMI3AD,OBSIO3D.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        BILL HECKLEY: 90-11-20  GRID POINT PROCESSING OF JG
!        Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                            Use of MIOLIB for IO on forecast error files
!        M.Hamrud : 95-10-30 (New form for CDCONF)
!        M.Hamrud : 97-02-18  cleaning
!        Modified : 98-06-09 P. LeMoigne  - Phasing with CY19 of Arpege/Ifs
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IJUM

!     LOCAL REAL SCALARS
REAL_B :: ZCT, ZJUM, ZVT, ZWT


INTERFACE
#include "user_clock.h"
END INTERFACE

CHARACTER*9 CDCONF
CHARACTER*65 CLDAYF
CHARACTER*8 CLINFO

!     ------------------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------


CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
IF(NCONF/100 /= 3)THEN
  ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
  IJUM=NINT(MAX(ZJUM/100._JPRB,_ONE_))
  IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0)THEN
    IF(LCRAYPVP) THEN
      WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOAD '',A9,4F8.3)')&
       &NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT
    ELSE
      WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOAD '',A9,3F8.3)')&
       &NSTEP,CDCONF,ZVT,ZCT,ZWT
    ENDIF
  ENDIF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOAD ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF

!     ------------------------------------------------------------------

!*       1.    WRITES TRAJECTORY.
!              ------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(CDCONF(1:1))
ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN
  IF (.NOT.LELAM) THEN
    CALL SPCHAD(CDCONF(9:9))
  ELSE
!*      iteration of S.-I. solver if required
    IF (LNHDYN.AND.(NSITER > 0)) THEN
      IF (CDCONF(9:9) == 'N') THEN
        CALL ESPAWRAD
      ELSEIF (CDCONF(4:4) == 'N') THEN
        CALL ESPAYAD(CDCONF(9:9))
      ENDIF
    ENDIF
!*      standard spectral computations
    CALL ESPCHAD(CDCONF(9:9))
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       8.    DIRECT LEGENDRE TRANSFORMS.
!              ---------------------------

IF(CDCONF(8:8) /= '0')THEN
  IF (.NOT.LELAM) THEN
    CALL LTDIRHAD(CDCONF(8:8))
  ELSE
    CALL ELDIRHAD(CDCONF(8:8))
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------
IF(LOBS.AND.CDCONF(6:6) == 'V'.AND.L131TL.AND.LOBSTL &
       &.AND..NOT.LOBSREF.AND.LMESSP) THEN
  IF(.NOT.LMESSP) THEN
    CALL OBSVAD
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       3.   FOURIER TRANSFORMS  AND GRIDPOINT COMPUTATIONS.
!             -----------------------------------------------

IF(CDCONF(3:7) /= '00000') THEN
  CALL SCAN2HAD(CDCONF)
ENDIF

!     ------------------------------------------------------------------

!*       2.    INVERSE LEGENDRE TRANSFORMS.
!              ----------------------------

IF(CDCONF(2:2) /= '0')THEN
  IF (.NOT.LELAM) THEN
    CALL LTINVHAD(CDCONF(2:2))
  ELSE
    CALL ELINVHAD(CDCONF(2:2))
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE STEPOAD
