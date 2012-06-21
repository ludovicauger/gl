SUBROUTINE STEPOAD(CDCONF)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LOPDIS
USE YOMCT3   , ONLY : NSTEP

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
!   2 : configuration of TRANSINVHAD  inverse Legendre transform
!   3 : configuration of TRANSINVHAD  inverse Fourier transform
!   4 : configuration of GPCAD      grid point computations
!  (5 : configuration of POS        post processing           )
!  (6 : configuration of OBS        grid point calculations for analysis)
!   7 : configuration of TRANSDIRHAD  direct Fourier transform
!   8 : configuration of TRANSDIRHAD  direct Legendre transform
!   9 : configuration of SPCAD      spectral space computations


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    IOPACK       - input/output
!     ----------    TRANSINVHAD  - inverse spectral transform - adjoint
!                   TRANSDIRHAD  - direct spectral transform - adjoint
!                   SPCHAD       - spectral space computations - adjoint
!                   USER_CLOCK   - timing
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
!        M.Hamrud : 00-10-25 implementation of transform package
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
    WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOAD '',A9,3F8.3)')&
     &NSTEP,CDCONF,ZVT,ZCT,ZWT
  ENDIF
ENDIF
IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOAD ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF

!     ------------------------------------------------------------------

!*       1.    READ TRAJECTORY (NOT NORMALLY DONE HERE ANY LONGER).
!              ----------------------------------------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(CDCONF(1:1))
ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN
  CALL SPCHAD(CDCONF(9:9))
ENDIF
!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(8:8) /= '0')THEN
  CALL TRANSDIRHAD(CDCONF)
ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------
! Moved to CNT4AD
!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:7) /= '00000') THEN
  CALL SCAN2HAD(CDCONF)
ENDIF

!     ------------------------------------------------------------------

!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0')THEN
  CALL TRANSINVHAD(CDCONF)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE STEPOAD
