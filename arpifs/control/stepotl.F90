SUBROUTINE STEPOTL(CDCONF)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LOPDIS
USE YOMCT3   , ONLY : NSTEP

#ifdef DOC

!**** *STEPOTL*  - Controls tangent linear integration at lowest level

!     Purpose.
!     --------
!     Controls the tangent linear integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOTL(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF
!   1 : configuration of IOPACK      write the trajectory
!   2 : configuration of TRANSINVH  inverse Legendre transform
!   3 : configuration of TRANSINVH  inverse Fourier transform
!   4 : configuration of CPCTL      lin. tan. grid point computations
!   5 : configuration of POSTL      post processing
!   6 : configuration of OBSVTL     comparison to observations
!   7 : configuration of TRANSDIRH  direct Fourier transform
!   8 : configuration of TRANSDIRH  direct Legendre transform
!   9 : configuration of SPC        spectral space computations


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CNT4TL and NNMI2TL,NNMI3TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original    : 87-10-15
!        J N Thepaut : allow for obs in TL configuration.
!        M.Hamrud    : 95-10-30 New form for CDCONF
!        F. Bouttier : 95-12-28 Clean calls to OBSV using config string
!        M.Hamrud    : 97-02-24 Use OBSVTL instead of OBSV
!        D.Dent      : 97-10-02 Replace SECOND by USER_CLOCK 
!        M.Hamrud    : 00-10-25 implementation of transform package
!     --------------------------------------------------- 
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

!*       0.    VARIOUS INITIALIZATIONS
!              -----------------------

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
    WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL '',A9,3F8.3)')&
     &NSTEP,CDCONF,ZVT,ZCT,ZWT
  ENDIF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOTL ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF
!     ------------------------------------------------------------------

!*       1.    READ TRAJECTORY (NOT NORMALLY DONE HERE ANY LONGER).
!              ----------------------------------------------------

IF(CDCONF(1:1) /= '0')THEN

  CALL IOPACK(CDCONF(1:1))

ENDIF
!     ------------------------------------------------------------------

!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0')THEN

  CALL TRANSINVH(CDCONF)

ENDIF
!     ------------------------------------------------------------------

!*       3.    GRIDPOINT COMPUTATIONS.
!             ------------------------

IF(CDCONF(3:7) /= '00000') THEN

  CALL SCAN2HTL(CDCONF)

ENDIF
!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

!Moved to CNT4TL
!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(8:8) /= '0')THEN

  CALL TRANSDIRH(CDCONF)

ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN

  CALL SPCH(CDCONF(9:9))

ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE STEPOTL
