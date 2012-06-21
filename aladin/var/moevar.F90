SUBROUTINE MOEVAR(KLSGTS)

!**** *MOEVAR* - Management of the LAM/VAR I/O events

!     Purpose.
!     --------
!     setup the LAM/VAR events control arrays

!**   Interface.
!     ----------
!        CALL MOEVAR(KLSGTS)

!     Explicit arguments :
!     --------------------
!        KLSGTS : array containing lateral boundary gradient write-out events

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!        stores content of GT3BUF buffer at regular coupling timesteps

!     Externals.
!     ----------
!        No matter

!     Documentation.
!     --------------
!        see Aladin internal report by Cornel Soci (INMH):
!        "Impact of lateral boundary conditions in sensitivity studies"
!           march 2000

!     Author.
!     -------
!        Claude Fischer    *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 00-05-23

!     ------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTART   ,NSTOP
USE YOMDYN   , ONLY : TSTEP
USE YEMCT0   , ONLY : NFRLSG   ,NLSGTS   ,N1LSG


IMPLICIT NONE

INTEGER_M :: KLSGTS(0:NSTOP/NFRLSG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISS, JS, ILS

!     LOCAL REAL SCALARS
REAL_B :: ZISS, ZISSX, ZLS, ZTSTEP, ZUNIT

!      -----------------------------------------------------------------------

!*    4.6  BOUNDARY SCALE GRADIENT WRITE OUT EVENTS

DO JS=NSTART,NSTOP/NFRLSG
  KLSGTS(JS)=0
ENDDO

!  ZUNIT  : NUMBER OF SECONDS IN TIME UNIT
ZUNIT=3600._JPRB

IF(ABS(TSTEP) < TINY(ZLS))THEN
  ZTSTEP=TINY(ZLS)
ELSE
  ZTSTEP=TSTEP
ENDIF
ZISSX=REAL(HUGE(ILS),JPRB)

IF (NLSGTS(0) >= 1)THEN
  DO JS=1,NLSGTS(0)
    ISS=NLSGTS(JS)*NFRLSG
    IF (ISS >= NSTART .AND.ISS <= NSTOP) KLSGTS(NLSGTS(JS))=N1LSG
  ENDDO
ELSEIF(NLSGTS(0) <= -1)THEN
  DO JS=1,-NLSGTS(0)
    ZISS=ZUNIT*REAL(-NLSGTS(JS),JPRB)*REAL(NFRLSG,JPRB)/ZTSTEP
    ZISS=MIN(ZISSX,ZISS)
    ISS=NINT(ZISS)
    IF(ISS >= NSTART.AND.ISS <= NSTOP)THEN
      KLSGTS(ISS/NFRLSG)=N1LSG
    ENDIF
  ENDDO
ELSE
  DO JS=NSTART,NSTOP
    IF (MOD(JS,NFRLSG) == 0) KLSGTS(JS/NFRLSG)=N1LSG
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MOEVAR
