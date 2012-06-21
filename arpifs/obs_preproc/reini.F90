SUBROUTINE REINI

!**** SUBROUTINE REINI - RE-INITIALIZE FLAGS AND EVENTS

!          HEIKKI JARVINEN   ECMWF          15/JAN/1998
!          SAMI SAARINEN     ECMWF          04/JAN/2000  : Adapted for ODB

!*    PURPOSE
!     -------

!        RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RERUNNING IFS

!**   INTERFACE
!     ---------

!     ***CALL* *REINI

!        REINI IS CALLED BY SUBROUTINE OBADAT

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMSCC   , ONLY : LSRERUN
USE YOMDB    , ONLY : MLNKH2B  ,MOBODY   ,MOBHDR   ,MDBRST   ,&
            &         MDBREV1  ,MDBRBLE  ,MDBFLG   ,MDBDSTA  ,&
            &         MDBDEV1  ,MDBDBLE


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, INFO, IRET, JOBS

REAL_B :: ZINFO


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

IF(LSRERUN) THEN
  WRITE(NULOUT,'('' *** RE-INITIALIZE FLAGS AND EVENTS '')')
ELSE
  GOTO 5
ENDIF
!*
!           1.1   FETCH DATA FROM DATABASE

IRET = 0
CALL GETDB('REINI', 0, IRET, INFO, 0,ZINFO,0, &
            -1, -1, -1, -1, -1)

IF (IRET /= NOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)'Expecting NOBTOT=',NOBTOT,', but got =',IRET
  CALL ABORTDB('REINI','INCONSISTENCIES FROM GETDB',IRET)
ENDIF

!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER ALL THE REPORTS IN THE OBSERVATIONS
!                 ---------------------------------------------
!*
!           2.0   START LOOP

REPORT_LOOP: DO JOBS = 1, NOBTOT

!           2.1   RE-INITIALIZE REPORT FLAGS AND EVENTS

  MOBHDR(JOBS,MDBRST ) = _ZERO_
  MOBHDR(JOBS,MDBREV1) = _ZERO_
  MOBHDR(JOBS,MDBRBLE) = _ZERO_

ENDDO REPORT_LOOP

!*
!     ------------------------------------------------------------------

!        3.       LOOP OVER ALL VARIABLES IN THE REPORTS
!                 --------------------------------------

!*          3.0   START LOOP

DATUM_LOOP: DO ILEV = MLNKH2B(1),MLNKH2B(NOBTOT+1)-1

!*          3.1   RE-INITIALIZE DATUM FLAGS AND EVENTS

  MOBODY(ILEV,MDBFLG ) = _ZERO_
  MOBODY(ILEV,MDBDSTA) = _ZERO_
  MOBODY(ILEV,MDBDEV1) = _ZERO_
  MOBODY(ILEV,MDBDBLE) = _ZERO_

ENDDO DATUM_LOOP

!*
!           4.   UPDATE DATABASE

CALL PUTDB('REINI', 0, IRET, INFO, 0,ZINFO,0)


!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------

5 CONTINUE
END SUBROUTINE REINI
