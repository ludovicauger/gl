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
INTEGER_M :: ICURPO, ILEV, INFO, IRET, JOBS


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
CALL NGETDB('REINI', 0, IRET, INFO, 0, &
            -1, -1, -1, -1, -1)

IF (IRET /= NOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM NGETDB'')')
  WRITE(NULERR,*)'Expecting NOBTOT=',NOBTOT,', but got =',IRET
  CALL ABORTDB('REINI','INCONSISTENCIES FROM NGETDB',IRET)
ENDIF

!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER ALL THE REPORTS IN THE OBSERVATION ARRAY (CMA)
!                 --------------------------------------------------------
!*
!           2.0   START LOOP

REPORT_LOOP: DO JOBS = 1, NOBTOT

  ICURPO = JOBS

!*
!           2.2   RE-INITIALIZE REPORT FLAGS AND EVENTS

  MOBHDR(ICURPO,MDBRST ) = _ZERO_
  MOBHDR(ICURPO,MDBREV1) = _ZERO_
  MOBHDR(ICURPO,MDBRBLE) = _ZERO_
!*
!     ------------------------------------------------------------------

!        3.       LOOP OVER ALL VARIABLES IN THE REPORT
!                 -------------------------------------

!*          3.2   START LOOP

  DATUM_LOOP: DO ILEV = MLNKH2B(ICURPO),MLNKH2B(ICURPO+1)-1

!*          3.3   RE-INITIALIZE DATUM FLAGS AND EVENTS

    MOBODY(ILEV,MDBFLG ) = _ZERO_
    MOBODY(ILEV,MDBDSTA) = _ZERO_
    MOBODY(ILEV,MDBDEV1) = _ZERO_
    MOBODY(ILEV,MDBDBLE) = _ZERO_

!*          3.4   CLOSE THE LOOP

  ENDDO DATUM_LOOP

!*          3.6   CLOSE THE LOOP

ENDDO REPORT_LOOP

!*
!           4.   UPDATE DATABASE

CALL NPUTDB('REINI', 0, IRET, INFO, 0)


!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------

5 CONTINUE
END SUBROUTINE REINI
