      SUBROUTINE SUMTTH

!**** *SUMTTH*  - Routine to initialize multi-tasking trace history

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUMTTH*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-01
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0B  , ONLY : LECMWF

      IMPLICIT LOGICAL(L)
      INTEGER IACT(0:127)
#include "nammtt.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      CALL RESETI(IACT,128,0)
!            tasks
!     CALL RESETI(IACT( 0),6,1)
!            events
      CALL RESETI(IACT(15),6,1)
!            user events
      CALL RESETI(IACT(64),8,1)
      CALL RESETI(IACT(80),8,1)
      CALL RESETI(IACT(96),32,1)
      IFLUSHI=100000

!     1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMMTT')
      READ(NULNAM,NAMMTT)
!      -----------------------------------------------------------

!*       3.    INITIALZE MULTI TASKING TRACE HISTORY.
!              ------------------------
#ifndef SX4
      CALL BUFTUNE('DN'L,'dumpfl'L)
#endif
      CALL BUFTUNE('FLUSH',IFLUSHI)
      CALL BUFTUNE('INFO',64,'ltinv  starts')
      CALL BUFTUNE('INFO',65,'ltinv  ends  ')
      CALL BUFTUNE('INFO',66,'scan2m starts')
      CALL BUFTUNE('INFO',67,'scan2m ends  ')
      CALL BUFTUNE('INFO',68,'ltdir  starts')
      CALL BUFTUNE('INFO',69,'ltdir  ends  ')
      CALL BUFTUNE('INFO',70,'spc    starts')
      CALL BUFTUNE('INFO',71,'spc    ends  ')
      CALL BUFTUNE('INFO',72,'ltinv  pct starts')
      CALL BUFTUNE('INFO',73,'ltinv  pct ends  ')
      CALL BUFTUNE('INFO',74,'scan2m pct starts')
      CALL BUFTUNE('INFO',75,'scan2m pct ends  ')
      CALL BUFTUNE('INFO',76,'ltdir  pct starts')
      CALL BUFTUNE('INFO',77,'ltdir  pct ends  ')
      CALL BUFTUNE('INFO',78,'spc    pct starts')
      CALL BUFTUNE('INFO',79,'spc    pct ends  ')
      CALL BUFTUNE('INFO',80,'ltinvad  starts')
      CALL BUFTUNE('INFO',81,'ltinvad  ends  ')
      CALL BUFTUNE('INFO',82,'scan2mad starts')
      CALL BUFTUNE('INFO',83,'scan2mad ends  ')
      CALL BUFTUNE('INFO',84,'ltdirad  starts')
      CALL BUFTUNE('INFO',85,'ltdirad  ends  ')
      CALL BUFTUNE('INFO',86,'spcad    starts')
      CALL BUFTUNE('INFO',87,'spcad    ends  ')
      CALL BUFTUNE('INFO',88,'ltinvad  pct starts')
      CALL BUFTUNE('INFO',89,'ltinvad  pct ends  ')
      CALL BUFTUNE('INFO',90,'scan2mad pct starts')
      CALL BUFTUNE('INFO',91,'scan2mad pct ends  ')
      CALL BUFTUNE('INFO',92,'ltdirad  pct starts')
      CALL BUFTUNE('INFO',93,'ltdirad  pct ends  ')
      CALL BUFTUNE('INFO',94,'spcad    pct starts')
      CALL BUFTUNE('INFO',95,'spcad    pct ends  ')
      CALL BUFTUNE('INFO',96,'spnormbm starts')
      CALL BUFTUNE('INFO',97,'spnormbm ends  ')
      CALL BUFTUNE('INFO',98,'spnormbe2 starts')
      CALL BUFTUNE('INFO',99,'spnormbe2 ends  ')
      CALL BUFTUNE('INFO',100,'stepo   cdconf=')
      CALL BUFTUNE('INFO',101,'stepotl cdconf=')
      CALL BUFTUNE('INFO',102,'stepoad cdconf=')
      CALL BUFTUNE('INFO',103,'scan2mtl starts')
      CALL BUFTUNE('INFO',104,'scan2mtl ends  ')
      CALL BUFTUNE('INFO',105,'taskob starts')
      CALL BUFTUNE('INFO',106,'taskob ends  ')
      CALL BUFTUNE('INFO',107,'cvart1 starts')
      CALL BUFTUNE('INFO',108,'cvart1 ends  ')
      CALL BUFTUNE('INFO',109,'cvart1ad starts')
      CALL BUFTUNE('INFO',110,'cvart1ad ends  ')
      CALL BUFTUNE('INFO',111,'cvart1i starts')
      CALL BUFTUNE('INFO',112,'cvart1i ends  ')
      CALL BUFTUNE('INFO',113,'cvart1iad starts')
      CALL BUFTUNE('INFO',114,'cvart1iad ends  ')
      CALL BUFTUNE('INFO',115,'moprj1 starts')
      CALL BUFTUNE('INFO',116,'moprj1 ends  ')
      CALL BUFTUNE('INFO',117,'moprj2 starts')
      CALL BUFTUNE('INFO',118,'moprj2 ends  ')
      CALL BUFTUNE('INFO',119,'moprjad starts')
      CALL BUFTUNE('INFO',120,'moprjad ends  ')
      CALL BUFTUNE('ACTIONS',IACT)
!      -----------------------------------------------------------


!*       4.    Print final values.
!              -------------------

      WRITE(NULOUT,'('' MULTI TASKING TRACE HISTORY ENABLED'')')
      WRITE(NULOUT,'('' OUTPUT ON FILE dumpfl'')')
      WRITE(NULOUT,'('' FLUSHING INTERVAL ='',I8)') IFLUSHI
      WRITE(NULOUT,'('' ACTION SWITCHES = '')')
      WRITE(NULOUT,'(40I2)')IACT

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMTTH

