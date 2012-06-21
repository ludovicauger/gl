SUBROUTINE SUSCRE0

!**** *SUSCRE0*  -  Setup screening commons on level 0

!     Purpose.
!     --------
!           Setup screening commons

!**   Interface.
!     ----------
!        *CALL* *SUSCRE0

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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
!        Heikki Jarvinen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-15
!     Erik Andersson 971017 : Move setting of CAMBPL to this routine
!     Per Unden      971030 : Add 925 standard level
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMSCREE , ONLY : NAMBPL   ,NDFLMX ,NDFLMN   ,CAMBPL
USE YOMLEVSE , ONLY : NSTDPL
USE YOMALIM  , ONLY : NFLLIM
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LSCREEN
USE YOMCOSJO , ONLY : LTC
USE YOMTVRAD , ONLY : NSATGRP  ,SATGRP_TABLE

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       1.    INITIALIZE ALL DIMENSIONS NEEDED FOR ALLOCATION
!              -----------------------------------------------

!           1.1   NUMBER OF STANDARD (MANDATORY) PRESSURE LEVELS

NSTDPL = 16

!     ------------------------------------------------------------------

!*       2.    INITIALIZE NUMERIC CONSTANTS
!              ----------------------------

!           2.1   MAXIMUM AND MINUMUM VALUES OF A DATUM FLAG

NDFLMX = 3
NDFLMN = 0

!*          2.2  FLAG LIMITS

NFLLIM(0:3) = (/0,1,2,3/)

!     ------------------------------------------------------------------

!*       4.    INITIALIZE CHARACTER CONSTANTS
!              ------------------------------

!           4.1   LIST OF AMBIGUOUS MOVING PLATFORMS
!                 NEEDED FOR TIME CORRELATED DATA, AS WELL AS SCREENING

IF(LSCREEN .OR. LTC) THEN
  NAMBPL = 9
  ALLOCATE(CAMBPL(NAMBPL))
  WRITE(NULOUT,9990) 'CAMBPL   ',SIZE(CAMBPL   ),SHAPE(CAMBPL   )
  CAMBPL(1) = '    SHIP'
  CAMBPL(2) = '    BOUY'
  CAMBPL(3) = '    PLAT'
  CAMBPL(4) = '     XXX'
  CAMBPL(5) = '    XXXX'
  CAMBPL(6) = '     ///'
  CAMBPL(7) = '    ////'
  CAMBPL(8) = '    RIGG'
  CAMBPL(9) = 'SHIP    '
ELSE
  NAMBPL = 0
ENDIF

!     ------------------------------------------------------------------

!*       5.    RETURN
!              ------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE SUSCRE0
