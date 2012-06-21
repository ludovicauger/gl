!OCL SCALAR
SUBROUTINE SUHCP(KULOUT)

#include "tsmbkind.h"

USE YOMHCP   , ONLY : NHECP
USE YOMLUN   , ONLY : NULOUT   ,NULNAM

#ifdef DOC

!**** *SUHCP*   - initialize common yomhcp with avarc events

!     Purpose.
!     --------
!           avarc: assimilation of corrections provided by previ
!
!**   Interface.
!     ----------
!        *CALL* *SUHCP(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMHCP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUVAR.

!     Reference.
!     ----------
!        Documentation on TSR/AVARC       

!     Author.
!     -------
!        Radmila Brozkova  *RC LACE*

!     Modifications.
!     --------------
!        Original : 01-04-26
#endif


IMPLICIT NONE

INTEGER_M :: KULOUT
#include "namhcp.h"
!      ----------------------------------------------------------------
!*       1.    SET DEFAULT VALUES.
!              -------------------

NHECP(:) = _ZERO_

!      ----------------------------------------------------------------
!*       2.    Modifies default values.
!              -----------------------

!        2.1   Read namelist

CALL POSNAM(NULNAM,'NAMHCP')
READ(NULNAM,NAMHCP)

!      -----------------------------------------------------------
!*       3.    Print final values.
!              ------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMHCP '')')
WRITE(KULOUT,*) ' NHECP =  ',NHECP 
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUHCP
