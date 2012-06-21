!OCL SCALAR
SUBROUTINE SUHCP(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMHCP   , ONLY : NHECP
USE YOMLUN   , ONLY :    NULNAM

#ifdef DOC

!**** *SUHCP*   - initialize common yomhcp with avarc events

!     Purpose.
!     --------
!           avarc: assimilation of corrections provided by previ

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "namhcp.h"
!      ----------------------------------------------------------------
!*       1.    SET DEFAULT VALUES.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUHCP',0,ZHOOK_HANDLE)
NHECP(:) = 0.0_JPRB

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
IF (LHOOK) CALL DR_HOOK('SUHCP',1,ZHOOK_HANDLE)
END SUBROUTINE SUHCP
