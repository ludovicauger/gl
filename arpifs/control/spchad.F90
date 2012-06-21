SUBROUTINE SPCHAD(CDCONF)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF
USE YOMDYN   , ONLY : TDT
USE YOMCT3   , ONLY : NSTEP
USE YOMCT2   , ONLY : NSTOP2
USE YOMLCZ   , ONLY : LFORCE   ,RSPFORCE
USE CONTROL_VECTORS

#ifdef DOC

!**** *SPCHAD* - Caller for spectral space computations - adjoint

!     Purpose.
!     --------
!        Prepare for calling spectral space computations by setting
!        up IO-scheme etc. Call SPCMAD - multi-tasking interface
!        to spectral space computations.

!**   Interface.
!     ----------
!        *CALL* *SPCHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SPCMAD          - spectral space computations
!     ----------  
!                  SPC2MAD         - spectral space computations - 2D


!                  Called by STEPOAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 93-03-01
!        K. Yessad  : 93-03-18 Add extra horizontal diffusion.
!        L. Labbe   : 93-04-28 NCONF=821 = 2D model
!        K. Yessad  : 94-03-15 All spectral computations now multitasked
!                              on zonal wave nomber m.
!        L. Isaksen : 96-02-20 Adapted for Message Passing
!        L. Isaksen : 96-05-05 Data structure of ZSPxG arrays changed
!        D. Paradis : 96-10-17 Splitting spcdm in spcdmsi and spcdmhd
!        L. Isaksen : 96-12-12 Merge Message Passing with SH-memory
!        D. Dent    : 97-10-02 - replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

! * LOCAL TYPE "control vector" VARIABLES:
TYPE(control_vector) :: ZVAGR

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LL2D

!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTATIONS.
!              ---------------------------

!        1.1  Spectral computations multitasked on M (SPCMAD or SPC2MAD).

LL2D= NCONF/100 == 2 .OR. NCONF/10 == 42 .OR. NCONF/10 == 52

IF (LL2D) THEN
  CALL SPC2MAD(CDCONF)
ELSE
  CALL SPCMAD(CDCONF)
ENDIF
IF(LFORCE) THEN
  IF(NSTEP==NSTOP2-1) RSPFORCE=_ZERO_
  CALL ALLOCATE_CTLVEC(ZVAGR)
  CALL CAININ(ZVAGR)
  RSPFORCE%data = TDT * ZVAGR%data + RSPFORCE%data
  CALL DEALLOCATE_CTLVEC(ZVAGR)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPCHAD
