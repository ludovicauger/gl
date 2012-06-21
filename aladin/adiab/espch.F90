SUBROUTINE ESPCH(CDCONF)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF

#ifdef DOC

!**** *ESPCH* - Caller for spectral space computations

!     Purpose.
!     --------
!        Prepare for calling spectral space computations by setting
!        up IO-scheme etc. Call ESPCM - multi-tasking interface
!        to spectral space computations.

!**   Interface.
!     ----------
!        *CALL* *ESPCH(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   ESPCM     - spectral space computations
!     ----------  

!                  Called by STEPO and STEPOTL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 93-03-01
!        L. Labbe   : 93-04-15 - NCONF=821 barotropic model
!        K. Yessad  : 93-03-18 - Add extra horizontal diffusion.
!        K. Yessad  : 93-10-15 - semi-implicit computations
!                                with not reduced divergence.
!        K. Yessad  : 94-01-15 - semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        MPP Group  : 95-10-01 - Message Passing option added
!        L. Isaksen : 96-05-05 - Data structure of ZSPxG arrays changed
!        L. Isaksen : 96-12-12 - Merge Message Passing with SH-memory
!      R. El Khatib : 98-01-13 - New merge with Aladin aspects.
#endif
!     ------------------------------------------------------------------

IMPLICIT NONE



CHARACTER*1 CDCONF

EXTERNAL ESPCM

!     LOCAL INTEGER SCALARS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D

!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTATIONS.
!              ---------------------------

!        1.1  Spectral computations multitasked on M (ESPCM).

LL2D= NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
      &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
                    &.OR.NCONF/10 == 62.OR.NCONF/10 == 82


IF (LL2D) THEN
!One day, maybe ...CALL ESPC2M(CDCONF)
  CALL ABOR1('ESPCH : ESPC2M DOES NOT EXIST')
ELSE
  CALL ESPCM(CDCONF)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPCH
