MODULE YOMCAIN

!**** *CAIN*      - CANONICAL INJECTION
!**** *CAININ*    - INVERSE CANONICAL INJECTION
!**** *CAINAD*    - ADJOINT CANONICAL INJECTION
!**** *CAININAD*  - INVERSE ADJOINT CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        CALL CAIN[IN][AD] (PVAZX)
!        CALL CAIN[IN][AD] (PVAZX,KSCALE)

!  If called without the KSCALE argument, then CAIN injects the control
!  vector into the SPA3, SPA2 and TOVSCVX arrays. If the KSCALE argument
!  is specified, then only the wavenumbers which have non-zero coefficients
!  at wavelet scale KSCALE are injected.

!        Explicit arguments :
!        --------------------
!                   PVAZX  : Control Vector (Array or a distributed vector)
!                   KSCALE : Wavelet scale

!        Implicit arguments :
!        --------------------
!        Among others: 
!        LELAM - key for Aladin Limited Area Model
!        here are shortly the relevant differences LAM versus ARP/IFS:
!        - spectral and control vectors carry as an extra segment the
!          coefficients of the mean zonal and meridional wind components
!          stored in SPA1. By convention, it was chosen that these
!          components would be stored in the control v. between SPA2 and
!          TOVSCVX
!        - the LAM works in bi-Fourier space (FFTs both in zonal and
!          meridional dir.) with an elliptic truncation to ensure isotropy.
!          NSMAX is the meridional truncation - NMSMAX is the zonal one
!        - the 0 spectral coefficients are along the m=0 column in the IFS,
!          while they are along one row in n=0 and one column in m=0 for 
!          Aladin. therefore, NESPZERO replaces NSPZERO in the zeroing.
!        - the filtering of the 0-coefficents out of the control v.,
!          which is done in the IFS and reflected in the ZMULM weighting,
!          is not done in the LAM -> ZMULM=1.
!        - so far, some technological differences:
!          * no TOVS control variable in LAM
!          * no wavelet Jb in LAM
!          * separated communication routine (E)GATHERSPA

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 92-09-10 F.Bouttier reset to 0 outside control variable
!        Modified : 93-04-19 L.Labbe NCONF=821 : 2D model
!        Modified ; 95-06-06 L.Isaksen : Reordering of spectral arrays
!        Modified : 96-02-02 L.Isaksen : Message passing option added
!        Modified : 97-12-12 M.Fisher  : Collected routines into a module
!        Modified : 98-07-03 E.Andersson TOVS control variable
!        Modified : 2001-02-27 M.Fisher : HELPER routines removed to var/
!        Modified : 2001-02-27 M.Fisher : ECAIN etc. called froim CAIN etc.
!        01-10-31 : C. Fischer - merge with Aladin injections
!        Modified : 02-05-20 G.Mozdzynski : optimise global operations
!        Modified : 2002-08-16 Y.Tremolet: Use control_vectors.
!        02-04-18 : C. Fischer - reintroduce dimensions and checks with nvadim
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE CONTROL_VECTORS

IMPLICIT NONE

PRIVATE
PUBLIC CAIN, CAININ, CAINAD, CAININAD

INTERFACE CAIN
MODULE PROCEDURE CAIN_CV, CAIN_SCALE
END INTERFACE

INTERFACE CAININ
MODULE PROCEDURE CAININ_CV, CAININ_SCALE
END INTERFACE

INTERFACE CAINAD
MODULE PROCEDURE CAINAD_CV, CAINAD_SCALE
END INTERFACE

INTERFACE CAININAD
MODULE PROCEDURE CAININAD_CV, CAININAD_SCALE
END INTERFACE

CONTAINS

! ------------------------------------------------------------------

SUBROUTINE CAIN_CV(PVAZX)

IMPLICIT NONE
TYPE(control_vector), INTENT(IN) :: PVAZX

CALL GSTATS(221,0)
CALL CAIN_HELPER(PVAZX,0)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAIN_CV

! ------------------------------------------------------------------

SUBROUTINE CAIN_SCALE(PVAZX,KSCALE)

IMPLICIT NONE
TYPE(control_vector), INTENT(IN) :: PVAZX
INTEGER_M, INTENT(IN) :: KSCALE

CALL GSTATS(221,0)
CALL CAIN_HELPER(PVAZX,KSCALE)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAIN_SCALE

! ------------------------------------------------------------------

SUBROUTINE CAININ_CV(PVAZX)

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: PVAZX

CALL GSTATS(221,0)
CALL CAININ_HELPER(PVAZX,0)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAININ_CV

! ------------------------------------------------------------------

SUBROUTINE CAININ_SCALE(PVAZX,KSCALE)

IMPLICIT NONE
TYPE(control_vector), INTENT(IN) :: PVAZX
INTEGER_M, INTENT(IN) :: KSCALE

CALL GSTATS(221,0)
CALL CAININ_HELPER(PVAZX,KSCALE)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAININ_SCALE

! ------------------------------------------------------------------

SUBROUTINE CAINAD_CV(PVAZG)

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: PVAZG

CALL GSTATS(221,0)
CALL CAINAD_HELPER(PVAZG,0)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAINAD_CV

! ------------------------------------------------------------------

SUBROUTINE CAINAD_SCALE(PVAZG,KSCALE)

IMPLICIT NONE
TYPE(control_vector), INTENT(IN) :: PVAZG
INTEGER_M, INTENT(IN) :: KSCALE

CALL GSTATS(221,0)
CALL CAINAD_HELPER(PVAZG,KSCALE)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAINAD_SCALE

! ------------------------------------------------------------------

SUBROUTINE CAININAD_CV(PVAZG)

IMPLICIT NONE
TYPE(control_vector), INTENT(IN) :: PVAZG

CALL GSTATS(221,0)
CALL CAININAD_HELPER(PVAZG,0)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAININAD_CV

! ------------------------------------------------------------------

SUBROUTINE CAININAD_SCALE(PVAZG,KSCALE)
IMPLICIT NONE
TYPE(control_vector), INTENT(IN) :: PVAZG
INTEGER_M, INTENT(IN) :: KSCALE

CALL GSTATS(221,0)
CALL CAININAD_HELPER(PVAZG,KSCALE)
CALL GSTATS(221,1)

RETURN
END SUBROUTINE CAININAD_SCALE

! ------------------------------------------------------------------

END MODULE YOMCAIN
