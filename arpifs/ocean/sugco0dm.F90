SUBROUTINE SUGCO0DM

!**** *SUGCO0 * - ROUTINE TO RESET TO 0 THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        RESET YOMGCO ARRAY TO 0

!**   INTERFACE.
!     ----------
!        *CALL* *SUGCO0*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        C. DREVETON D'APRES SUGFU0 (25.05.92)
!        Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!        Modified 95-04-20 by M. Deque (additional diagnostics)
!        Modified 96-09-18 by P. Marquet : Unsigned modifs (15R2) of G.
!                                Mosdzynski : (JLON,JGL) -> (JL) loops
!        Modified 97-03-20 by M. Deque (fix of the above modifs)
!        Modified 97-04-29 by J.Ph. Piedelievre (Distributed Memory Version)

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,&
            &FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,&
            &FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,&
            &TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL


IMPLICIT NONE

!      ----------------------------------------------------------------

!*       1.    SET YOMGCO TO 0.
!              ---------------

FCHAS=_ZERO_
FRSOS=_ZERO_
FHUMS=_ZERO_
FCHLL=_ZERO_
FCHLN=_ZERO_
FCHSS=_ZERO_

STRSU=_ZERO_
STRSV=_ZERO_
RUIST=_ZERO_
FHUML=_ZERO_
FHUMN=_ZERO_
FRLDS=_ZERO_
QWPRO=_ZERO_
TMAX2=-1000._JPRB
TMIN2=1000._JPRB
HSNOW=_ZERO_
TSUR2=_ZERO_
TSTS =_ZERO_
TSFL =_ZERO_

RETURN
END SUBROUTINE SUGCO0DM
