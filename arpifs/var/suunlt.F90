SUBROUTINE SUUNLT

!**** *SUUNLT * - Release additional space for trajectory.

!     Purpose.
!     --------
!           Release space for the grid-point and spectral trajectory.

!**   Interface.
!     ----------
!        *CALL* *SUUNLT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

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
!        Original : 88-05-19
!        Modified : 93-04-13 L.Labbe - Unloc trajectory boundaries array -
!        Modified : 97-12-01 E. Holm - Ozone included
!        Modified : 98-27-10 G. Mozdzynski - grid-point trajectory added
!        Modified : 00-02-15 C.Temperton - semi-Lag. trajectory added
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT1   , ONLY : LTRAJGP
USE YOMSP    , ONLY : SP5A3    ,SP5A2    ,SP5VOR   ,SP5DIV   ,&
            &SP5HV    ,SP5T     ,SP5Q     ,SP5O3    ,SP5W     ,&
            &SP5S     ,SP5SV    ,SP5SP    ,SP5C2D   ,SP5OR
USE YOMSPT   , ONLY : SPECTRAJ
USE YOMGC5   , ONLY : OROG5    ,OROG5L   ,OROG5M
USE YOMVRTL  , ONLY : L131TL
USE YOMGT5B  , ONLY : GPTRAJ   ,GPTRAJPK
USE YOMGT0B  , ONLY : GPDEPART
USE YOMTRSL  , ONLY : TRAJSL


IMPLICIT NONE


!*       1.    RELEASE SPACE FOR ARRAYS.
!              -------------------------


!*       1.1   ALL FIELDS.
IF(ASSOCIATED(SP5VOR)) NULLIFY(SP5VOR)
IF(ASSOCIATED(SP5DIV)) NULLIFY(SP5DIV)
IF(ASSOCIATED(SP5HV )) NULLIFY(SP5HV )
IF(ASSOCIATED(SP5T  )) NULLIFY(SP5T  )
IF(ASSOCIATED(SP5Q  )) NULLIFY(SP5Q  )
IF(ASSOCIATED(SP5O3 )) NULLIFY(SP5O3 )
IF(ASSOCIATED(SP5W  )) NULLIFY(SP5W  )
IF(ASSOCIATED(SP5S  )) NULLIFY(SP5S  )
IF(ASSOCIATED(SP5SV )) NULLIFY(SP5SV )
IF(ALLOCATED(SP5A3 )) DEALLOCATE(SP5A3)

IF(ASSOCIATED(SP5C2D)) NULLIFY(SP5C2D)
IF(ASSOCIATED(SP5SP )) NULLIFY(SP5SP )
IF(ASSOCIATED(SP5C2D)) NULLIFY(SP5C2D)
IF(ASSOCIATED(SP5OR )) NULLIFY(SP5OR )
IF(ALLOCATED(SP5A2 )) DEALLOCATE(SP5A2)

IF(.NOT.L131TL .AND. ALLOCATED(SPECTRAJ)) DEALLOCATE(SPECTRAJ)
IF(ALLOCATED(OROG5 )) DEALLOCATE(OROG5)
IF(ALLOCATED(OROG5L)) DEALLOCATE(OROG5L)
IF(ALLOCATED(OROG5M)) DEALLOCATE(OROG5M)

IF(LTRAJGP .AND. ALLOCATED(GPTRAJ  )) DEALLOCATE(GPTRAJ)
IF(LTRAJGP .AND. ALLOCATED(GPTRAJPK)) DEALLOCATE(GPTRAJPK)
IF(ALLOCATED(GPDEPART)) DEALLOCATE(GPDEPART)

IF(ALLOCATED(TRAJSL)) DEALLOCATE(TRAJSL)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUUNLT
