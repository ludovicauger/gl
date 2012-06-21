SUBROUTINE SUESPE0

!**** *SUESPE0*  - Initialize the spectral mean to 0. for ALADIN

!     Purpose.
!     --------
!           Initialize the spectral mean fields to 0.

!**   Interface.
!     ----------
!        *CALL* *SUESPE0*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        The spectral mean fo the winds for ALADIN.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation about TL and AD for ALADIN

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT (based on SUSPE0)

!     Modifications.
!     --------------
!        Original : 95-07-25

!      -----------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YEMSP    , ONLY : SPA1


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JVAR


!      -----------------------------------------------------------------

!*       1.    Initialize spectral mean fields
!              --------------------------------


DO JVAR=1,2
  DO JLEV=1,NFLEVG
    SPA1(JLEV,JVAR)=_ZERO_
  ENDDO
ENDDO


!      -----------------------------------------------------------------

RETURN
END SUBROUTINE SUESPE0
