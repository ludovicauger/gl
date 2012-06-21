SUBROUTINE PMAD


!      *PMAD*  - Local predictability model: Adjoint integration.

!     Purpose.
!     --------
!           Adjoint integration.

!     Interface.
!     ----------
!        *CALL* *PMAD*

!        Explicit arguments :
!        --------------------
!         None.

!        Implicit arguments :
!        --------------------
!         None

!     Method.
!     -------
!        See documentation

!     Externals.         SUSPE0   :
!     ----------         CAINAD   : Adjoint of canonical injection
!                        CAININAD : Adjoint of inverse canonical injection
!                        CNT3AD   : Perform adjoint integration


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM
USE YOMPM3A  , ONLY : NCORR
USE YOMPM3B  , ONLY : RH
USE YOMLUN   , ONLY : NULOUT
USE YOMCAIN  , ONLY : CAININAD, CAINAD


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IPOINT, JH


WRITE(NULOUT,*) '       SUBROUTINE PMAD    '
WRITE(NULOUT,*) '      ADJOINT INTEGRATION     '

CALL SUSPE0

DO JH=1,NCORR
  IPOINT=(JH-1)*NVADIM
  CALL CAININAD (RH(IPOINT+1:IPOINT+NVADIM))
  CALL CNT3AD
  RH(IPOINT+1:IPOINT+NVADIM)=_ZERO_
  CALL CAINAD (RH(IPOINT+1:IPOINT+NVADIM))

ENDDO
RETURN
END SUBROUTINE PMAD
