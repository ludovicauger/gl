SUBROUTINE EXTMERBAD(KGL1,KGL2,KPROMA,KFIELDS,KDGSA,KDGEN,KSTABUF,KLOEN,PX)

!**** *EXTMERBAD* - Extend fields by adding meridian 0, kdlon+1 and 2

!     Purpose.
!     --------
!                Fill in extra meridians for subsequent interpolations
!**   Interface.
!     ----------

!        Explicit arguments :  KGL1   : starting latitude
!        --------------------  KGL2   : end latitude
!                              KPROMA : first dimension of PX
!                              KFIELDS: number of fields in PX
!                              KDGSA  : dimensioning
!                              KDGEN  : dimensioning
!                              KSTABUF: start adresses for latitudes
!                              KLOEN  : number of points per latitude
!                              PX     : gridpoint array

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------
!             simple copy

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
!        Original : 92-02-01
!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGEN
INTEGER_M :: KDGSA
INTEGER_M :: KFIELDS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KPROMA



INTEGER_M :: KSTABUF(KDGSA:KDGEN)
INTEGER_M :: KLOEN  (KDGSA:KDGEN)
REAL_B :: PX(KPROMA,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDLON, ISTA, JFIE, JGL

!     ------------------------------------------------------------------

!     1. Realizes transfer.
!     ---------------------
DO JGL=KGL1,KGL2
  ISTA=KSTABUF(JGL)
  IDLON=KLOEN(JGL)
  DO JFIE=1,KFIELDS
    PX(ISTA+IDLON,JFIE)=PX(ISTA+IDLON,JFIE)+PX(ISTA,JFIE)
    PX(ISTA+1,JFIE)=PX(ISTA+1,JFIE)+PX(ISTA+IDLON+1,JFIE)
    PX(ISTA+2,JFIE)=PX(ISTA+2,JFIE)+PX(ISTA+IDLON+2,JFIE)
    PX(ISTA,JFIE)=_ZERO_
    PX(ISTA+IDLON+1,JFIE)=_ZERO_
    PX(ISTA+IDLON+2,JFIE)=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXTMERBAD





