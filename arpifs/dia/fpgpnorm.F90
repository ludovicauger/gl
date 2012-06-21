SUBROUTINE FPGPNORM(PREAL,KFLDS,KDIMG,KMASK,PAVE,PMIN,PMAX,KSTART,KLEN)


!**** *FPGPNORM*  - Computation of gridpoint norms for a chunk of fields

!     Purpose.
!     --------
!          Computation of gridpoint norms for a chunk of fields

!**   Interface.
!     ----------
!        *CALL* *FPGPNORM(PREAL,KFLDS,KDIMG,KMASK,PAVE,PMIN,PMAX,KSTART,KLEN)*

!        Explicit arguments :
!        --------------------

!            PREAL   : global fields to pack
!            KFLDS   : number of fields to pack
!            KDIMG   : Size of fields in PREAL
!            KMASK   : binary mask ; =0 to skip the field (no computation) ; else =1
!            PAVE    : mean value of fields
!            PMIN    : min. value of fields
!            PMAX    : max. value of fields
!            KSTART  : actual start adress of fields in PREAL
!            KLEN    : actual size of fields in PREAL

!        Implicit arguments :
!        --------------------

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
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 95-10-05
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified 98-08-10 by K. YESSAD: removal of LFPOLE option.
!         - removal of LFPOLE in YOMFPG and code under LFPOLE.
!        R. El Khatib : 98-12-18 Rewrite
!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE

!     EXTERNAL REAL FUNCTIONS
REAL_B, EXTERNAL :: SSUM

INTEGER_M,       INTENT(IN)    :: KFLDS, KSTART, KLEN, KDIMG
INTEGER_M,       INTENT(IN)    :: KMASK(KFLDS)
REAL_B,          INTENT(IN)    :: PREAL(KDIMG,KFLDS)
REAL_B,          INTENT(OUT)   :: PAVE(KFLDS)
REAL_B,          INTENT(OUT)   :: PMIN(KFLDS), PMAX(KFLDS)

REAL_B :: ZFIELD(KLEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JFLD

!     LOCAL REAL SCALARS
REAL_B :: Z1SLEN


!      -----------------------------------------------------------

!*    0. LOOP ON FIELDS

Z1SLEN=_ONE_/REAL(KLEN,JPRB)

DO JFLD=1,KFLDS

  IF (KMASK(JFLD) == 1) THEN

!*        1. Extract a global field from global array

    ZFIELD(1:KLEN)=PREAL(KSTART:KSTART+KLEN-1,JFLD)

!*        2. Compute norms

    PAVE(JFLD)=SSUM(KLEN,ZFIELD,1)*Z1SLEN
    PMIN(JFLD)=MINVAL(ZFIELD)
    PMAX(JFLD)=MAXVAL(ZFIELD)

  ENDIF

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPGPNORM
