SUBROUTINE EXTGPF (KFIELDS,PGPBUF,KFLDPTP,KSTAF,PREAL)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMCT0   , ONLY : LELAM
USE YOMGEM   , ONLY : NLOEN    ,NGPTOTG
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

#ifdef DOC

!**** *EXTGPF*  - extracts 2-D fields from gridpoint file

!     Purpose.
!     --------
!     Write out the model level fileds of the model
!     gridpoint buffer. Performs a transpose from ordering by the
!     NPROMA based packets used in the gridpoint calculations
!     to an ordering by fields. The result is in the form of an
!     array PREAL dimensioned PREAL(NGPTOTG,KFIELDS) containing
!     the extracted fields stored from the north pole to the south
!     (poles excluded) stored in a compact way taking into
!     account the reduced grid. The result is suitable for being
!     fed directly to the output routines (FAIENC) or grib packing
!     routines (GRIBEX)

!**   Interface.
!     ----------
!        *CALL* *EXTGPF(...)

!        Explicit arguments :
!        --------------------

!        KFIELDS   - number of fields to be extracted from wrk file
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KFLDPTP   - array of field pointers for extraction
!        KSTAF     - first field to be extracted
!        PREAL     - extracted fields (output)

!        Implicit arguments :      None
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
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-01
!        M.Hamrud : 95-10-15 Interface block
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         -> polar values are not computed and stored any longer, only
!            non polar values are stored in the elements 1 to NGPTOTG of PREAL.
!    R. El Khatib : 99-12-28 remove poles rows
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


TYPE(gridpoint_buffer), INTENT(IN)  :: PGPBUF
INTEGER_M,INTENT(IN)  :: KFIELDS,KSTAF
INTEGER_M,INTENT(IN)  :: KFLDPTP(PGPBUF%IFIELDS)
REAL_B   ,INTENT(OUT) :: PREAL(NGPTOTG,KFIELDS)



END SUBROUTINE EXTGPF
