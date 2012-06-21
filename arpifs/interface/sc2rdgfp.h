SUBROUTINE SC2RDGFP(KPROMA,KFIELDS,PGPBUF,KSTAGPB,KSTA,KEND,PGP)
#ifdef DOC

!**** *SC2RDG* - Read in gridpoint array from work file

!     Purpose.  Read in gridpoint array from
!     --------  workfile or alternativly copy from grid-point buffer.

!     SC2RDGFP is identical to the old version of SC2RDG, which was used
!     before the introduction of the "gridpoint_buffer" type. It is retained
!     for use with AFPBUF because gridpoint_buffers assume KPROMA=NPROMA.

!**   Interface.
!     ----------
!        *CALL* *SC2RDG(...)

!        Explicit arguments :  KPROMA  - dimensioning  
!        --------------------  KFIELDS - number of fields
!                              PGPBUF  - grid-point buffer
!                              KSTAGPB - start adress in buf.
!                              KSTA    - starting point in pct
!                              KEND    - end point in pct     
!                              PGP     - output array   

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. MIOREAD - read routine from MIO package
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MIO documentation

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KPROMA,KFIELDS
REAL_B   ,INTENT(IN)  :: PGPBUF(:)
INTEGER_M,INTENT(IN)  :: KSTAGPB,KSTA,KEND
REAL_B   ,INTENT(OUT) :: PGP(KPROMA,KFIELDS)
END SUBROUTINE SC2RDGFP
