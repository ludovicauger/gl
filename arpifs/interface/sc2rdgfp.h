SUBROUTINE SC2RDGFP(KPROMA,KPCT,KFIELDS,KDGSA,&
                  &PGPBUF,KBLEN,KSTAGPB,KJUMP,&
                  &KSTA,KEND,KPACK,KEXPB,PGP)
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
!        --------------------  KPCT    - packet number  
!                              KFIELDS - number of fields
!                              KDGSA   - "firsts" latitude
!                              PGPBUF  - grid-point buffer
!                              KBLEN   - length of PGPBUF
!                              KSTAGPB - start adress in buf.
!                              KJUMP   - points to first column
!                                        processed by this call
!                              KSTA    - starting point in pct
!                              KEND    - end point in pct     
!                              KPACK   - packing factor       
!                              KEXPB   - number of bits for exponent
!                                        in packed data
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
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA


IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KPROMA,KPCT,KFIELDS,KDGSA,KJUMP
REAL_B   ,INTENT(IN)  :: PGPBUF(:)
INTEGER_M,INTENT(IN)  :: KBLEN,KSTAGPB,KSTA,KEND,KPACK,KEXPB
REAL_B   ,INTENT(OUT) :: PGP(KPROMA,KFIELDS)
END SUBROUTINE SC2RDGFP
