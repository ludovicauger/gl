SUBROUTINE SC2WRGFP(KPROMA,KPCT,KFIELDS,KDGSA,&
                  &PGPBUF,KBLEN,KSTAGPB,KJUMP,&
                  &KSTA,KEND,KPACK,KEXPB,PGP)
#ifdef DOC

!**** *SC2WRG* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.

!     SC2RDGFP is identical to the old version of SC2RDG, which was used
!     before the introduction of the "gridpoint_buffer" type. It is retained
!     for use with AFPBUF because gridpoint_buffers assume KPROMA=NPROMA.

!**   Interface.
!     ----------
!        *CALL* *SC2WRG(...)*

!        Explicit arguments :  KPROMA -  dimensioning         (input)
!        --------------------  KPCT   - packet number         (input)
!                              KFIELDS - number of fields     (input)
!                              KDGSA   - "first" latitude     (input)
!                              PGPBUF - grid-point buffer     (output)
!                              KBLEN  - length of PGPBUF      (input)
!                              KSTAGPB - start address in buf.(input)
!                              KJUMP - points to first column 
!                                    processed by this call   (input)
!                              KSTA    - start address        (input)
!                              KEND    - end adress           (input)
!                              KPACK   - packing factor       (input)
!                              KEXPB - exp. bits fro packing  (input)
!                              PGP     - input array         (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. MIOWRITE - write routine from MIO package
!     ---------- FILLB    - interface to packing routines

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
!        Modified : 92-12-20 M.Hamrud - packing and compacting of fields
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA


IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KPROMA,KPCT,KFIELDS,KDGSA,KJUMP
REAL_B   ,INTENT(OUT) :: PGPBUF(:)
INTEGER_M,INTENT(IN)  :: KBLEN,KSTAGPB,KSTA,KEND,KPACK,KEXPB
REAL_B   ,INTENT(IN)  :: PGP(KPROMA,KFIELDS)
END SUBROUTINE SC2WRGFP
