SUBROUTINE SC2WRG(PGPBUF,KPCT,KJUMP,KSTA,KEND,PGP)
#ifdef DOC

!**** *SC2WRG* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.

!**   Interface.
!     ----------
!        *CALL* *SC2WRG(...)*

!        Explicit arguments :  
!        --------------------  PGPBUF - grid-point buffer     (output)
!                              KPCT   - packet number         (input)
!                              KJUMP - points to first column 
!                                    processed by this call   (input)
!                              KSTA    - start address        (input)
!                              KEND    - end adress           (input)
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

USE YOMDIM   , ONLY : NPROMA, NDGSA
USE YOMLUN   , ONLY : NULERR
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE


INTEGER_M               ,INTENT(IN)    :: KPCT,KJUMP,KSTA,KEND
TYPE(GRIDPOINT_BUFFER)  ,INTENT(INOUT) :: PGPBUF
REAL_B   ,INTENT(IN)  :: PGP(NPROMA,PGPBUF%IFIELDS)

END SUBROUTINE SC2WRG
