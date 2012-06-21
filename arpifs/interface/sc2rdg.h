SUBROUTINE SC2RDG (PGPBUF,KPCT,KJUMP,KSTA,KEND,PGP)
#ifdef DOC

!**** *SC2RDG* - Read in gridpoint array from work file

!     Purpose.  Read in gridpoint array from
!     --------  workfile or alternativly copy from grid-point buffer.

!**   Interface.
!     ----------
!        *CALL* *SC2RDG(...)

!        --------------------  PGPBUF  - grid-point buffer
!                              KPCT    - packet number  - useless now
!                              KJUMP   - points to first column
!                                        processed by this call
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
!        M Fisher : 99-11-10  -  introduced the gridpoint_buffer type
!     ------------------------------------------------------------------
#endif

USE YOMDIM   , ONLY : NDGSA, NPROMA
USE YOMLUN   , ONLY : NULERR
USE GRIDPOINT_BUFFERS , ONLY : GRIDPOINT_BUFFER

#include "tsmbkind.h"

IMPLICIT NONE

TYPE(gridpoint_buffer), INTENT(IN)  :: PGPBUF
INTEGER_M             , INTENT(IN)  :: KPCT,KJUMP,KSTA,KEND
REAL_B                , INTENT(OUT) :: PGP(NPROMA,PGPBUF%IFIELDS)

END SUBROUTINE SC2RDG
