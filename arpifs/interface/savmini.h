SUBROUTINE SAVMINI(PVAZX,CDFILE)

!***  *SAVMINI* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves the control variable
!     for a subsequent minimisation.

!**   Interface.
!     *CALL* *SAVMINI (VAZX)* from CVA1

!        Explicit arguments :
!        --------------------
!        PVAZX  : control variable
!        CDFILE : file name (optional)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        none.

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing
!        Modified : 96-10-11 F.Rabier    Do not use MIO if not on Cray
!        Modified : 98-01-10 M.Hamrud    Minimisation parallelized
!        Modified 97-05    by R. Randriamampianina 3DVAR ALADIN
!        Modified : 99-08-02 M.Fisher    Move M1QN3 stuff to SAVHESS
!        Modified : 00-08-09 Y.Tremolet  Cleaning
!        Modified : 2001-02-12 M. Fisher Optional argument CDFILE
!        Modified : 02-08-06 Y.Tremolet  Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN, NINTLEN
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS

TYPE(control_vector), INTENT(IN) :: PVAZX
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILE

END SUBROUTINE SAVMINI
