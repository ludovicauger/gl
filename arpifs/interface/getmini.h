SUBROUTINE GETMINI (PVAZX, CDFILE, KDIM)

!***  *GETMINI* get starting point of minimisation.

!**   Purpose.
!     --------
!     this routine reads in the control variable.

!**   Interface.
!     *CALL* *GETMINI* from CVA1

!        Explicit arguments :
!        --------------------
!        PVAZX  : control variable
!        CDFILE : file name (optional)
!        KDIM   : dimension of vector to be read (optional)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-10-11 by F.Rabier  : do not use MIO if not on Cray
!        Modified 96-10-15 by F.Rabier  : move read tbmin to suhess
!        Modified 98-01-10 by M.Hamrud  : Minimisation parallelized
!        Modified 00-08-09 by Y.Tremolet: Cleaning
!        Modified 01-02-07 by M.Fisher  : Combine GETMINC and GETMINI
!        Modified 01-02-12 by M.Fisher  : Arguments PVAZX, CDFILE and KDIM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF   ,LMULTINC
USE YOMCVA   , ONLY : NVADIM
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN
USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
USE YOMRINC  , ONLY : NTLPEC2G ,NTLVADIM
USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE

TYPE (DISTRIBUTED_VECTOR), INTENT(INOUT) :: PVAZX
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILE
INTEGER_M, OPTIONAL, INTENT(IN) :: KDIM

END SUBROUTINE GETMINI
