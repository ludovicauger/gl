SUBROUTINE TRLTOM(PFBUF,PFBUF_IN,KFBUFL,KSTA,KFIELD)

!**** *trltom * - transposition in Fourierspace

!     Purpose.
!     --------
!              Transpose Fourier coefficients from partitioning
!              over latitudes to partitioning over wave numbers
!              This is done between inverse Legendre Transform
!              and inverse FFT.
!              This is the inverse routine of TRMTOL.

!**   Interface.
!     ----------
!        *call* *trltom(...)*

!        Explicit arguments : PFBUF  - Fourier coefficient buffer. It is
!        --------------------          used for both input and output.
!                                      KSTA 
!                             KFBUFL - Dimension of PFBUF
!                             KSTA   - Start address of data sent to/
!                                      received from other PE's
!                             KFIELD - Number of fields communicated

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified : 97-06-18 G. Mozdzynski - control MPI mailbox use
!                                            (NCOMBFLEN) for nphase.eq.1
!        Modified : 99-05-28  D.Salmond - Optimise copies. 
!        Modified : 00-02-02  M.Hamrud  - Remove NPHASE
!        Modified : 00-09-01  D.Dent    - MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LFAST
USE YOMMP    , ONLY : NPRCIDS  ,MYSETW   ,MYSETV, NCOMBFLEN, &
                    & MP_TYPE  ,LIMP
USE YOMTAG   , ONLY : MTAGLM
USE YOMMPI   , ONLY : MREALT
USE YOMGT0B  , ONLY : MSTABF   ,NLTSGTB  ,NLTSFTB
USE MPL_MODULE

IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KFBUFL,KFIELD
INTEGER_M,INTENT(IN)  :: KSTA (1:NPRTRW+1)
REAL_B   ,INTENT(INOUT)  :: PFBUF(:)
REAL_B   ,INTENT(INOUT)  :: PFBUF_IN(:)
END SUBROUTINE TRLTOM
