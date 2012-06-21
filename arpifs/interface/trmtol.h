SUBROUTINE TRMTOL(PFBUF,PFBUF_IN,KFBUF,KSTA,KFIELD)

!**** *trmtol * - transposition in Fourier space

!     Purpose.
!     --------
!              Transpose Fourier buffer data from partitioning
!              over wave numbers to partitioning over latitudes.
!              It is called between direct FFT and direct Legendre 
!              transform.
!              This routine is the inverse of TRLTOM.


!**   Interface.
!     ----------
!        *call* *trmtol(...)*

!        Explicit arguments : PFBUF  - Fourier coefficient buffer. It is
!        --------------------          used for both input and output.
!                                      KSTA
!                             KFBUF  - Dimension of PFBUF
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
!        Modified : 97-06-17 G. Mozdzynski - control MPI mailbox use
!                                            (NCOMBFLEN) for nphase.eq.1
!        Modified : 99-05-28  D.Salmond - Optimise copies. 
!        Modified : 00-02-02  M.Hamrud  - Remove NPHASE
!        Modified : 00-09-01  D.Dent    - MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LFAST
USE YOMMP    , ONLY : NPRCIDS  ,MYSETW   ,MYSETV,NCOMBFLEN, &
                    & MP_TYPE  ,LIMP
USE YOMTAG   , ONLY : MTAGML
USE YOMMPI   , ONLY : MREALT
USE YOMGT0B  , ONLY : MSTABF   ,NLTSGTB  ,NLTSFTB
USE MPL_MODULE


IMPLICIT NONE


INTEGER_M,INTENT(IN)    :: KFBUF,KFIELD
INTEGER_M,INTENT(IN)    :: KSTA (1:NPRTRW+1)
REAL_B   ,INTENT(INOUT) :: PFBUF(:)
REAL_B   ,INTENT(INOUT) :: PFBUF_IN(:)
END SUBROUTINE TRMTOL
