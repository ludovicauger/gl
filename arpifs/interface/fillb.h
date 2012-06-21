      SUBROUTINE FILLB(KWRDS,PIN,PBUF,KBLEN,KSTA,KPACK,KEXPB)
#ifdef DOC

!**** *FILLB  *  - Pack or just copy into buffer

!     Purpose.
!     --------
!           Pack or just copy from array into user supplied buffer .
!           Update buffer pointer.

!**   Interface.
!     ----------
!        *CALL* *FILLB(...)*

!        Explicit arguments : KWRDS   - number of words to unpack (copy)
!        -------------------- PIN     - array containing unpacked data
!                             PBUF    - buffer containing (packed) data
!                             KBLEN   - length of PBUF
!                             KSTA    - start adress in buffer,
!                                       updated by routine
!                             KPACK   - packing factor (1 to 4)
!                             KEXPB   - number of bits for exponent in
!                                       packed data

!        Implicit arguments : None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  PACK21 - packs data packed 2 to 1 (Cray routine)
!     ----------  PACK31 - packs data packed 3 to 1 (Cray routine)
!                 PACK41 - packs data packed 4 to 1 (Cray routine)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-01-01
!        Modification : 93-06-01 M.Hamrud (comments added)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER, INTENT(IN)    :: KWRDS,KBLEN,KPACK,KEXPB
      REAL,    INTENT(IN)    :: PIN(KWRDS)
      REAL,    INTENT(OUT)   :: PBUF(:)
      INTEGER, INTENT(INOUT) :: KSTA
      END SUBROUTINE FILLB
