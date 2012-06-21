      FUNCTION MFINDBUF(KPCT,KBUFP,KBUFS)

      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *MFINDBUF* - Find the buffer containing a specific packet

!     Purpose.
!     --------
!        To find the buffer containing packet KPCT.

!**   Interface.
!     ----------
!        *IBUF=MFINdBUF(...)*


!        Explicit arguments :  KPCT    - packet number
!        -------------------
!                              KBUFP   - buffer pointer array
!                              KBUFS   - number of buffers
!                              IBUF    - buffer number

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-01

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN) :: KPCT,KBUFS
      INTEGER,INTENT(IN) :: KBUFP(:,:)
      END FUNCTION MFINDBUF
