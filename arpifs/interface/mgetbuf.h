      FUNCTION MGETBUF(KPCT,KUSE,KBUFP,KBUFS,KLOCK,KEVENT,LDMLTSK
     &                ,LDNEWB)
#ifdef DOC

!**** *MGETBUF* - Find the buffer containing a specific packet

!     Purpose.
!     --------
!        To find a buffer for a pacjet KPCT. If the packet does not
!        have a buffer allocated to it, the function searches for a
!        free buffer and allocates to the packet. It then also sets
!        the number of times the buffer will be used before it can be
!        relaesed again (KUSE)

!**   Interface.
!     ----------
!        *IBUF=MGETBUF(...)*


!        Explicit arguments :  KPCT    - packet number
!        -------------------   KUSE    - subsequent usage of packet
!                              KBUFP   - buffer pointer
!                              KBUFS   - number of buffers
!                              KLOCK   - multitasking lock
!                              KEVENT  - event flag for buffer
!                              LDMLTSK - multitasking or not
!                              LDNEWB  - switch telling if it is a new buffer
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
!        M.Hamrud : 94-12-18 Event logic changed (advice from Cray)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      INTEGER,INTENT (IN)    :: KPCT,KBUFS,KUSE
      INTEGER,INTENT (INOUT) :: KLOCK,KEVENT
      INTEGER,INTENT (INOUT) :: KBUFP(:,:)
      LOGICAL,INTENT (IN)    :: LDMLTSK
      LOGICAL,INTENT (OUT)   :: LDNEWB
      END FUNCTION MGETBUF
