      FUNCTION MDONEBUF(KPCT,KBUFP,KBUFS,KLOCK,KEVENT,LDMLTSK)
#ifdef DOC

!**** *MDONEBUF* - Indicate that the buffer containing KPCT has been used

!     Purpose.
!     --------
!        To find a buffer for a pacjet KPCT. If the packet does not
!        packet KPCT. When the usage counter reaches zero the buffer
!        is free  to be re-used (see MGETBUF).

!**   Interface.
!     ----------
!        *IDONE=MDONEBUF(...)*


!        Explicit arguments :  KPCT    - packet number
!        -------------------
!                              KBUFP   - buffer pointer
!                              KBUFS   - number of buffers
!                              KLOCK   - multitasking lock
!                              KEVENT  - event flag for buffer
!                              LDMLTSK - multitasking or not
!                              IDONE   - remaining usage

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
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
!        D.Dent   : 92-06-25  event logic added
!        M.Hamrud : 94-12-18  event logic changed (advice from CRAY)

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER MDONEBUF

      INTEGER,INTENT (IN)    :: KPCT,KBUFS
      INTEGER,INTENT (INOUT) :: KLOCK,KEVENT
      INTEGER,INTENT (INOUT) :: KBUFP(2,KBUFS)
      LOGICAL,INTENT (IN)    :: LDMLTSK
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------


!*       1.    DECREMENT USAGE COUNTER.
!              ------------------------

      DO JBUF=1,KBUFS
        IF(KBUFP(1,JBUF).EQ.KPCT) THEN
          IF(LDMLTSK) THEN
            CALL LOCKON(KLOCK)
            IDONE=KBUFP(2,JBUF)
            IDONE=IDONE-1
            KBUFP(2,JBUF)=IDONE
            IF(IDONE.EQ.0) THEN
              CALL EVPOST(KEVENT)
            ENDIF
            CALL LOCKOFF(KLOCK)
          ELSE
            IDONE=KBUFP(2,JBUF)
            IDONE=IDONE-1
            KBUFP(2,JBUF)=IDONE
          ENDIF
          GO TO 104
        ENDIF
      ENDDO
      IDONE=-999
 104  CONTINUE
      MDONEBUF=IDONE

!     ------------------------------------------------------------------

      RETURN
      END FUNCTION MDONEBUF




