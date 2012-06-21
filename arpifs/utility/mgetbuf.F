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

      INTEGER MGETBUF

      INTEGER,INTENT (IN)    :: KPCT,KBUFS,KUSE
      INTEGER,INTENT (INOUT) :: KLOCK,KEVENT
      INTEGER,INTENT (INOUT) :: KBUFP(2,KBUFS)
      LOGICAL,INTENT (IN)    :: LDMLTSK
      LOGICAL,INTENT (OUT)   :: LDNEWB
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    SEARCH FOR ALREADY ALLOCATED BUFFER
!              -----------------------------------

 100  CONTINUE
      IF(LDMLTSK) THEN
        CALL LOCKON(KLOCK)
      ENDIF
      LDNEWB=.TRUE.
      DO JBUF=1,KBUFS
        IF(KBUFP(1,JBUF).EQ.KPCT) THEN
          IBUF=JBUF
          LDNEWB=.FALSE.
          GO TO 300
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       2.    ALLOCATE NEW BUFFER TO PACKET.
!              ------------------------------


      DO JBUF=1,KBUFS

!*       2.1   FIND FREE BUFFER
        IF(KBUFP(2,JBUF).EQ.0) THEN

!*       2.2   ALLOCATE BUFFER, SET USAGE
          KBUFP(1,JBUF)=KPCT
          KBUFP(2,JBUF)=KUSE
          IBUF=JBUF
          GO TO 300
        ENDIF
      ENDDO

! *      2.3   NO FREE BUFFER AVAILABLE, WAIT EVENT
      IF(LDMLTSK) THEN
        CALL LOCKOFF(KLOCK)
        CALL EVWAIT(KEVENT)
        GO TO 100
      ELSE
        PRINT *,' KPCT=',KPCT,' KBUFS=',KBUFS
        PRINT *,' KBUFP=',(KBUFP(1,J),KBUFP(2,J),J=1,KBUFS)
        CALL ABOR1('MGETBUF: ABOR1 CALLED')
      ENDIF

!     ------------------------------------------------------------------

!*       3.    RETURN BUFFER NUMBER.
!              ---------------------

 300  CONTINUE

! *      3.02  CHECK IF THIS IS THE LAST FREE BUFFER
!              IF SO, THEN CLEAR EVENT
      IF(LDMLTSK) THEN
        DO JBUF=1,KBUFS
          IF(KBUFP(2,JBUF).EQ.0) GOTO 305
        ENDDO
        CALL EVCLEAR(KEVENT)
 305    CONTINUE
        CALL LOCKOFF(KLOCK)
      ENDIF

      MGETBUF=IBUF

!     ------------------------------------------------------------------

      RETURN
      END FUNCTION MGETBUF


