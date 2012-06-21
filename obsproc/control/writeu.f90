      SUBROUTINE WRITEU(KUNIT,PBUF,KLEN,KREC,KRECLT,KTBLEN,
     &                  KNUMDD,KDDLEN                      )

!**** SUBROUTINE WRITEU - WRITE RECORD TO UNBLOCKED FILE

!        D. VASILJEVIC   ECMWF     20/8/84

!     PURPOSE
!     -------

!        WRITE A RECORD TO AN UNBLOCKED FILE

!**   INTERFACE
!     ---------

!        CALL WRITEUB(KUNIT,PBUF,KLEN,KREC,KRECLT,KTBLN,KNUMDD,KLENDD)

!     WHERE KUNIT   = I/O DEVICE NUMBER
!           PBUF    = ADDRESS OF WRITE
!           KLEN    = RECORD LENGTH
!           KREC    = FILE INFORMATION TABLE (LENGTHS OF RECORDS)
!                     ENTRY OR DDR NUMBER, IF KNUMDD=0
!           KRECLT  = FILE INFORMATION TABLE (LENGTHS OF RECORDS)
!           KTBLEN  = LENGTH OF THE TABLE
!           KNUMDD  = NUMBER OF DDR'S BEFORE FIRST DATA RECORD, OR 0
!                     IF THIS RECORD IS A DDR
!           KDDLEN  = MAX DDR LENGTH

!     RESULT
!     ------

!        RECORD KREC IS WRITTEN TO THE ARRAY PBUF(KLEN)

!     METHOD
!     ------

!        KNUMDD IS INSPECTED TO SEE IF THE RECORD IS A DDR OR A DATA
!     RECORD. SETPOS IS CALLED TO POSITION THE FILE AT THE BEGINNING
!     OF THE RECORD. THE WRITE IS THEN INITIATED BY A CALL TO BUFFER
!     OUT.

!     EXTERNALS
!     ---------

!        SETPOS - POSITION FILE (CRAY SYSTEM ROUTINE)

!-----------------------------------------------------------------------

      DIMENSION PBUF(KLEN),KRECLT(KTBLEN)

!-----------------------------------------------------------------------

!*       1.       WRITE UNBLOCKED FILE
!                 --------------------

#ifdef CRAY

!*          1.1   POSITION FILE AT START OF DDR (IF KNUMDD=0) OR
!                 AT START OF DATA RECORD
      IF (KNUMDD.EQ.0) THEN
        IPOS=(KREC-1)*KDDLEN
      ELSE
        IDATLN   =   0
        DO JLEN   =   2,KREC
          IDATLN  =    IDATLN + KRECLT(JLEN-1)
        ENDDO
        IPOS=KNUMDD*KDDLEN+IDATLN
      ENDIF
      CALL SETPOS(KUNIT,IPOS)

!*          1.2   WRITE RECORD
      BUFFER OUT(KUNIT,1) (PBUF(1),PBUF(KLEN))
#endif

      RETURN
      END SUBROUTINE WRITEU


