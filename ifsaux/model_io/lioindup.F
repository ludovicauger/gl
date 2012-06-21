      LOGICAL FUNCTION LIOINDUP( KINDEX, KINDLEN, KFILEADD, KSEGLEN )
C
C**** LIOINDUP   - modify compound I/O request
C
C        *DAVID *DENT        *ECMWF*       31/07/91
C
C     PURPOSE.
C     --------
C     This routine is used to reduce where possible the quantity of I/O
C     in a compound read or write.
C     This is done by increasing the starting file address and/or reducing
C     the number of increments making up a compound I/O request.
C     To compensate, the buffer memory start address is adjusted
C     so that the data is read/written to/from the same memory locations
C     as for a full compound I/O request.
C     The file must already have been opened by MIOOPEN.
C
C**   INTERFACE.
C     ----------
C
C         CALL LIOINDUP(KU,KBUFPT,KFILEADD,KBLOCKS,KINCS,KMSTRIDE,KDSTRIDE)
C
C
C          Input:
C
C           KU      -  File reference as supplied by MIOOPEN
C           KBUFPT  -  Pointer to memory buffer address to receive record
C           KFILEADD-  Address of starting block on file (in sectors)
C           KBLOCKS -  Length of segment                 (in sectors)
C           KINCS   -  Number of increments for compound I/O
C           KMSTRIDE-  Memory stride through KBUF for compound I/O
C           KDSTRIDE-  Disk  stride through file for compound I/O
C
C          Output:
C
C           KBUFPT  -  Pointer modified to allow for revised KFILEADD
C           KFILEADD-  Revised file position
C           KINCS   -  Revised increment count
C
C     METHOD.
C     -------
C
C              Modify file address, number of increments and memory
C              buffer address according to record addresses and
C              lengths recorded in file index.
C              Index searching begins at the record whose address is
C              the address of the first record + the offset displacement.
C
C     EXTERNALS.
C     ----------
C
C      ABORT      -  Force abnormal termination
C
C     REFERENCE.
C     ----------
C
C     MODIFICATIONS.
C     --------------
C
C
C------------------------------------------------------------------------
C
      DIMENSION KINDEX(2,*)
C
C     -------------------------------------------------------------------
C
C*       0.   Check arguments.
C             ----------------
C
 10   CONTINUE
C
C     -------------------------------------------------------------------
C
C*       1.   SEARCH INDEX
C             ------ -----
C
 100  CONTINUE
C
C*       1.1  Check index entries
C
 110  CONTINUE
C
      DO 120 JR=1,KINDLEN
      IADD=KINDEX(1,JR)
      ILEN=KINDEX(2,JR)
      IF((KFILEADD.GE.IADD.AND.KFILEADD.LT.IADD+ILEN).OR.
     +      (KFILEADD+KSEGLEN-1.GE.IADD.AND.
     +       KFILEADD+KSEGLEN-1.LT.IADD+ILEN)) THEN
         LIOINDUP=.TRUE.
         GO TO 900
      ENDIF
 120  CONTINUE
C
C              this block does not exist according to the index
      LIOINDUP=.FALSE.
C
 900  CONTINUE
C
C     -------------------------------------------------------------------
C
      RETURN
      END
