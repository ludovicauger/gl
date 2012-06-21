      SUBROUTINE MIOMODC( KU, KBUFPT, KFILEADD, KBLOCKS, KINCS,
     +                    KMSTRIDE, KDSTRIDE )
C
C**** MIOMODC   - modify compound I/O request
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
C         CALL MIOMODC(KU,KBUFPT,KFILEADD,KBLOCKS,KINCS,KMSTRIDE,KDSTRIDE)
C
C
C          Input:
C
C           KU      -  File reference as supplied by MIOOPEN
C           KBUFPT  -  Pointer to memory buffer address to receive record
C           KFILEADD-  Address of starting block on file (in sectors)
C           KBLOCKS -  Length of segment                 (in sectors)
C           KINCS   -  NUMBER OF INCREMENTS-1 FOR COMPOUND I/O
C           KMSTRIDE-  Memory stride through KBUF for compound I/O
C           KDSTRIDE-  Disk  stride through file for compound I/O
C
C          Output:
C
C           KBUFPT  -  Pointer modified to allow for revised KFILEADD
C           KFILEADD-  Revised file position
C           KINCS   -  REVISED INCREMENT COUNT-1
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
C      LIOINDUP   -  Look up index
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
#include "paramio.h"
#include "comiodbg.h"
#include "comiotab.h"
C
      CHARACTER YDN*8
      LOGICAL LIOINDUP
      INTEGER TSKVALUE

C     -------------------------------------------------------------------
C
C*       0.   Check arguments.
C             ----------------
C
 10   CONTINUE
C
      LTRACE=LTR(KU)
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
C
      IF(.NOT.LIO_INDEX(KU)) THEN
         YDN=CDN(KU)
         WRITE(*,9911) YDN
9911     FORMAT('0**** FILE ',A8/
     +          '0**** HAS NOT BEEN OPENED WITH AN INDEX ****')
         CALL ABORT
      ENDIF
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
      IPTINDEX = NIO_INDEX_ADDRESS(KU)
      IOFFSET  = NIOOFFS(KU)
      IBASE    = NIOINDEX(1,1)+IOFFSET
      ISEGLEN  = KBLOCKS *JPSECSIZ
      IDSTRIDE = KDSTRIDE*JPSECSIZ
      INCE =0
      INCS =0
      ITINCS=KINCS+1
C
C          Search forwards from first increment
      DO 120 JI=1,ITINCS/2
C          for each increment of the compound I/O request,
C          the data must 'exist' according to the record lengths in the index
C
      IFILEADD=(KFILEADD+(JI-1)*KDSTRIDE)*JPSECSIZ
C
      IF(LIOINDUP(NIOINDEX,NIOMXREC(KU),IFILEADD,ISEGLEN)) THEN
C              this block exists according to the index
         GO TO 130
      ELSE
C              this block does not exist according to the index
         INCS=INCS+1
      ENDIF
 120  CONTINUE
C
 130  CONTINUE
C
C          Search backwardsfrom last  increment
      DO 140 JI=ITINCS,ITINCS/2,-1
C          for each increment of the compound I/O request,
C          the data must 'exist' according to the record lengths in the index
C
      IFILEADD=(KFILEADD+(JI-1)*KDSTRIDE)*JPSECSIZ
C
      IF(LIOINDUP(NIOINDEX,NIOMXREC(KU),IFILEADD,ISEGLEN)) THEN
C              this block exists according to the index
         GO TO 150
      ELSE
C              this block does not exist according to the index
         INCE=INCE+1
      ENDIF
 140  CONTINUE
C
 150  CONTINUE
C
C          2.      MODIFY I/O REQUEST PARAMETERS
C                  ------ --- ------- ----------
C
 200  CONTINUE
C
      KINCS   =ITINCS-INCS-INCE-1
      KFILEADD=KFILEADD+INCS*KDSTRIDE
      KBUFPT  =KBUFPT  +INCS*KMSTRIDE
C
C     -------------------------------------------------------------------
C
      RETURN
      END
