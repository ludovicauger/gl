      SUBROUTINE MIOBLDIN( KU, KADDRESS, KRECLEN, KNUMREC, OINDEX )
C
C**** MIOBLDIN   - build index for existing file
C
C        *DAVID *DENT        *ECMWF*       14/05/91
C
C     PURPOSE.
C     --------
C     This routine is used to interface to the model IO package (MIO).
C     It will build a new index for an existing file.
C     The file must already have been opened by MIOOPEN.
C
C**   INTERFACE.
C     ----------
C
C         CALL MIOBLDIN(KU,KADDRESS,KRECLEN,KNUMREC,OINDEX)
C
C
C          Input:
C
C           KU      -  File reference as supplied by MIOOPEN
C           KADDRESS-  Starting addresses on file, one for each record
C           KRECLEN -  Record lengths     on file, one for each record
C           KNUMRECS-  Number of records in file
C           OINDEX  -  TRUE if index space exists on file
C
C     METHOD.
C     -------
C
C              Build index.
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
#include "paramio.h"
#include "comiodbg.h"
#include "comiotab.h"
C
      DIMENSION KADDRESS(*),KRECLEN(*)
      CHARACTER YDN*8
      INTEGER TSKVALUE
      LOGICAL OINDEX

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
      IF(KNUMREC.GT.NIOMXREC(KU)) THEN
         YDN=CDN(KU)
         WRITE(*,9910) YDN,NIOMXREC(KU)
9910     FORMAT('0**** FILE ',A8/
     +          '0**** MAXIMUM NUMBER OF RECORDS EXCEEDED ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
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
C*       1.   CREATE INDEX
C             ------ -----
C
 100  CONTINUE
C
      IF(OINDEX) THEN
C           take index length from index header set by MIOOPEN
C           all user supplied addresses are modified by this length
         IPTINDEX = NIO_INDEX_BASE_ADDRESS(KU)
         IBASE=NIOINDEX(2,1)
      ELSE
         IBASE=0
      ENDIF
C
      IMAXADD=0
      IPTINDEX = NIO_INDEX_ADDRESS(KU)
      DO 110 JR=1,KNUMREC
      IADDRESS=KADDRESS(JR)+IBASE
      IF(IMAXADD.LT.KADDRESS(JR)) IMAXADD=IADDRESS
      NIOINDEX(1,JR)=IADDRESS
      NIOINDEX(2,JR)=KRECLEN (JR)
 110  CONTINUE
C
      NIO_FILE_ADDRESS(KU)= IMAXADD
C
C     -------------------------------------------------------------------
C
      RETURN
      END
