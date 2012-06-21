      SUBROUTINE MIOWRITE( KU , KREC , KLEN , KB , HSTATUS )
C
C**** *MIOWRITE*   -  write a record
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     Its options include:
C     (a) FLAG FOR WRITING A BUFFER CONTAINING THE GIVEN RECORD
C         A SUBSEQUENT CALL TO *MIOWORK* WILL INITIATE THE WRITE.
C     (b) Initiate the write request.
C     (c) Wait for completion of the write operation.
C
C**   INTERFACE.
C     ----------
C
C          CALL MIOWRITE(KU,KREC,KLEN,KB,HSTATUS)
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KREC*    -  RECORD NUMBER TO BE WRITTEN
C           *KLEN*    -  > 0 : Record length to be written
C                        = 0 : Record length is obtained from index entry
C           *KB*      -  > 0 : Buffer address containing data
C                        = 0 : Data is contained in an MIO buffer.
C                              Buffer number is returned on exit.
C           *HSTATUS*    = 'FLAG'   FLAG BUFFER FOR WRITING
C                               I/O IS INITIALISED BY SUBSEQUENT MIO OPERATION
C                        = 'WAIT'   I/O IS COMPLETE BEFORE RETURN FROM MIOWRITE
C                        = 'NOWAIT' I/O IS ASYNCHRONOUS
C                                 USE MIOWAIT(.......) TO CHECK COMPLETIONN

C     METHOD.
C     -------
C              (A) SEARCH BUFFERS FOR RECORD NUMBER
C              (B) FLAG WRITE REQUEST.
C
C     EXTERNALS.
C     ----------
C
C      *MIOWORK*  -  INITIATE WRITE
C      *ISRCHEQ*  -  CRAY LIBRARY FUNCTION, TABLE LOOKUP.
C      *TSKVALUE*  - MULTITASKING TASK NUMBER
C      *LOCKON*    - MULTITASKING LOCK ON
C      *LOCKOFF*   - MULTITASKING LOCK OFF
C
C     REFERENCE.
C     ----------
C                     NONE.
C
C     MODIFICATIONS.
C     --------------
C
C      Version 2 ( September 1990 ) : substantial rewrite
C
C------------------------------------------------------------------------
C
#include "paramio.h"
#include "comiodbg.h"
#include "comiotab.h"
C
      INTEGER TSKVALUE
      CHARACTER*(*) HSTATUS
      CHARACTER*8 YDN
      POINTER (IPTBUF,IBUF(1))
C
C     -------------------------------------------------------------------
C
C*       1.   CHECK PARAMETERS.
C             ----- -----------
C
 100  CONTINUE
C
      IF(NIODN_STATUS(KU).LT.3) THEN
         WRITE(*,9909) NIODN(KU)
9909     FORMAT('0**** DATASET ',A8,
     +          ' BUFFERS OR RECORDS HAVE NOT BEEN INITIALISED ****',//)
         CALL ABORT
      ENDIF
C
      LTRACE=LTR(KU)
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         WRITE(*,9901) KU,NIO_TABLE_ENTRIES
9901     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
C
      IF(LTRACE.AND.(KREC.LE.0.OR.KREC.GT.NIOMXREC(KU))) THEN
         WRITE(*,9902) KREC,NIODN(KU),NIOMXREC(KU)
9902     FORMAT('0**** RECORD NUMBER ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT FOR DATASET ',A8,' IS ',I8////)
         CALL ABORT
      ENDIF
C
C        1.1     Check record length
C                ----- ------ ------
C
 110  CONTINUE
C
C          for compound I/O on an indexed file,
C          the index addresses apply to the simple I/O record structure
C          and must therefore be ignored at this point.
      IF(LIO_INDEX(KU).AND.NIOCOMN(KU).EQ.0) THEN
C
         IPTINDEX = NIO_INDEX_ADDRESS(KU)
         IF(KLEN.GT.0) THEN
            IRECL=(((KLEN-1)/512)+1)*512
            NIOINDEX(2,KREC)=IRECL
         ELSE
            IRECL   =NIOINDEX(2,KREC)
            IF(IRECL.LE.0) THEN
               IT=TSKVALUE()
               YDN=CDN(KU)
               WRITE(*,9903) YDN,IT,KREC,NIODN(KU)
9903        FORMAT('0MIOWRITE: ',A8,I2,' **** WARNING : RECORD NUMBER ',
     +          I8,' IS NOT IN INDEX FOR DATASET ',A8////)
               RETURN
            ENDIF
C
         ENDIF
C
C        1.2     Find new file address if necessary
C                ---- --- ---- ------- -- ---------
C
 120     CONTINUE
C
         IFILEADD=NIOINDEX(1,KREC)
         IF(IFILEADD.EQ.0) THEN
            IF(LIOLOCK(KU)) CALL LOCKON (NIOLOCK(KU))
            IFILEADD=NIO_FILE_ADDRESS(KU)
            NIO_FILE_ADDRESS(KU)=NIO_FILE_ADDRESS(KU)+IRECL
            IF(LIOLOCK(KU)) CALL LOCKOFF(NIOLOCK(KU))
            NIOINDEX(1,KREC)=IFILEADD
         ENDIF
C
      ELSE
C
         IF(KLEN.EQ.0) THEN
            IRECL = NIORECL(KU)
         ELSE IF(KLEN.LE.NIORECL(KU)) THEN
            IRECL=(((KLEN-1)/512)+1)*512
         ELSE
            WRITE(*,9904) KU,KLEN,NIORECL(KU)
9904       FORMAT('0**** DATASET REFERENCE ',I8,'  ****'/
     +          '0**** RECORD LENGTH ',I8,' GREATER THAN ',I8////)
            CALL ABORT
         ENDIF
C             if index exists, adjust compound start address by size of index
         IF(LIO_INDEX(KU)) THEN
            IPTINDEX = NIO_INDEX_BASE_ADDRESS(KU)
            IBASE = NIOINDEX(1,2)
         ELSE
            IBASE = 0
         ENDIF
         IFILEADD=NIOOFFS(KU)+(KREC-1)*NIORECL(KU)+IBASE
      ENDIF
C
C        1.3     Check location of data
C                ----- -------- -- ----
C
 130  CONTINUE
C
      IF(LIOLOCK(KU)) CALL LOCKON (NIOLOCK(KU))
C
      IF(KB.EQ.0) THEN
C
C     -------------------------------------------------------------------
C
C*          2.   Write from MIO buffer
C                -----  --- --- ------
C
 200     CONTINUE
C
C*          2.1  SEARCH BUFFERS FOR RECORD NUMBER
C
 210     CONTINUE
         IWRITE=ISRCHEQ(NIONUMB(KU),NIORECNO(1,KU),1,KREC)
         IF(IWRITE.LE.NIONUMB(KU)) THEN
C              *IWRITE* IS INDEX TO BUFFER CONTAINING RECORD *KREC*
            NIOBUFS(IWRITE,KU)=JPBSWR
            IF(HSTATUS.NE.'FLAG'.AND.HSTATUS.NE.'flag') THEN
C
C*          2.2  Initiate I/O
C
 220           CONTINUE
               CALL MIOWORK(KU)
            ENDIF
C
         ELSE
C              RECORD DOES NOT EXIST IN ANY BUFFER
            IF(LTRACE) THEN
               IT=TSKVALUE()
               YDN=CDN(KU)
            ENDIF
            WRITE(*,9905) YDN,IT,KREC,NIODN(KU)
9905        FORMAT('0MIOWRITE: ',A8,I2,' **** WARNING : RECORD NUMBER ',
     +             I8,' IS NOT IN BUFFERS FOR DATASET ',A8////)
         ENDIF
C
      ELSE
C
C*          3.   Write from Callers buffer
C                ----- ---- ------- ------
C
 300     CONTINUE
C
         IPTBUF=KB
         CALL MIOWR(KU,IBUF,IFILEADD,KREC,IRECL)
C
      ENDIF
C
      IF(LIOLOCK(KU)) CALL LOCKOFF(NIOLOCK(KU))
C
C*          4.   Wait for completion if requested
C                ---- --- ---------- -- ---------
C
 400  CONTINUE
C
      IF(HSTATUS.EQ.'WAIT'.OR.HSTATUS.EQ.'wait') THEN
         CALL MIOWAIT(KU)
      ENDIF
C
C     -------------------------------------------------------------------
C
      RETURN
      END
