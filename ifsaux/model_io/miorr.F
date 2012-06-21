      SUBROUTINE MIORR( KU , KBUF , KADD , KLEN , KREC )
C
C**** *MIORR*   -  READ RECORD INTO A BUFFER
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL READ A RECORD INTO A SPECIFIC BUFFER
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIORR(KU,KBUF,KADD,KLEN,KREC)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KBUF*    -  Buffer address to receive data
C           *KADD*    -  File address of record
C           *KLEN*    -  Length of record to be read
C           *KREC*    -  Record number
C
C     METHOD.
C     -------
C              INITIATE READ REQUEST FROM RECORD TO BUFFER
C
C     EXTERNALS.
C     ----------
C
C      *AQREAD *  -  ASYNCHRONOUS QUEUED I/O READ OPERATION
C      *AQREADC*  -  ASYNCHRONOUS QUEUED I/O COMPOUND READ OPERATION
C      *TSKVALUE*  - RETURN CURRENT TASK NUMBER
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
      CHARACTER*8 YDN
      DIMENSION KBUF(KLEN)
      POINTER (IBUF,JBUF(KLEN))
C
C     -------------------------------------------------------------------
C
C*       1.   FIND RECORD ADDRESS AND LENGTH
C             ---- ------ ------- --- ------
C
 100  CONTINUE
C
      IQUEUE=0
      IBLOCKS=(KLEN-1)/JPSECSIZ+1
      IF(IBLOCKS*JPSECSIZ.NE.KLEN) THEN
         WRITE(*,9902) KU,KLEN
 9902    FORMAT('0**** MIORR : DATASET REFERENCE ',I8,'  ****'/
     +          '0**** BAD LENGTH REQUEST: ',I8///)
          CALL ABORT
      ENDIF
      IBLKNUM=KADD/JPSECSIZ
      IF(IBLOCKS.LE.0.OR.IBLKNUM.LT.0) THEN
         WRITE(*,9901) KU,KLEN,KADD
9901     FORMAT('0**** MIORR : DATASET REFERENCE ',I8,'  ****'/
     +          '0**** BAD PARAMETERS : LENGTH,ADDRESS ',2I8///)
         CALL ABORT
      ENDIF
      LTRACE=LTR(KU)
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
      IBUF=LOC(KBUF)
C
C
C*       2.   START READ OPERATION
C             ----- ---- ---------
C
 200  CONTINUE
C
      IPTAQTAB = NIO_AQTAB_ADDRESS(KU)
      IF(LRAW(KU).AND.NIOCOMN(KU).EQ.0) THEN
         CALL AQREAD (NIOAQTAB,KBUF,IBLKNUM,IBLOCKS,
     +                KREC,IQUEUE,ISTATUS)
         IF(LTRACE) PRINT *,' MIORR  : ',YDN,IT,' AQREAD FOR RECORD ',
     +              KREC,' INTO ADDRESS ',IBUF,'(',IBLKNUM,IBLOCKS,')'
C
         IF(ISTATUS.NE.0.AND.LTRACE) THEN
            PRINT *,' MIORR  : ',YDN,IT,' AQREAD STATUS ',ISTATUS,
     +              '(',KREC,IBUF,IBLKNUM,IBLOCKS,')'
         ENDIF
      ELSE IF(LRAW(KU).AND.NIOCOMN(KU).GT.0) THEN
         IMSTRIDE=NIOBUFST(KU)
         IDSTRIDE=NIOCOMSK(KU)/JPSECSIZ
      INCS=NIOCOMN(KU)-1
C
C           prevent going beyond end of file
C
            IF(LIO_INDEX(KU)) THEN
               IPTINDEX=NIO_INDEX_ADDRESS(KU)
               IBASE=NIOINDEX(1,2)
            ELSE
               IBASE=0
            ENDIF
            IF(IBLKNUM+IBLOCKS-NIOOFFS(KU)-IBASE.GT.IDSTRIDE)
     +                IBLOCKS=IDSTRIDE-IBLKNUM+NIOOFFS(KU)
         IF(LIO_INDEX(KU))
     +      CALL MIOMODC(KU,IBUF,IBLKNUM,IBLOCKS,INCS,IMSTRIDE,IDSTRIDE)
         CALL AQREADC(NIOAQTAB,JBUF,IMSTRIDE,
     +                IBLKNUM,IBLOCKS,IDSTRIDE,INCS,
     +                KREC,IQUEUE,ISTATUS)
         IF(LTRACE) PRINT *,' MIORR  : ',YDN,IT,' AQREADC FOR RECORD ',
     +              KREC,' INTO ADDRESS ',IBUF,
     +              '(',IBLKNUM,IBLOCKS,IMSTRIDE,IDSTRIDE,INCS,')'
C
         IF(ISTATUS.NE.0.AND.LTRACE) THEN
            PRINT *,' MIORR  : ',YDN,IT,' AQREADC STATUS ',ISTATUS,
     +              '(',KREC,IBUF,IBLKNUM,IBLOCKS,')'
         ENDIF
      ELSE IF(LBLOCKED(KU)) THEN
         IF(KREC.EQ.1) REWIND NIODN(KU)
         BUFFER IN (NIODN(KU),0) (KBUF(1),KBUF(KLEN))
      ENDIF
C
C     -------------------------------------------------------------------
C
      RETURN
      END
