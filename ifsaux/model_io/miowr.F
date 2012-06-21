      SUBROUTINE MIOWR( KU , KBUF , KADD , KREC ,KLEN )
C
C**** *MIOWR*   -  WRITE RECORD FROM BUFFER TO RECORD
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL WRITE A RECORD TO A DATASET FROM A SPECIFIC BUFFER
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOWR(KU,KBUF,KADD,KREC,KLEN)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KBUF*    -  BUFFER INDEX CONTAINING DATA TO BE WRITTEN
C                     -  OR BUFFER ADDRESS IF *MIOWR* HAS 4 ARGUMENTS
C           *KADD*    -  Record address in file
C           *KREC*    -  RECORD NUMBER TO BE WRITTEN
C           *KLEN*    -  RECORD LENGTH TO BE WRITTEN
C
C     METHOD.
C     -------
C              INITIATE WRITE REQUEST FROM BUFFER TO RECORD
C
C     EXTERNALS.
C     ----------
C
C      *AQWRITE*  -  ASYNCHRONOUS QUEUED I/O WRITE OPERATION
C      *AQWRITEC* -  ASYNCHRONOUS QUEUED I/O COMPOUND WRITE OPERATION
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
C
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
      IMAX  =1 000 000
      IQUEUE=0
      IBLOCKS=(KLEN-1)/JPSECSIZ+1
      IBLKNUM=KADD/JPSECSIZ
      IF(IBLOCKS.LE.0   .OR.IBLKNUM.LT.0     .OR.
     +   IBLOCKS.GT.IMAX.OR.IBLKNUM.GT.IMAX) THEN
         WRITE(*,9901) KU,KLEN,KADD
9901     FORMAT('0**** MIOWR : DATASET REFERENCE ',I8,'  ****'/
     +          '0**** BAD PARAMETERS : LENGTH,ADDRESS ',2I8///)
         CALL ABORT
      ENDIF
      LTRACE =LTR(KU)
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
      IBUF=LOC(KBUF)
C
C
C*       2.   START WRITE OPERATION
C             ----- ----- ---------
C
 200  CONTINUE
C
      IPTAQTAB = NIO_AQTAB_ADDRESS(KU)
      IF(LRAW(KU).AND.NIOCOMN(KU).EQ.0) THEN
         CALL AQWRITE(NIOAQTAB,KBUF,IBLKNUM,IBLOCKS,
     +                KREC,IQUEUE,ISTATUS)
         IF(LTRACE) PRINT *,' MIOWR  : ',YDN,IT,' AQWRITE FOR RECORD ',
     +             KREC,' FROM ADDRESS ',IBUF,' (',IBLKNUM,IBLOCKS,')'
C
         IF(ISTATUS.NE.0.AND.LTRACE) THEN
            PRINT *,' MIOWR  : ',YDN,IT,' AQWRITE STATUS ',ISTATUS,
     +              ' (',KREC,IBUF,IBLKNUM,IBLOCKS,')'
         ENDIF
      ELSE IF(LRAW(KU).AND.NIOCOMN(KU).GT.0) THEN
         IMSTRIDE=NIOBUFST(KU)
         IDSTRIDE=NIOCOMSK(KU)/JPSECSIZ
      INCS=NIOCOMN(KU)-1
         IF(LIO_INDEX(KU))
     +      CALL MIOMODC(KU,IBUF,IBLKNUM,IBLOCKS,INCS,IMSTRIDE,IDSTRIDE)
         CALL AQWRITEC(NIOAQTAB,JBUF,IMSTRIDE,
     +                IBLKNUM,IBLOCKS,IDSTRIDE,INCS,
     +                KREC,IQUEUE,ISTATUS)
         IF(LTRACE) PRINT *,' MIOWR  : ',YDN,IT,' AQWRITEC FOR RECORD ',
     +              KREC,' FROM ADDRESS ',IBUF,
     +              ' (',IBLKNUM,IBLOCKS,IMSTRIDE,IDSTRIDE,INCS,')'
C
         IF(ISTATUS.NE.0.AND.LTRACE) THEN
            PRINT *,' MIOWR  : ',YDN,IT,' AQWRITEC STATUS ',ISTATUS,
     +              ' (',KREC,IBUF,IBLKNUM,IBLOCKS,')'
         ENDIF
      ELSE IF(LBLOCKED(KU)) THEN
         IF(KREC.EQ.1) REWIND NIODN(KU)
         BUFFER OUT (NIODN(KU),0) (KBUF(1),KBUF(KLEN))
      ENDIF
C
C     -------------------------------------------------------------------
C
      RETURN
      END
