      SUBROUTINE MIOBUFR( KU, KNUMB, KBUFAR, KBUFAW, KBUFLEN )
C
C**** *MIOBUFR*   -  SUPPLY BUFFER INFORMATION
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL SUPPLY BUFFER INFORMATION FOR A DATASET ALREADY OPENED
C     BY  *CALL MIOOPEN*
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOBUFR(KU,KNUMB,KBUFAR,KBUFAW,KBUFLEN)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KNUMB*   -  NUMBER OF BUFFERS ALLOCATED
C           *KBUFAR*  -  ADDRESS OF FIRST BUFFER FOR READING
C                     -  ADDRESS OF SECOND BUFFER * = KBUFAR+KBUFLEN *
C           *KBUFAW*  -  ADDRESS OF FIRST BUFFER FOR WRITING
C                        *KBUFAW* MAY BE = *KBUFAR*
C                        IF NO WRITE BUFFERS ARE NEEDED
C           *KBUFLEN* -  LENGTH OF EACH BUFFER
C
C     METHOD.
C     -------
C              VALUES SUPPLIED ARE INSERTED INTO THE TABLES.
C              READ AHEAD INVOKED IF REQUESTED.
C
C     EXTERNALS.
C     ----------
C             *MIOWORK* - START FILLING EMPTY BUFFERS
C             *LOCKON*  - MULTITASKING LOCK ON
C             *LOCKOFF* - MULTITASKING LOCK OFF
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
      DIMENSION KBUFAR(KNUMB),KBUFAW(KNUMB)
C
C     -------------------------------------------------------------------
C
C*       1.   RESET TABLES.
C             ----- -------
C
 100  CONTINUE
      IF(KNUMB.GT.JPMAXNB) THEN
         WRITE(*,9901) JPMAXNB
9901     FORMAT('0**** MAXIMUM NUMBER OF BUFFERS EXCEEDED ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         WRITE(*,9902) KU,NIO_TABLE_ENTRIES
9902     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
      NIONUMB (KU)=KNUMB
      IRBASE=LOC(KBUFAR)
      IWBASE=LOC(KBUFAW)
C
      NIO_BUFFER_LENGTH(KU)=KBUFLEN
C
      DO 150 JL=1,KNUMB
      NIOBUFAR(JL,KU)=IRBASE+(JL-1)*KBUFLEN
      NIOBUFAW(JL,KU)=IWBASE+(JL-1)*KBUFLEN
      NIOBUFS (JL,KU)=JPBSF
      NIORECNO(JL,KU)=0
      NIOLDN  (JL,KU)=0
150   CONTINUE
C
      NIODN_STATUS(KU)=NIODN_STATUS(KU)+1
C
C     -------------------------------------------------------------------
C
      RETURN
      END
