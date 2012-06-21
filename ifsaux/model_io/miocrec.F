      SUBROUTINE MIOCREC( KU, KRECU, KRECO, KRECS,
     +                    KCOMNS, KCOMSI, KCOMSL, KCOMBS ,KRECOFFS)
C
C**** *MIOCREC*   -  SUPPLY RECORD INFORMATION
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL SUPPLY RECORD INFORMATION FOR A DATASET ALREADY OPENED
C     BY  *CALL MIOOPEN*
C     BUFFER DESCRIPTIONS MUST BE SUPPLIED BY *CALL MIOBUFR*.
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOCREC(KU,KRECU,KRECO,KCOMNS,KCOMSI,KCOMSL,KCOMBS,
C                       KRECOFFS)
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KRECU*   -  NO OF REFERENCES (OR USERS) FOR EACH RECORD
C                        *KRECU* MAY BE A SCALAR SET TO *-N*
C                        IF ALL RECORDS HAVE A CONSTANT REFERENCE OF *N*
C                        OR      MAY BE A SCALAR SET TO *0*
C                        IF ALL RECORDS HAVE A CONSTANT REFERENCE OF *0*
C           *KRECO*   -  ORDER IN WHICH RECORDS ARE TO BE READ
C                        *KRECO* MAY BE A SCALAR SET TO *-1*
C                                IF RECORDS ARE READ SEQUENTIALLY
C                                OR *0* TO INHIBIT READ AHEAD
C           *KRECS*   -  NUMBER OF RECORDS TO BE READ OR WRITTEN
C                        IF *0* *KMAXRECS* IS USED
C          *KCOMNS*   -  NUMBER OF SEGMENTS IN COMPOUND REQUEST
C          *KCOMSI*   -  SKIP INTERVAL BETWEEN SEGMENTS IN COMPOUND REQUEST
C          *KCOMSL*   -  LENGTH OF SEGMENT  IN COMPOUND REQUEST
C          *KCOMBS*   -  BUFFER SKIP INTERVAL BETWEEN SEGMENTS
C                        IN COMPOUND REQUEST
C          *KRECOFFS*-  OFFSET FROM START OF FILE TO FIRST RECORD
C     METHOD.
C     -------
C              VALUES SUPPLIED ARE INSERTED INTO THE TABLES.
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
      DIMENSION KRECU(*),KRECO(*)
C
C     -------------------------------------------------------------------
C
C*       1.   RESET TABLES.
C             ----- -------
C
 100  CONTINUE
C
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         WRITE(*,9902) KU,NIO_TABLE_ENTRIES
9902     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
      IPTURECS = NIO_URECS_ADDRESS(KU)
      IPTORECS = NIO_ORECS_ADDRESS(KU)
      IPTCOUNT = NIO_COUNT_ADDRESS(KU)
C
      NIOCOMN (KU)=KCOMNS
      NIOCOMSZ(KU)=NIO_BUFFER_LENGTH(KU)/KCOMNS
      NIOCOMSK(KU)=KCOMSI
      NIOBUFST(KU)=KCOMBS
      NIOOFFS (KU)=KRECOFFS
      NIORECL (KU)=KCOMSL
C
      IF(KRECS.EQ.0) THEN
         IMXRECS=NIOMXREC(KU)
      ELSEIF(KRECS.LE.NIOMXREC(KU)) THEN
         IMXRECS=KRECS
      ELSE
         WRITE(*,9904) KU,KRECS,NIOMXREC(KU)
9904     FORMAT('0**** MIOCREC : DATASET REFERENCE ',I8,' ****'/
     +          '0**** NUMBER OF RECORDS',I8,' EXCEEDS MAX ',I8////)
         CALL ABORT
      ENDIF
C
      CALL RESETI(NIORECU,NIOMXREC(KU),0)
      CALL RESETI(NIORECO,NIOMXREC(KU),0)
C
      IF(KRECU(1).LT.0) THEN
         DO 150 JL=1,IMXRECS
         NIORECU(JL)=-KRECU(1)
150      CONTINUE
      ELSE IF(KRECU(1).EQ.0) THEN
         DO 160 JL=1,IMXRECS
         NIORECU(JL)= 0
160      CONTINUE
      ELSE
         DO 170 JL=1,IMXRECS
         NIORECU(JL)= KRECU(JL)
170      CONTINUE
      ENDIF
      IF(.NOT.LNOIO(KU)) THEN
         IF(KRECO(1).LT.0) THEN
            LAIO(KU)=.TRUE.
            DO 180 JL=1,IMXRECS
            NIORECO(JL)=JL
180        CONTINUE
         ELSE IF(KRECO(1).EQ.0) THEN
            LAIO(KU)=.FALSE.
         ELSE
            LAIO(KU)=.TRUE.
            DO 190 JL=1,IMXRECS
            NIORECO(JL)= KRECO(JL)
190         CONTINUE
         ENDIF
      ENDIF
      NIORDST(KU)=0
C
      CALL RESETI(NIOCOUNT,JPIOTSKS*NIOMXREC(KU),0)
C
      NIODN_STATUS(KU)=NIODN_STATUS(KU)+1
C
C     -------------------------------------------------------------------
C
      RETURN
      END
