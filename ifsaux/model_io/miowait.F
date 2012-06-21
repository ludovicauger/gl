      SUBROUTINE MIOWAIT( KU, OLOCK )
C
C**** *MIOWAIT*   -  WAITS FOR COMPLETION OF ALL I/O
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL WAIT FOR COMPLETION OF ALL OUTSTANDING I/O
C     AND MARK THE TABLE ENTRIES APPROPRIATELY.
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOWAIT(KU,OLOCK)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *OLOCK*   -  OPTIONAL - LOGICAL=FALSE TO INHIBIT LOCKING
C
C     METHOD.
C     -------
C              CALLS *MIOWORK* TO INITIATE ANY OUTSTANDING WRITE REQUESTS
C              CALLS *AQWAIT*  TO COMPLETE I/O
C              CHECKS TABLE AND SETS I/O COMPLETE
C
C     EXTERNALS.
C     ----------
C             *MIOWORK*   - INITIATES OUTSTANDING REQUESTS
C             *AQWAIT*    - COMPLETES ALL I/O
C             *LENGTH*    - RETURN LENGTH OF RECORD READ
C             *TSKVALUE*  - RETURN CURRENT TASK NUMBER
C             *LOCKON*    - MULTITASKING LOCK ON
C             *LOCKOFF*   - MULTITASKING LOCK OFF
C
C     REFERENCE.
C     ----------
C      SEE THE AQIO MANUAL FOR DETAILS OF THE ASYNCHRONOUS
C      IO ROUTINES.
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
      LOGICAL OLOCK,LLOCK
      CHARACTER*8 YDN
C
C     -------------------------------------------------------------------
C
C*       1.   CHECK PARAMETERS.
C             ----- -----------
C
 100  CONTINUE
C
      LTRACE=LTR(KU)
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         WRITE(*,9902) KU,NIO_TABLE_ENTRIES
9902     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
      IF(NUMARG().EQ.1) THEN
         LLOCK=.TRUE.
      ELSE
         LLOCK=OLOCK
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       2.   INITIATE OUTSTANDING WRITE REQUESTS
C             -------- ----------- ----- --------
C
 200  CONTINUE
C
      IF(LIOLOCK(KU).AND.LLOCK) CALL LOCKON(NIOLOCK(KU))
Cccc       disabled...only useful with asynchronous I/O
Cccc  CALL MIOWORK(KU)
C
C     -------------------------------------------------------------------
C
C*       3.   WAIT FOR I/O.
C             ---- --- ----
C
 300  CONTINUE
C
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
      IF(LRAW(KU)    ) THEN
         IPTAQTAB = NIO_AQTAB_ADDRESS(KU)
         CALL AQWAIT(NIOAQTAB,ISTATUS)
         IF(ISTATUS.NE.0.AND.LTRACE)
     +                 PRINT *,' AQWAIT : ',YDN,IT,' STATUS ',ISTATUS
         IF(ISTATUS.NE.0) CALL MIOERROR(ISTATUS)
      ENDIF
      IF(LBLOCKED(KU)) THEN
         ZASTUTUS=UNIT(NIODN(KU))
         IF(ZASTUTUS.NE.0.AND.LTRACE)
     +                 PRINT *,' AQWAIT: ',YDN,IT,' STATUS ',ZASTUTUS
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       4.   RESET TABLES.
C             ----- -------
C
C
      IPTCOUNT = NIO_COUNT_ADDRESS(KU)
C
 400  CONTINUE
      DO 410 JB=1,NIONUMB(KU)
      IREC=NIORECNO(JB,KU)
      IOBUFS=NIOBUFS(JB,KU)
      IF(IOBUFS.EQ.JPBSWI.OR.IOBUFS.EQ.JPBSRC) THEN
C             write completed - check user counts
         IUSERS=MIORUSER(KU,IREC)
         IF(IUSERS.LE.0.AND..NOT.LNOIO(KU)) THEN
C             no more users   - free buffer
            NIORECNO(JB,KU)=0
            NIOBUFS(JB,KU)=JPBSF
            IF(NWAITEV(KU).GT.0.AND.LIOLOCK(KU)) THEN
               CALL EVPOST(NEVENT(KU))
            ENDIF
            IF(LTRACE) PRINT *,' MIOWAIT: ',YDN,IT,' BUFFER ',JB,' FREE'
         ELSE
C             user count not complete - mark i/o completed
            NIOBUFS(JB,KU)=JPBSRC
         ENDIF
      ELSE IF(IOBUFS.EQ.JPBSRI) THEN
C             read completed
         NIOBUFS(JB,KU)=JPBSRC
      ENDIF
 410  CONTINUE
C
      IF(LIOLOCK(KU).AND.LLOCK) CALL LOCKOFF(NIOLOCK(KU))
C
C     -------------------------------------------------------------------
C
      RETURN
      END
