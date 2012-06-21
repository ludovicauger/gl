      FUNCTION MIODONE( KU , KREC )
C
C**** *MIODONE*   -  USER FINISHED WITH RECORD
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL DECREMENT THE USAGE COUNT OF THE BUFFER CONTAINING
C     THE GIVEN RECORD.
C
C**   INTERFACE.
C     ----------
C
C         *ICOUNT=MIODONE(KU,KREC)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KREC*    -  RECORD NUMBER FINISHED WITH
C           *IBUF*    -  (FUNCTION VALUE) = REMAINING USAGE COUNT
C                                         = -999 IF RECORD NOT FOUND
C
C     METHOD.
C     -------
C                  SEARCH FOR BUFFER CONTAINING RECORD
C                  INCREMENT USAGE COUNT  FOR ENTRY BELONGING TO TASK
C                  RETURN NEW USAGE COUNT
C                  RETURN -999 IF RECORD IS NOT IN A BUFFER
C                  POST EVENT IF BUFFER BECOMES FREE AND *NWAITEV* .GT. 0
C
C     EXTERNALS.
C     ----------
C
C      *ISRCHEQ*  -  CRAY LIBRARY FUNCTION, TABLE LOOKUP.
C      *EVPOST*   -  MULTITASKING: POST EVENT
C      *LOCKON*   -  MULTITASKING LOCK ON
C      *LOCKOFF*  -  MULTITASKING LOCK OFF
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
C     -------------------------------------------------------------------
C
C*       1.   CHECK COUNTERS.
C             ----- --------
C
 100  CONTINUE
      IF(LTR(KU))THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
      IPTCOUNT = NIO_COUNT_ADDRESS(KU)
C
      ITASK=TSKVALUE() +1
      NIOCOUNT(ITASK,KREC)=NIOCOUNT(ITASK,KREC)+1
      IUSERS=MIORUSER(KU,KREC)
C
      IF(LTR(KU)) PRINT *,' MIODONE: ',YDN,IT,
     +           ' REMAINING USERS FOR RECORD ',KREC,' = ',IUSERS
      IF(IUSERS.LE.0) THEN
         IF(LIOLOCK(KU)) CALL LOCKON(NIOLOCK(KU))
         INUMB=NIONUMB(KU)
         IBUF=ISRCHEQ(INUMB,NIORECNO(1,KU),1,KREC)
         IF(IBUF.LE.INUMB) THEN
            IF(NIOBUFS(IBUF,KU).EQ.JPBSRC) THEN
               NIORECNO(IBUF,KU)=0
               NIOBUFS (IBUF,KU)=JPBSF
               IF(LTR(KU)) PRINT *,' MIODONE: ',YDN,IT,
     +              ' FREED BUFFER ',IBUF
               IF(NWAITEV(KU).GT.0.AND.LIOLOCK(KU)) THEN
                  CALL EVPOST(NEVENT(KU))
                  IF(LTR(KU)) PRINT *,' MIODONE: ',YDN,IT,
     +             ' EVENT POSTED, TASKS WAITING= ',NWAITEV(KU)
               ENDIF
            ENDIF
         ENDIF
         IF(LIOLOCK(KU)) CALL LOCKOFF(NIOLOCK(KU))
      ENDIF
C
C     -------------------------------------------------------------------
C
      MIODONE=IUSERS
C
      RETURN
      END
