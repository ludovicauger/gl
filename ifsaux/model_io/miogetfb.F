      FUNCTION MIOGETFB( KU , KREC ,OLOCK)
C
C**** *MIOGETFB*   -  LOOK FOR A FREE BUFFER
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL LOOK FOR A FREE BUFFER
C
C**   INTERFACE.
C     ----------
C
C         *IBUF=MIOGETFB(KU,KREC,OLOCK)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KREC*    -  RECORD NUMBER TO BE ASSIGNED
C           *OLOCK*   -  (OPTIONAL) CONTROLS INTERNAL LOCKING
C           *IBUF*    -  (FUNCTION VALUE) = BUFFER INDEX
C
C     METHOD.
C     -------
C                  SEARCH FOR BUFFERS FLAGGED AS FREE
C                  MARK AS OCCUPIED BY RECORD IF FOUND
C                  CALL MIOWORK AND MIOWAIT
C                     TO COMPLETE ACTIVE I/O IF NO FREE BUFFERS
C                  RETURN BUFFER INDEX
C
C     EXTERNALS.
C     ----------
C
C      *ISRCHEQ*  -  CRAY LIBRARY FUNCTION, TABLE LOOKUP.
C      *LOCKON*   -  MULTITASKING LOCK ON
C      *LOCKOFF*  -  MULTITASKING LOCK OFF
C      *MIOWAIT*  -  WAIT FOR I/O TO COMPLETE
C      *TSKVALUE* -  FIND TASK NUMBER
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
      LOGICAL LOLAIO
      LOGICAL OLOCK,LLOCK
      CHARACTER*8 YDN
C
C     -------------------------------------------------------------------
C
C*       1.   CHECK PARAMETERS
C             ----- ----------
C
 100  CONTINUE
C
C
      LTRACE=LTR(KU)
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         WRITE(*,9901) KU,NIO_TABLE_ENTRIES
9901     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
C
      IF(KREC.LE.0.OR.KREC.GT.NIOMXREC(KU)) THEN
         WRITE(*,9902) KREC,NIODN(KU),NIOMXREC(KU)
9902     FORMAT('0**** MIOGETFB : RECORD NUMBER ',I8,' IS ILLEGAL ***'/
     +          '0**** LIMIT FOR DATASET ',A8,' IS ',I8////)
         CALL ABORT
      ENDIF
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
C
      IF(NUMARG().EQ.2) THEN
         LLOCK=.TRUE.
      ELSE
         LLOCK=OLOCK
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       2.   SEARCH BUFFERS.
C             ------ -------
C
 200  CONTINUE
C
      IF(LLOCK.AND.LIOLOCK(KU)) CALL LOCKON (NIOLOCK(KU))
 210  CONTINUE
      IBUF=ISRCHEQ(NIONUMB(KU),NIOBUFS(1,KU),1,JPBSF)
      IF(IBUF.GT.NIONUMB(KU)) THEN
         LOLAIO=LAIO(KU)
         LAIO(KU)=.FALSE.
         CALL MIOWAIT(KU,.FALSE.)
         LAIO(KU)=LOLAIO
         IBUF=ISRCHEQ(NIONUMB(KU),NIOBUFS(1,KU),1,JPBSF)
         IF(IBUF.GT.NIONUMB(KU)) THEN
            IF(LTRACE) THEN
               IT=TSKVALUE()
               PRINT *,' MIOGETFB: ',YDN,IT,' NO FREE BUFFER AVAILABLE'
            ENDIF
            IF(LIOLOCK(KU)) THEN
               NWAITEV(KU)=NWAITEV(KU)+1
               IF(LTRACE) PRINT *,' MIOGETFB: ',YDN,IT,
     +                   ' NUMBER OF TASKS WAITING EVENT ',NWAITEV(KU)
               CALL LOCKOFF(NIOLOCK(KU))
               CALL EVWAIT (NEVENT (KU))
               CALL LOCKON (NIOLOCK(KU))
               CALL EVCLEAR(NEVENT (KU))
               IF(LTRACE) PRINT *,' MIOGETFB: ',YDN,IT,
     +                  ' BUFFER EVENT RECEIVED FOR RECORD ',KREC
               NWAITEV(KU)=NWAITEV(KU)-1
               IF(LTRACE) PRINT *,' MIOGETFB: ',YDN,IT,
     +                   ' NUMBER OF TASKS WAITING EVENT ',NWAITEV(KU)
            ENDIF
            IF(.NOT.LLOCK) THEN
               IB=MIOWHERE(KU,KREC)
               IF(IB.EQ.-999) THEN
                  GO TO 210
               ELSE
                  MIOGETFB=IB
                  IF(LTRACE) PRINT *,' MIOGETFB: ',YDN,IT,
     +                  ' BUFFER ALREADY ALLOCATED FOR RECORD ',KREC
                  RETURN
               ENDIF
            ELSE
               GO TO 210
            ENDIF
         ENDIF
      ENDIF
CDWD       delay this setting of record number until 
C          everything else has been done
C          to prevent a timing window problem with MIOCWRIT
CDWD  NIORECNO(IBUF,KU)=KREC
      NIOBUFS(IBUF,KU)=JPBSA
      ICODE=IBUF
      IPTCOUNT = NIO_COUNT_ADDRESS(KU)
      CALL RESETI(NIOCOUNT(1,KREC),JPIOTSKS,0)
      NIORECNO(IBUF,KU)=KREC
C
C     -------------------------------------------------------------------
C
      MIOGETFB=ICODE
      IF(LTRACE)
     +   PRINT *,' MIOGETFB: ',YDN,IT,' BUFFER ',ICODE,
     +           ' ALLOCATED FOR RECORD ',KREC
      IF(LLOCK.AND.LIOLOCK(KU)) CALL LOCKOFF(NIOLOCK(KU))
C
      RETURN
      END
