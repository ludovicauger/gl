      SUBROUTINE MIOWORK( KU )
C
C**** *MIOWORK*   -  LOOK FOR AND INITIATE WORK ON AVAILABLE BUFFERS
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL LOOK FOR:
C        (A) BUFFERS FLAGGED   FOR WRITING
C        (B) BUFFERS AVAILABLE FOR READING
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOWORK(KU)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C
C     METHOD.
C     -------
C              (A) SEARCH FOR WRITE OPERATIONS IN PROGRESS AND CHECK COMPLETION
C              (B) SEARCH FOR BUFFERS FLAGGED FOR WRITING AND
C                  INITIATE WRITE REQUEST.
C              (C) SEARCH FOR FREE BUFFERS AND INITIATE READ
C
C     EXTERNALS.
C     ----------
C
C      *ISRCHEQ*  -  CRAY LIBRARY FUNCTION, TABLE LOOKUP.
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
      POINTER (IPTBUFF,BUFFER(1))
      CHARACTER*8 YDN
      INTEGER TSKVALUE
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
         WRITE(*,9902) KU,NIO_TABLE_ENTRIES
9902     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
C
      INUMB=NIONUMB(KU)
      IF(INUMB.LE.0) GO TO 900
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
C
      IPTCOUNT = NIO_COUNT_ADDRESS(KU)
      IPTINDEX = NIO_INDEX_ADDRESS(KU)
      IPTORECS = NIO_ORECS_ADDRESS(KU)
      IPTURECS = NIO_URECS_ADDRESS(KU)
C
C     -------------------------------------------------------------------
C
C*       2.   WRITE
C             -----
C
 200  CONTINUE
C
C*       2.1  LOOK FOR WRITE OPERATIONS ALREADY INITIATED
C
 210  CONTINUE
      IW=1
 215  CONTINUE
      INUMBR=INUMB-IW+1
      IWW=ISRCHEQ(INUMBR,NIOBUFS(IW,KU),1,JPBSWI)
      IWRITE=IWW+IW-1
      IF(IWRITE.LE.INUMB) THEN
C           *IWRITE* IS INDEX TO BUFFER FLAGGED AS 'WRITE INITIATED'
         IF(LTRACE) PRINT *,' MIOWORK: ',YDN,IT,
     +             ' WRITE PREVIOUSLY STARTED FROM BUFFER ',IWRITE
         IW=IWRITE+1
C           CHECK TO SEE IF WRITE IS COMPLETE
         IF(LRAW(KU)) THEN
            IPTAQTAB = NIO_AQTAB_ADDRESS(KU)
c           CALL AQSTAT
c    +              (NIOAQTAB,IREPLY,NIORECNO(IWRITE,KU),ISTATUS)
            CALL AQWAIT(NIOAQTAB,ISTATUS)
            IF(ISTATUS.NE.0) CALL MIOERROR(ISTATUS)
            IF(ISTATUS.NE.4) THEN
C                 WRITE COMPLETE: IS BUFFER NOW FREE?
               IF(LTRACE) PRINT *,
     +            ' MIOWORK: ',YDN,IT,' WRITE COMPLETED FOR BUFFER ',
     +                    IWRITE,' STATUS ',ISTATUS
C                 FREE BUFFER IF POSSIBLE UNLESS THERE IS NO I/O
               IREC=NIORECNO(IWRITE,KU)
               IUSERS=MIORUSER(KU,IREC)
               IF(IUSERS.LE.0.AND..NOT.LNOIO(KU)) THEN
                  NIORECNO(IWRITE,KU)=0
                  NIOBUFS(IWRITE,KU)=JPBSF
                  IF(NWAITEV(KU).GT.0.AND.LIOLOCK(KU)) THEN
                     CALL EVPOST(NEVENT(KU))
                  ENDIF
                  IF(LTRACE) PRINT *,' MIOWORK: ',YDN,IT,' BUFFER ',
     +                       IWRITE,' FREE'
               ELSE
                  NIOBUFS(IWRITE,KU)=JPBSRC
               ENDIF
            ENDIF
         ENDIF
C
         IF(IW.LE.INUMB) GO TO 215
C
      ENDIF
C
C*       2.2  LOOK FOR WRITE OPERATIONS TO INITIATE
C
 220  CONTINUE
      IWRITE=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSWR)
      IF(IWRITE.LE.INUMB) THEN
C           *IWRITE* IS INDEX TO BUFFER FLAGGED FOR WRITING
         IREC=NIORECNO(IWRITE,KU)
         IF(LTRACE) PRINT *,' MIOWORK: ',YDN,IT,
     +              ' WRITE FLAGGED FOR BUFFER ', IWRITE
         IF(LIO_INDEX(KU).AND.NIOCOMN(KU).EQ.0) THEN
            IFILEADD=NIOINDEX(1,IREC)
            IRECL   =NIOINDEX(2,IREC)
         ELSE
C             if index exists, adjust compound start address by size of
            IF(LIO_INDEX(KU)) THEN
               IPTINDEX = NIO_INDEX_BASE_ADDRESS(KU)
               IBASE = NIOINDEX(1,2)
            ELSE
               IBASE = 0
            ENDIF
            IFILEADD=NIOOFFS(KU)+1+(IREC-1)*NIORECL(KU)+IBASE
            IRECL   =NIORECL(KU)
         ENDIF
         IPTBUFF =NIOBUFAW(IWRITE,KU)
         CALL MIOWR(KU,BUFFER,IFILEADD,IREC,IRECL)
         NIOBUFS(IWRITE,KU)=JPBSWI
         GO TO 220
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       3.   READ
C             ----
C
 300  CONTINUE
C
C*       3.1  LOOK FOR FREE BUFFERS
C
 310  CONTINUE
C
      IF(.NOT.LAIO(KU).OR.NIORDST(KU).EQ.0) GO TO 900
 315  CONTINUE
      IPT=ISRCHNE(NIOMXREC(KU),NIORECO,1,0)
      IF(IPT.LE.NIOMXREC(KU)) THEN
         IREC=NIORECO(IPT)
         IB=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSF)
         IF(IB.LE.INUMB) THEN
            NIORECNO(IB,KU)=IREC
C              *IB* IS INDEX TO BUFFER FLAGGED AS FREE
C              *IREC* IS NEXT RECORD NUMBER -
C              A BUFFER IS AVAILABLE AND A RECORD IS REQUIRED - READ IT
            NIOBUFS(IB,KU)=JPBSRI
            NIORECO(IPT)=0
            IF(LTRACE) PRINT *,' MIOWORK: ',YDN,IT,
     +        ' INITIATE READ FOR RECORD ', IREC,' INTO BUFFER ',IB
            IF(LIO_INDEX(KU).AND.NIOCOMN(KU).EQ.0) THEN
               IFILEADD=NIOINDEX(1,IREC)
               IRECL   =NIOINDEX(2,IREC)
            ELSE
C             if index exists, adjust compound start address by size of
               IF(LIO_INDEX(KU)) THEN
                  IPTINDEX = NIO_INDEX_BASE_ADDRESS(KU)
                  IBASE = NIOINDEX(1,2)
               ELSE
                  IBASE = 0
               ENDIF
               IFILEADD=NIOOFFS(KU)+1+(IREC-1)*NIORECL(KU)+IBASE
               IRECL   =NIORECL(KU)
            ENDIF
            IPTBUFF =NIOBUFAR(IB,KU)
            CALL MIORR(KU,BUFFER,IFILEADD,IRECL,IREC)
            GO TO 315
         ENDIF
      ENDIF
C
C     -------------------------------------------------------------------
C
900   CONTINUE
C
      RETURN
      END
