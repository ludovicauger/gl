      SUBROUTINE MIOREAD( KU , KREC , KLEN ,KB , HSTATUS )
C
C**** *MIOREAD*   -  READ RECORD
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL READ A RECORD INTO A FREE BUFFER AND RETURN CONTROL
C     ONLY WHEN THE DATA IS AVAILABLE.
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOREAD (KU,KREC,KLEN,KB,HSTATUS)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KREC*    -  RECORD NUMBER TO BE READ
C           *KLEN*    -  .ne.0 : LENGTH OF RECORD TO BE READ
C                         =  0 : returned with length read
C           *KB*      -  .ne.0 : address of buffer
C                         =  0 : BUFFER NUMBER CONTAINING THE RECORD ON EXIT
C           *HSTATUS* -   = 'WAIT'  : I/O is synchronous
C                         = 'NOWAIT': I/O is asynchronous
C
C     METHOD.
C     -------
C              (A) SEARCH BUFFERS FOR RECORD IN BUFFER
C              (B) IF NECESSARY, LOOK FOR FREE BUFFER AND READ
C              (C) IF NO FREE BUFFER, WAIT FOR ACTIVE I/O TO COMPLETE
C              (D) IF NONE, WAIT FOR EVENT TO SIGNAL FREE BUFFER
C              (E) IF READ IN PROGRESS, WAIT FOR COMPLETION
C
C     EXTERNALS.
C     ----------
C
C      *MIOWORK*  -  PROCESS WRITE REQUESTS AND FILL EMPTY BUFFERS
C      *ISRCHEQ*  -  CRAY LIBRARY FUNCTION, TABLE LOOKUP.
C      *LOCKON*   -  MULTITASKING LOCK ON
C      *LOCKOFF*  -  MULTITASKING LOCK OFF
C      *EVCLEAR*  -  MULTITASKING EVENT CLEAR
C      *EVWAIT*   -  MULTITASKING EVENT WAIT
C      *LENGTH*   -  LENGTH OF RECORD READ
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
      CHARACTER*(*) HSTATUS
      CHARACTER*8 YDN
C
      POINTER (IPTBUFF,BUFFER(1))
      POINTER (IPTUSER,BUSER (1))
C
C     -------------------------------------------------------------------
C
C*       1.   CHECK PARAMETERS.
C             ----- -----------
C
 100  CONTINUE
C
      IF(NIODN_STATUS(KU).LT.3.AND.KB.EQ.0) THEN
         WRITE(*,9909) NIODN(KU)
9909     FORMAT('0**** DATASET ',A8,
     +          ' BUFFERS OR RECORDS HAVE NOT BEEN INITIALISED ****',//)
         CALL ABORT
      ENDIF
C
      IPTAQTAB = NIO_AQTAB_ADDRESS(KU)
      IPTINDEX = NIO_INDEX_ADDRESS(KU)
      IPTURECS = NIO_URECS_ADDRESS(KU)
      IPTORECS = NIO_ORECS_ADDRESS(KU)
C
      LTRACE=LTR(KU)
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
C
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         WRITE(*,9901) KU,NIO_TABLE_ENTRIES
9901     FORMAT('0**** DATASET REFERENCE ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
C
      IF(KREC.LE.0.OR.KREC.GT.NIOMXREC(KU)) THEN
         WRITE(*,9902) KREC,NIODN(KU),NIOMXREC(KU)
9902     FORMAT('0**** MIOREAD : RECORD NUMBER ',I8,' IS ILLEGAL ****'/
     +          '0**** LIMIT FOR DATASET ',A8,' IS ',I8////)
         CALL ABORT
      ENDIF
C
C          for compound I/O on an indexed file,
C          the index addresses apply to the simple I/O record structure
C          and must therefore be ignored at this point.
      IF(LIO_INDEX(KU).AND.NIOCOMN(KU).EQ.0) THEN
         IFILEADD = NIOINDEX(1,KREC)
         IF(NIOINDEX(2,KREC).LE.0.OR.IFILEADD.LE.0) THEN
            WRITE(*,9903) YDN,IT,KREC,NIODN(KU)
9903        FORMAT('0MIOREAD : ',A8,I2,' **** WARNING : RECORD NUMBER ',
     +       I8,' HAS NO VALID INDEX ENTRY IN DATASET ',A8////)
            RETURN
         ENDIF
C
C
C          OVERRIDE RECORD LENGTH IF NECESSARY
C
         IF(KLEN.GT.0) THEN
            IRECL = KLEN
         ELSE
            IRECL = NIOINDEX(2,KREC)
            KLEN  = IRECL
         ENDIF
      ELSE
         IF(KLEN.EQ.0) THEN
            IRECL = NIORECL(KU)
            KLEN  = IRECL
         ELSE IF(KLEN.LE.NIORECL(KU)) THEN
            IRECL = KLEN
         ELSE
            WRITE(*,9904) KU,KLEN,NIORECL(KU)
9904        FORMAT('0**** DATASET REFERENCE ',I8,'  ****'/
     +       '0**** RECORD LENGTH ',I8,' GREATER THAN ',I8////)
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
      IF(KB.EQ.0.AND.IRECL.GT.NIO_BUFFER_LENGTH(KU)) THEN
         IRECL=NIO_BUFFER_LENGTH(KU)
         IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +             ' BUFFER LENGTH REDUCED TO ',IRECL
      ENDIF
C
      INPUT_ADDRESS=KB
      INUMB=NIONUMB(KU)
      IF(LTRACE) THEN
         IT=TSKVALUE()
         YDN=CDN(KU)
      ENDIF
C
      IF(LIOLOCK(KU)) CALL LOCKON(NIOLOCK(KU))
C
      IF(NIORDST(KU).EQ.0) THEN
C             FIRST READ OPERATION
         NIORDST(KU)=1
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       2.   LOOK FOR RECORD IN BUFFERS
C             ---- --- ------ -- -------
C
 200  CONTINUE
      IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,' REQUESTS RECORD ',KREC
C
C*       2.1  SEARCH BUFFERS FOR RECORD NUMBER
C
 210  CONTINUE
C
      IF(KB.EQ.0) THEN
         IB=ISRCHEQ(INUMB,NIORECNO(1,KU),1,KREC)
      ELSE
         IB=INUMB+1
      ENDIF
      IF(IB.LE.INUMB) THEN
         IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,' RECORD ',KREC,
     +             ' FOUND IN BUFFER ',IB
         IF(KB.GT.0) THEN
C
C             move to callers buffer
C
            IPTBUFF=NIOBUFAR(IB,KU)
            IPTUSER=KB
            CALL COPYRE(BUFFER,BUSER,IRECL)
         ELSE
            KB=IB
         ENDIF
C
      ELSE
C
C             Record is not in a buffer
C
 215     CONTINUE
         IF(KB.EQ.0) THEN
C             Look for free buffer
            IB=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSF)
            IF(IB.LE.INUMB) THEN
               NIORECNO(IB,KU)=KREC
               NIOBUFS (IB,KU)=JPBSRI
C                 *IB* IS INDEX TO BUFFER FLAGGED AS FREE
               IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +              ' INITIATE READ FOR RECORD ',KREC,' INTO BUFFER ',IB
               IPTBUFF =NIOBUFAR(IB,KU)
               CALL MIORR(KU,BUFFER,IFILEADD,IRECL,KREC)
               IPT=ISRCHEQ(NIOMXREC(KU),NIORECO,1,KREC)
               IF(IPT.LE.NIOMXREC(KU)) THEN
                  NIORECO(IPT)=0
               ENDIF
               IPTCOUNT = NIO_COUNT_ADDRESS(KU)
               CALL RESETI(NIOCOUNT(1,KREC),JPIOTSKS,0)
            ELSE
C              NO BUFFER FREE - IS THERE FLAGGED OR ACTIVE I/O?
               IF=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSWR)
               IW=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSWI)
               IR=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSRI)
               IF(IF.LE.INUMB.OR.IW.LE.INUMB.OR.IR.LE.INUMB) THEN
                  CALL MIOWAIT(KU,.FALSE.)
C                 NOW LOOK FOR A FREE BUFFER
                  IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +            ' LOOKING FOR BUFFER FOR RECORD ',KREC,' AFTER WAIT'
                  GO TO 210
               ELSE
C                 NO BUFFER AVAILABLE - TRIGGER EVENT LOGIC IF MULTITASKING
C                                       OTHERWISE ABORT
                  IF(LIOLOCK(KU)) THEN
C                    CHECK AGAIN IN CASE A BUFFER HAS JUST BEEN FREED
                     IB=ISRCHEQ(INUMB,NIOBUFS(1,KU),1,JPBSF)
                     IF(IB.LE.INUMB) THEN
                        IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +                   ' BUFFER NOW FREE FOR RECORD ',KREC
                        GO TO 215
                     ENDIF
                     IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +                   ' BUFFER EVENT WAIT FOR RECORD ',KREC
C
                     NWAITEV(KU)=NWAITEV(KU)+1
                     IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +                   ' NUMBER OF TASKS WAITING EVENT=',NWAITEV(KU)
                     IF(LIOLOCK(KU)) CALL LOCKOFF(NIOLOCK(KU))
                     CALL EVWAIT(NEVENT(KU))
                     IF(LIOLOCK(KU)) CALL LOCKON(NIOLOCK(KU))
C
                     CALL EVCLEAR(NEVENT(KU))
                     IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +                ' BUFFER EVENT RECEIVED FOR RECORD ',KREC
                     NWAITEV(KU)=NWAITEV(KU)-1
                     IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +                   ' NUMBER OF TASKS WAITING EVENT',NWAITEV(KU)
                     GO TO 210
                  ELSE
                     PRINT *,'*****************************************'
                     PRINT *,'MIOREAD: ',IT,'     NO BUFFER AVAILABLE'
                     PRINT *,'*****************************************'
                     CALL MIOPRTAB(KU,0)
                     CALL ABORT
                  ENDIF
               ENDIF
            ENDIF
            KB=IB
C
         ELSE
C
C              read into user supplied buffer
C
            IPTUSER=KB
            CALL MIORR(KU,BUSER,IFILEADD,IRECL,KREC)
C
         ENDIF
      ENDIF
C
C          check status of read if required
C
      IF(HSTATUS.EQ.'WAIT'.OR.HSTATUS.EQ.'wait') THEN
C
C        *IB* IS INDEX TO BUFFER CONTAINING RECORD *KREC*
C        RETURN IF I/O  IS ALREADY CHECKED
C        BUT LOOK FOR OTHER WORK IF READ I/O IS ACTIVE
C
         IF(INPUT_ADDRESS.GT.0.AND.LRAW(KU)) THEN
            CALL AQWAIT(NIOAQTAB,ISTATUS)
            IF(ISTATUS.NE.0) CALL MIOERROR(ISTATUS)
            IF(ISTATUS.NE.4.AND.LTRACE)
     +         PRINT *,' MIOREAD: ',YDN,IT,' AQWAIT STATUS ',ISTATUS
         ELSE IF(NIOBUFS(IB,KU).EQ.JPBSRI) THEN
C              LOOK FOR OTHER WORK
            CALL MIOWORK(KU)
C              CHECK IF I/O STILL ACTIVE
            IF(LRAW(KU)) THEN
c              CALL AQSTAT(NIOAQTAB,IREPLY,NIORECNO(IB,KU),ISTATUS)
               CALL AQWAIT(NIOAQTAB,ISTATUS)
               IF(ISTATUS.EQ.4) THEN
                  IF(LTRACE) PRINT *,' MIOREAD: ',YDN,IT,
     +            ' WAITING FOR ACTIVE I/O FOR RECORD ',KREC,
     +            ' INTO BUFFER ',IB
C                 I/O INCOMPLETE - WAIT FOR COMPLETION
                  CALL AQWAIT(NIOAQTAB,ISTATUS)
                  IF(ISTATUS.NE.4.AND.LTRACE)
     +            PRINT *,' MIOREAD: ',YDN,IT,' AQWAIT STATUS ',ISTATUS
                  IF(ISTATUS.NE.0) CALL MIOERROR(ISTATUS)
               ENDIF
               IF(ISTATUS.NE.0) CALL MIOERROR(ISTATUS)
            ENDIF
            IF(LBLOCKED(KU)) THEN
               ZASTUTUS=UNIT(NIODN(KU))
            ENDIF
            NIOBUFS(IB,KU)=JPBSRC
         ENDIF
      ENDIF
C
C     -------------------------------------------------------------------
C
900   CONTINUE
C
      IF(LIOLOCK(KU)) CALL LOCKOFF(NIOLOCK(KU))
C
      RETURN
      END
