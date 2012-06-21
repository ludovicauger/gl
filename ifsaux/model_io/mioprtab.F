      SUBROUTINE MIOPRTAB( KDN, KNBUF )
C
C**** *MIOPRTAB*   -  PRINTS OUT BUFFER CONTROL TABLE.
C
C       *GLENN *CARVER     *ECMWF*       12/08/86
C       *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C             THIS ROUTINE WILL PRINT OUT THE CONTENTS OF THE BUFFER
C     TABLE INPUT VIA THE ARGUMENT LIST OR THE CONTENTS OF ALL ENTRIES
C     OR THE CONTENTS OF ALL ENTRIES IN THE TABLES
C
C**   INTERFACE.
C     ----------
C
C              *CALL MIOPRTAB(KNBUF,KDN)*
C
C             *KNBUF*  -  NUMBER OF BUFFER TO BE PRINTED OUT. UNCHANGED.
C                         = 0 TO PRINT ALL BUFFERS FOR DATASET
C             *KDN*-   -  DATASET REFERENCE. UNCHANGED.
C                         = 0 TO PRINT ALL DATASETS
C
C     METHOD.
C     -------
C            PRINT TABLE NAME AND CONTENTS.
C
C     REFERENCE.
C     ----------
C                NONE.
C
C     REFERENCE.
C     ----------
C            *TSKVALUE* - RETURNS TASK NUMBER
C            *LOCKON*   - MULTITASKING LOCK ON
C            *LOCKOFF*  - MULTITASKING LOCK OFF
C
C     MODIFICATIONS.
C     --------------
C
C      Version 2 ( September 1990 ) : substantial rewrite
C
C-----------------------------------------------------------------------
C
      IMPLICIT  LOGICAL( L, O, G ), CHARACTER*8( C, Y )
C
#include "paramio.h"
#include "comiodbg.h"
#include "comiotab.h"
C
      INTEGER TSKVALUE,RNB
      DIMENSION YSTATUS(6)
      CHARACTER*8 YDN
      CHARACTER YSTATUS*20
      DATA YSTATUS/'FREE','READ INITIATED','READ COMPLETED',
     +             'WRITE REQUESTED','WRITE INITIATED',
     +             'BUFFER ALLOCATED'/
C
C     ------------------------------------------------------------------
C
C*        1.   OUTPUT TABLE CONTENTS.
C              ------ ----- ---------
C
 100  CONTINUE
      IT=TSKVALUE()
      WRITE(*,'(''1'',120(''#''))')
      PRINT *,' MIOPRTAB: CALLED FROM TASK ',IT
      IF(KDN.EQ.0) THEN
         IFDN=1
         ILDN=NIO_TABLE_ENTRIES
      ELSE
         IFDN=KDN
         ILDN=KDN
      ENDIF
C
      DO 150 JD=IFDN,ILDN
C
      IPTCOUNT = NIO_COUNT_ADDRESS(JD)
      IPTURECS = NIO_URECS_ADDRESS(JD)
      IPTORECS = NIO_ORECS_ADDRESS(JD)
C
      IDN=RNB(NIODN(JD))
      WRITE(*,'(''0'',120(''#''))')
      WRITE(*,9900 ) IDN,LIOLOCK(JD),LTR(JD)
9900  FORMAT(' DATASET NAME=',10X,A8,5X,':   MULTITASKING LOCK=',L1,
     +       ' :  PRINT TRACE=',L1)
      WRITE(*,9901 ) NIONUMB(JD)
9901  FORMAT('      NUMBER OF BUFFERS=              ',I4)
C
      IF(LNOIO(JD)    ) THEN
         WRITE(*,'(A)') ' DATASET HAS I/O DISABLED'
      ELSE
         IF(LBLOCKED(JD) ) WRITE(*,'(A)')' DATASET IS BLOCKED'
         IF(LRAW(JD)     ) WRITE(*,'(A)')' DATASET IS UNBLOCKED'
         IF(LAIO(JD)     ) WRITE(*,'(A)')' DATASET HAS ASYNCHRONOUS I/O'
         IF(.NOT.LAIO(JD)) WRITE(*,'(A)')' DATASET HAS SYNCHRONOUS I/O'
      ENDIF
      IF(LIO_INDEX(JD)) THEN
         WRITE(*,'(A)')' DATASET HAS INDEX TABLE'
      ELSE
         WRITE(*,'(A)')' DATASET HAS NO INDEX TABLE'
      ENDIF
C
      WRITE(*,9903 ) NIOMXREC(JD)
9903  FORMAT('  MAX NUMBER OF RECORDS=              ',I4)
      WRITE(*,9906 ) NIOCOMN(JD),NIOCOMSK(JD),NIOCOMSZ(JD)
9906  FORMAT('      COMPOUND SEGMENT AND SKIP       ',3I4)
      WRITE(*,9907 ) NIOBUFST(JD)
9907  FORMAT('      COMPOUND BUFFER STRIDE          ',2I4)
      WRITE(*,9920 ) (NIORECU(I),I=1,NIOMXREC(JD))
9920  FORMAT('      NUMBER OF USERS PER RECORD'/(10X,50I2))
      IF(KNBUF.EQ.0) THEN
         IFB=1
         ILB=NIONUMB(JD)
      ELSE
         IFB=KNBUF
         ILB=KNBUF
      ENDIF
C
      DO 250 JB=IFB,ILB
C
      WRITE(*,9950 ) JB
9950  FORMAT('      BUFFER NUMBER                   ',I4)
      WRITE(*,9951 ) NIOBUFAR(JB,JD),NIOBUFAR(JB,JD),
     +                NIOBUFAW(JB,JD),NIOBUFAW(JB,JD)
9951  FORMAT('      BUFFER ADDRESSES ',
     +  5X,'R=',I8,' (D) ',O14,' (O)      W=',I8,' (D) ',O14,' (O)')
      WRITE(*,9952 ) NIORECNO(JB,JD)
9952  FORMAT('      CURRENT RECORD NUMBER IN BUFFER ',I4)
      WRITE(*,9953 ) YSTATUS(NIOBUFS(JB,JD)+1)
9953  FORMAT('      BUFFER STATUS                 : ',A)
C     ILDN=NIOLDN(JB,JD)
C     IF(ILDN.NE.0) THEN
C        IDN=RNB(NIODN(ILDN))
C        WRITE(*,9954 ) IDN
9954     FORMAT('      LINKED DATASET ',A8)
C     ENDIF
      IF(NIOBUFS(JB,JD).LT.0.OR.NIOBUFS(JB,JD).GT.5)
     +                 WRITE( *,9955 ) NIOBUFS(JB,JD)
9955  FORMAT('      BUFFER STATUS                 : ',I2)
      ICOUNT = MIORUSER(JD,JB)
      WRITE(*,9956 ) ICOUNT
9956  FORMAT('      REMAINING RECORD USAGE COUNT     ',I4)
250   CONTINUE
C
150   CONTINUE
C
      WRITE(*,'(''0'',120(''#''))')
C
C
C     ------------------------------------------------------------------
C
      RETURN
      END
