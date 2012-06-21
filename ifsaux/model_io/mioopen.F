      SUBROUTINE MIOOPEN( CFILE, KU, HTYPE, KMAXRECS, KTASKS, OTRACE
     1                   ,OINDEX )
C
C**** MIOOPEN   -  opens a dataset
C**                initilaises MIO package if necessary
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C        *MATS  *HAMRUD      *ECMWF*       01/10/90
C
C     PURPOSE.
C     --------
C     This routine is used to interface to the model IO package (MIO).
C     It will open a file for I/O.
C     Before the file can be read or written,
C     (a) buffer descriptions must be supplied to MIOBUFR and
C     (b) record descriptions must be supplied to MIOSREC or MIOCREC.
C
C**   INTERFACE.
C     ----------
C
C         CALL MIOOPEN(CFILE,KU,HTYPE,KMAXRECS,KTASKS,OTRACE,OINDEX)
C
C
C          Input:
C
C           CFILE   -  File name as a character variable
C           HTYPE   -  File type = 'BLOCKED'  (sequential I/O only)
C                                    'RAW'      (QIO)
C                                    'NOIO'     (I/O disabled)
C           KMAXRECS-  Max number of records in file
C           KTASKS  -  Max number of tasks using file
C           0TRACE  -  LOGICAL = TRUE  for trace printout
C           0INDEX  -  LOGICAL = TRUE  for indexed file
C
C
C          Output:
C
C           KU      -  File reference
C                     -  Must be passed to all subsequent MIO calls
C
C     METHOD.
C     -------
C
C              Find empty table entry
C              Find file name
C              Obtain memory from HEAP tables
C              Set MIO table entries
C              Assign multitasking locks and events.
C              Call AQOPEN to open QIO package
C              If we are to use an indexed file:
C                Recover index from existing file
C                Initialise index for new file
C
C     EXTERNALS.
C     ----------
C
C      ABORT      -  Force abnormal termination
C      AQOPEN     -  Open a QIO file
C      EVASGN     -  Multitasking event assignment
C      HPALLOC    -  Obtains memory from HEAP
C      LOCKASGN   -  Multitasking lock  assignment
C      MIORR      -  Read a record from an MIO file
C      MIOWAIT    -  Wait for I/O completion on MIO file
C      RESETR     -  Reset an array
C
C     REFERENCE.
C     ----------
C      See the AQIO manual for details of the asynchronous
C      I/O routines.
C
C     MODIFICATIONS.
C     --------------
C
C
C------------------------------------------------------------------------
C
#include "paramio.h"
#include "comiodbg.h"
#include "comiotab.h"
C
      INTEGER RBN
      CHARACTER*(*) HTYPE
      LOGICAL OTRACE,LEXIST,OINDEX
      CHARACTER CFILE*(*)
      CHARACTER YDN*8
C
      DATA NIO_TABLE_ENTRIES /0/

C     -------------------------------------------------------------------
C
C*       0.   Check arguments.
C             ----------------
C
 10   CONTINUE
      IF(KTASKS.GT.JPIOTSKS) THEN
         WRITE(*,9905) CFILE,JPIOTSKS
9905     FORMAT('0**** FILE ',A/
     +          '0**** MAXIMUM NUMBER OF TASKS EXCEEDED ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       1.   Find space in dataset table
C             ---- ----- -- ------- -----
C
 100  CONTINUE
C
C          1.1     Look for last / in file name
C
      ILENFN=LEN(CFILE)
      DO 115 I=ILENFN,1,-1
      ICH=I+1
      IF(CFILE(I:I).EQ.'/') GO TO 118
 115  CONTINUE
      ICH=1
C
 118  CONTINUE
C
C          *ICH* CONTAINS POSITION OF FIRST CHARACTER AFTER LAST /
C
      YDN=CFILE(ICH:)
      READ(YDN,'(A8)') IDN
C
C          1.2   Search for existing or empty entry in table
C
      DO 120 JT=1,NIO_TABLE_ENTRIES
      IF(NIODN(JT).EQ.IDN) THEN
         WRITE(*,9921) CFILE
9921     FORMAT('0**** FILE ',A,' ALREADY OPEN')
         RETURN
      ENDIF
120   CONTINUE
C
      DO 125 JT=1,NIO_TABLE_ENTRIES
      IF(NIODN(JT).EQ.0) THEN
         IOENTF=JT
         GO TO 130
      ENDIF
125   CONTINUE
C
C          no empty entry available - extend the table
C
      IOENTF=NIO_TABLE_ENTRIES + 1
C
      IF(IOENTF.GT.JPMAXDN) THEN
         WRITE(*,9901) CFILE,JPMAXDN
9901     FORMAT('0**** FILE ',A/
     +          '0**** MAXIMUM NUMBER OF MIO FILES EXCEEDED ****'/
     +          '0**** LIMIT IS ',I8////)
         CALL ABORT
      ENDIF
C
      NIO_TABLE_ENTRIES = IOENTF
C
130   CONTINUE
C
      KU     =IOENTF
      CDN(KU)=YDN
C
C*       2.0   Get memory for index and MIO tables
C              --- ------ --- ----- --- --- ------
C
200   CONTINUE
C
      LENGTH_URECS =         KMAXRECS
      LENGTH_ORECS =         KMAXRECS
      LENGTH_COUNT =JPIOTSKS*KMAXRECS
      LENGTH_AQTAB =         JPAQTAB
      IF(OINDEX) THEN
         LENGTH_INDEX =  2 +  2*KMAXRECS
         INDEX_LENGTH=((LENGTH_INDEX-1)/512+1)*512
      ELSE
         INDEX_LENGTH=0
      ENDIF
C
      IREQ= INDEX_LENGTH + LENGTH_URECS + LENGTH_ORECS +
     +      LENGTH_COUNT + LENGTH_AQTAB
C
      IERR=0
      IABT=0
      CALL HPALLOC(IBASE,IREQ,IERR,IABT)
      IF(IERR.NE.0)THEN
         PRINT *,' MIOOPEN : HPALLOC RETURNS ERROR CODE ',IERR
         CALL ABORT
      ENDIF
C
      NIO_FIRST_RECORD_ADDRESS(IOENTF) = INDEX_LENGTH
      NIO_BASE_ADDRESS(IOENTF)       = IBASE
      NIO_INDEX_BASE_ADDRESS(IOENTF) = IBASE
      NIO_INDEX_ADDRESS(IOENTF) = IBASE + 2
      NIO_URECS_ADDRESS(IOENTF) = IBASE
     +                                  + INDEX_LENGTH
      NIO_ORECS_ADDRESS(IOENTF) = IBASE
     +                                  + INDEX_LENGTH
     +                                  + LENGTH_URECS
      NIO_COUNT_ADDRESS(IOENTF) = IBASE
     +                                  + INDEX_LENGTH
     +                                  + LENGTH_URECS
     +                                  + LENGTH_ORECS
      NIO_AQTAB_ADDRESS(IOENTF) = IBASE
     +                                  + INDEX_LENGTH
     +                                  + LENGTH_URECS
     +                                  + LENGTH_ORECS
     +                                  + LENGTH_COUNT
      IPTINDEX = NIO_INDEX_BASE_ADDRESS(IOENTF)
      IPTURECS = NIO_URECS_ADDRESS(IOENTF)
      IPTORECS = NIO_ORECS_ADDRESS(IOENTF)
      IPTCOUNT = NIO_COUNT_ADDRESS(IOENTF)
      IPTAQTAB = NIO_AQTAB_ADDRESS(IOENTF)
C
C*       3.0   Reset table entries
C              ----- ----- -------
C
300   CONTINUE
      NIODN   (KU)=IDN
      NIODN_STATUS(KU)=1
      NIOMXREC(KU)=KMAXRECS
      NIO_INDEX_SIZE(KU)=KMAXRECS
      NIOTASKS(KU)=KTASKS
      NIORECL (KU)=-999
      NIOOFFS (KU)=-999
      NIOCOMN (KU)=0
      NIOCOMSK(KU)=0
      NIOCOMSZ(KU)=JPSECSIZ
      NIONUMB (KU)=0
      NIORDST (KU)=0
      NWAITEV(KU) =0
C
      NIOBUFAR(1,KU)=0
      NIOBUFAW(1,KU)=0
      NIOBUFS (1,KU)=0
      CALL RESETI(NIOCOUNT,JPIOTSKS*KMAXRECS,0)
      NIORECNO(1,KU)=0
C
      LIO_INDEX(KU) = OINDEX
      LBLOCKED(KU)  = .FALSE.
      LRAW(KU)      = .FALSE.
      LNOIO(KU)     = .FALSE.
      IF     (HTYPE.EQ.'BLOCKED'.OR.HTYPE.EQ.'blocked') THEN
         LBLOCKED(KU)=.TRUE.
      ELSE IF(HTYPE.EQ.'RAW'    .OR.HTYPE.EQ.'raw'    ) THEN
         LRAW(KU)    =.TRUE.
      ELSE IF(HTYPE.EQ.'NOIO'   .OR.HTYPE.EQ.'noio'   ) THEN
         LNOIO(KU)   =.TRUE.
         LAIO(KU)    =.FALSE.
         WRITE(CDN(KU),'(A4,I2.2)') 'NOIO',KU
      ELSE
         LRAW(KU)    =.TRUE.
      ENDIF
C
      IF(KTASKS.GE.2) THEN
         LIOLOCK(KU)=.TRUE.
      ELSE
         LIOLOCK(KU)=.FALSE.
      ENDIF
C
      LTR(KU)=OTRACE
C
      IF(LIOLOCK(KU)) THEN
         CALL LOCKASGN(NIOLOCK(KU))
         CALL EVASGN  (NEVENT(KU) )
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       4.   Open the file
C             ---- --- ----
C
 400  CONTINUE
      INQUIRE(FILE=CFILE,EXIST=LEXIST)
C
      IF (LRAW(KU)) THEN
         CALL AQOPEN(NIOAQTAB,JPAQTAB,CFILE,ISTATUS1)
         IF(ISTATUS1.LT.0) THEN
            PRINT *,' MIOOPEN : AQOPEN RETURNS STATUS ',ISTATUS1,
     +              ' FOR FILE ',CFILE
            CALL ABORT
         ENDIF
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       5.   Recover index from an existing file
C             ------- ----- ---- -- -------- ----
C
 500  CONTINUE
      IF(OINDEX) THEN
C
         IF(LEXIST) THEN
C
C             read first block from existing file
C
            CALL MIORR(KU,NIOINDEX,0,JPSECSIZ,0)
            CALL AQWAIT(NIOAQTAB,ISTATUS2)
            IF(NIOINDEX(1,1).NE.'NIOINDEX') THEN
C
C             cannot find index : create new one
C
               PRINT *,' MIOOPEN : ',CFILE,' NO EXISTING INDEX '
               LEXIST=.FALSE.
               GO TO 500
C
            ENDIF
C
C             read full index from existing file
C
C
            INDLEN=NIOINDEX(2,1)
            IF(INDLEN.GT.INDEX_LENGTH) THEN
C
C             old index is bigger than index space
C
               PRINT *,' MIOOPEN : ',CFILE,
     +                 ' INDEX ON OLD FILE IS TOO BIG'
               CALL ABORT
C
            ENDIF
            IF(INDLEN.GT.JPSECSIZ) THEN
               CALL MIORR(KU,NIOINDEX,0,INDLEN,0)
               CALL AQWAIT(NIOAQTAB,ISTATUS2)
            ENDIF
C
         ELSE
C
C     -------------------------------------------------------------------
C
C*       6.   Setup new index
C             ----- --- -----
C
 600        CONTINUE
C
            NIOINDEX(1,1)='NIOINDEX'
            NIOINDEX(2,1)=INDEX_LENGTH
            IPTINDEX = NIO_INDEX_ADDRESS(IOENTF)
C
            DO 610 JR=1,KMAXRECS
            NIOINDEX(1,JR)=0
            NIOINDEX(2,JR)=0
 610        CONTINUE
            NIO_FILE_ADDRESS(IOENTF)= INDEX_LENGTH
C
C              write a dummy index to the file
C              this helps to prevent heap fragmentation
C
            CALL MIOWR(KU,NIOINDEX,0,0,INDEX_LENGTH)
            CALL MIOWAIT(KU)
C
         ENDIF
C
C     -------------------------------------------------------------------
C
      ENDIF
C
      RETURN
      END
