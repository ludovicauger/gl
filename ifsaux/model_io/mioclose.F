      SUBROUTINE MIOCLOSE( KU , HSTATUS )
C
C**** *MIOCLOSE*   -  CLOSES A DATASET
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL CLOSE A DATASET WHICH HAS BEEN OPENED BY *MIOOPEN*
C     ALL UNFINISHED I/O IS COMPLETED.
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOCLOSE(KU,HSTATUS)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *HSTATUS* -  'SCRATCH' or 'KEEP' to preserve index
C
C     METHOD.
C     -------
C              CALLS *MIOWAIT* TO COMPLETE ALL I/O
C              CALLS *AQCLOSE* TO PERFORM THE DATASET CLOSE
C
C     EXTERNALS.
C     ----------
C             *MIOWAIT*   - COMPLETES ALL I/O
C             *AQCLOSE*   - CLOSES A DATASET.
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
      CHARACTER*(*) HSTATUS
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
C
C     -------------------------------------------------------------------
C
C*       2.   write index and complete I/O
C             ----- ----- --- -------- ---
C
 200  CONTINUE
C
      IF(LIO_INDEX(KU).AND.LRAW(KU)) THEN
         IF(HSTATUS.EQ.'KEEP'.OR.HSTATUS.EQ.'keep') THEN
            IPTINDEX=NIO_INDEX_BASE_ADDRESS(KU)
            IRECL   =NIOINDEX(2,1)
            CALL MIOWR(KU,NIOINDEX,0,0,IRECL)
         ENDIF
      ENDIF
C
      CALL MIOWAIT(KU)
C
C     -------P-----------------------------------------------------------
C
C*       3.   RESET TABLES.
C             ----- -------
C
 300  CONTINUE
      NIONUMB (KU)=0
      NIODN   (KU)=0
      NIODN_STATUS(KU)=0
C
C     -------------------------------------------------------------------
C
C*       4.   CLOSE THE DATASET.
C             ----- --- -------
C
 400  CONTINUE
C
      IF(LRAW(KU)) THEN
         IPTAQTAB = NIO_AQTAB_ADDRESS(KU)
         CALL AQCLOSE(NIOAQTAB,ISTATUS)
         IF(ISTATUS.NE.0.AND.LTRACE) THEN
            PRINT *,' MIOCLOSE: AQCLOSE RETURN STATUS ',ISTATUS
         ENDIF
      ENDIF
C
C     -------------------------------------------------------------------
C
C*       5.   RETURN MEMORY
C             ------ ------
C
 500  CONTINUE
      IBASE=NIO_BASE_ADDRESS(KU)
      IABORT=0
      CALL HPDEALLC(IBASE,IERR,IABORT)
      IF(IERR.NE.0) THEN
         PRINT *,' MIOCLOSE: HPDEALLC ERROR CODE ',IERR
         CALL ABORT
      ENDIF
C
      RETURN
      END
