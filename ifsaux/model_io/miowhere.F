      FUNCTION MIOWHERE( KU , KREC )
C
C**** *MIOWHERE*   -  RETURN REFERENCE CODE OF BUFFER CONTAINING RECORD
C
C        *GLENN *CARVER      *ECMWF*       05/08/86
C        *DAVID *DENT        *ECMWF*       15/08/89
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT SEARCH THE BUFFERS FOR THE GIVEN RECORD AND RETURN THE BUFFER
C     REFERENCE CODE.
C
C**   INTERFACE.
C     ----------
C
C         *IREF=MIOWHERE(KU,KREC)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KREC*    -  RECORD NUMBER REQUIRED
C           *IREF*    -  (FUNCTION VALUE) = BUFFER REFERENCE CODE
C                                         = -999 IF RECORD NOT FOUND
C
C     METHOD.
C     -------
C                  SEARCH FOR BUFFER CONTAINING RECORD
C                  RETRIEVE REFERENCE CODE
C                  RETURN -999 IF RECORD IS NOT IN A BUFFER
C
C     EXTERNALS.
C     ----------
C
C      *ISRCHEQ*  -  CRAY LIBRARY FUNCTION, TABLE LOOKUP.
C
C     REFERENCE.
C     ----------
C                     NONE.
C
C     MODIFICATIONS.
C     --------------
C                     NONE.
C
C------------------------------------------------------------------------
C
#include "paramio.h"
#include "comiodbg.h"
#include "comiotab.h"
C
C     -------------------------------------------------------------------
C
C*       1.   CHECK PARAMETER
C             ----- ---------
C
 100  CONTINUE
      IF(KU.LT.1.OR.KU.GT.NIO_TABLE_ENTRIES) THEN
         ICODE=-999
         RETURN
      ENDIF
      LTRACE=LTR(KU)
C
      IF(LTRACE.AND.(KREC.LE.0.OR.KREC.GT.NIOMXREC(KU))) THEN
         ICODE=-999
         RETURN
      ENDIF
C
C*       2.   SEARCH BUFFERS.
C             ------ -------
C
 200  CONTINUE
      IBUF=ISRCHEQ(NIONUMB(KU),NIORECNO(1,KU),1,KREC)
      IF(IBUF.LE.NIONUMB(KU)) THEN
         ICODE=IBUF
      ELSE
         ICODE=-999
      ENDIF
C
C     -------------------------------------------------------------------
C
      MIOWHERE=ICODE
C
      RETURN
      END
