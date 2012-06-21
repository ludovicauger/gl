      FUNCTION MIORUSER( KU , KREC  )
C
C**** *MIORUSER*   -  RETURN NUMBER OF USERS YET TO USE RECORD
C
C        *MATS* *HAMRUD      *ECMWF*       29/09/90
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO RETURN THE NUMBER OF TIMES THE
C     RECORD *KREC* IN DATASET *KU* WILL STILL BE REQUESTED
C
C**   INTERFACE.
C     ----------
C
C         *IUSER=MIORUSER(KU,KREC)*
C
C           *KU*      -  DATASET REFERENCE SUPPLIED BY *MIOOPEN*
C           *KREC*    -  RECORD NUMBER
C           *IUSER*   -  (FUNCTION VALUE) = AS ABOVE
C
C     METHOD.
C     -------
C                  DEDUCT USAGE FROM DIFFERENT TASKS FROM ORIGINAL
C                  USAGE NUMBER
C
C     EXTERNALS.
C     ----------
C
C      NONE
C
C     REFERENCE.
C     ----------
C                     NONE.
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
C
C     -------------------------------------------------------------------
C
C*       1.   SEARCH FOR PARAMETER NAME
C             ------ --- --------- ----
C
 100  CONTINUE
C
      IPTCOUNT = NIO_COUNT_ADDRESS(KU)
      IPTURECS = NIO_URECS_ADDRESS(KU)
C
      IUSERS=NIORECU(KREC)
      DO 105 J=1,NIOTASKS(KU)
      IUSERS=IUSERS-NIOCOUNT(J,KREC)
 105  CONTINUE
C
C     -------------------------------------------------------------------
C
      MIORUSER=IUSERS
C
      RETURN
      END
