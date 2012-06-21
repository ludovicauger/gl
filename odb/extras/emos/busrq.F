      SUBROUTINE BUSRQ(KREQ,KRQL,KRQ,RQV,KERR)
C
C**** *BUSRQ*
C
C
C     PURPOSE.
C     --------
C          SET LIST OF BUFR TABLE B ELEMENT REFERENCES
C     FOR PARTIAL EXPANSION.
C
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *BUSRQ(KREQ,KRQL,KRQ,RQV,KERR)*
C
C        INPUT :
C               *KREQ*    -  FLAG
C                            BIT NUMBER     MEANING
C                                1        - 0 NO BIT MAP DELIVERED TO USER
C                                           1    BIT MAP DELIVERED TO USER
C                                2        - 0 NO PARTIAL EXPANSION
C                                           1    PARTIAL EXPANSION
C                                3        - 0 NO Q/C REQUIRED
C                                         - 1    Q/C REQUIRED
C                                4        - 0 NO STATISTICS REQUIRED
C                                         - 1    STATISTICS
C                                5        - 0 NO DIFFRENCE STATISTICS
C                                         - 1    DIFFERENCE STATISTICS
C                                6        - 0 NO SUBSTITUTED VALUES
C                                         - 1    SUBSTITUTED VALUES
C               *KRQL*    -  NUMBER OF REQUESTED ELEMENTS
C               *KRQ*     -  LIST OF REQUESTED TABLE B REFERENCE
C               *RQV*     -  LIST OF VALUES SIGNIFYING REQUESTED ELEMENT
C                            (SAY PRESSURE  AT 50000 PA)
C        OUTPUT:
C               *KERR*    -  RETURNED ERROR CODE
C
C
C     METHOD.
C     -------
C
C          NONE.
C
C
C     EXTERNALS.
C     ----------
C
C          NONE.
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       15/01/91.
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
C
C
#include "bpar.h"
C
#include "bcomunit.h"
#include "bcomreq.h"
#include "bcomdefc.h"
      DIMENSION KRQ  (*),RQV(*),KREQ(*)
C
C     ------------------------------------------------------------------
C*          1. MOVE REQUESTED ELEMENTS INTO COMMON BLOCK /COMREQ/.
C              ---------------------------------------------------
      IF (LHOOK) CALL DR_HOOK('BUSRQ',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUSRQ',1,ZHOOK_HANDLE)
      IF(KERR.GT.0) RETURN
C
      CUSER='USER'
C
      NRQL=KRQL
      NREQ(1)=KREQ(1)
      NREQ(2)=KREQ(2)
C
      DO 101 I=1,KRQL
      NRQ(I)=KRQ(I)
      RQVAL(I)=RQV(I)
 101  CONTINUE
C
      IF (LHOOK) CALL DR_HOOK('BUSRQ',1,ZHOOK_HANDLE)
      RETURN
      END
