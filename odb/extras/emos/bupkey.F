      SUBROUTINE BUPKEY( KEY,KSEC1,KSEC2,KERR )
C
C**** *BUPKEY*
C
C
C     PURPOSE.
C     --------
C          PACK LOCAL ECMWF INFORMATION (RDB KEY) INTO KSEC2 ARRAY.
C
C
C**   INTERFACE.
C     ----------
C          *CALL* *BUPKEY(KEY,KSEC1,KSEC2,KERR)*
C
C        INPUT :
C               *KEY*     -  ARRAY CONTAINING RDB INFORMATION
C                            KEY( 1)-- LENGTH OF SECTION 2 (BYTES)
C                            KEY( 2)-- RDB TYPE
C                            KEY( 3)-- RDB SUBTYPE
C                            KEY( 4)-- YEAR
C                            KEY( 5)-- MONTH
C                            KEY( 6)-- DAY
C                            KEY( 7)-- HOUR
C                            KEY( 8)-- MINUTE
C                            KEY( 9)-- SECOND
C                            KEY(10)-- LONGITUDE1
C                            KEY(11)-- LATITUDE1
C                            KEY(12)-- LONGITUDE2
C                            KEY(13)-- LATITUDE2
C                            KEY(14)-- NUMBER OF SUBSETS
C                            KEY(15)-- IDENT (NUMERIC)
C                            KEY(16)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(17)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(18)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(19)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(20)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(21)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(22)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(23)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(24)-- IDENT ( CCITTIA5) ONE CHARACTER
C                            KEY(25)-- TOTAL BUFR MESSAGE LENGTH
C                            KEY(26)-- DAY    (RDB INSERTION)
C                            KEY(27)-- HOUR   (RDB INSERTION)
C                            KEY(28)-- MINUTE (RDB INSERTION)
C                            KEY(29)-- SECOND (RDB INSERTION)
C                            KEY(30)-- DAY    (MDB INSERTION)
C                            KEY(31)-- HOUR   (MDB INSERTION)
C                            KEY(32)-- MINUTE (MDB INSERTION)
C                            KEY(33)-- SECOND (MDB INSERTION)
C                            KEY(34)-- CORRECTION NUMBER
C                            KEY(35)-- PART
C                            KEY(36)-- 0
C                            KEY(37)-- CORRECTION NUMBER
C                            KEY(38)-- PART
C                            KEY(39)-- 0
C                            KEY(40)-- CORRECTION NUMBER
C                            KEY(41)-- PART
C                            KEY(42)-- 0
C                            KEY(43)-- CORRECTION NUMBER
C                            KEY(44)-- PART
C                            KEY(45)-- 0
C                            KEY(46)-- THE LOWEST Q/C % CONFIDENCE
C               *KSEC1*   -  ARRAY CONTAINING SECTION 1 INFORMATION
C                            KSEC1( 1)-- LENGTH OF SECTION 1 (BYTES)
C                            KSEC1( 2)-- BUFR EDITION NUMBER
C                            KSEC1( 3)-- ORIGINATING CENTRE
C                            KSEC1( 4)-- UPDATE SEQUENCE NUMBER
C                            KSEC1( 5)-- FLAG (PRESENCE OF SECTION 2)
C                            KSEC1( 6)-- BUFR MESSAGE TYPE
C                            KSEC1( 7)-- BUFR MESSAGE SUBTYPE
C                            KSEC1( 8)-- VERSION NUMBER OF LOCAL TABLE USED
C                            KSEC1( 9)-- YEAR
C                            KSEC1(10)-- MONTH
C                            KSEC1(11)-- DAY
C                            KSEC1(12)-- HOUR
C                            KSEC1(13)-- MINUTE
C                            KSEC1(14)-- BUFR MASTER TABLE
C                            KSEC1(15)-- VERSION NUMBER OF MASTER TABLE USED
C                            KSEC1(16) TO KSEC1(JSEC1) - LOCAL ADP CENTRE
C                                        INFORMATION(PACKED FORM)
C        OUTPUT:
C               *KSEC2*   -  ARRAY CONTAINING SECTION 2 INFORMATION
C                            KSEC2( 1)-- LENGTH OF SECTION 2 (BYTES)
C                            KSEC2( 2) TO KSEC2(JSEC2) LOCAL ADP CENTRE
C                                        INFORMATION(PACKED FORM)
C               *KERR*    -  RETURNED ERROR CODE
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
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       17/01/91.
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
#include "bcmwork.h"
#include "bcmdefc.h"
C
      DIMENSION KSEC1(JSEC1),KSEC2(JSEC2),KEY(JKEY)
      DIMENSION IDUM(8),KSEC3(JSEC3)
C
      DATA IDUM/8*0/

C
C*          1.  PACK LOCAL ADP CENTRE INFORMATION INTO KSEC2 ARRAY.
C                --------------------------------------------------
C
      IF (LHOOK) CALL DR_HOOK('BUPKEY',0,ZHOOK_HANDLE)
      KERR=0
C     
      IF(CECMWF.NE.'ECMF') THEN
         CALL BUIVAR(KERR)
         CECMWF='ECMF'
      END IF

C
C      IF(KSEC1(3).EQ.98) THEN
         IW=2
         IB=0
         CALL BUPCK(NBPW,KSEC2(IW),KEY(2)       ,IW,IB, 8,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(2).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(3)       ,IW,IB, 8,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(3).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(4)       ,IW,IB,12,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(4).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(5)       ,IW,IB, 4,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(5).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(6)       ,IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(6).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(7)       ,IW,IB, 5,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(7).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(8)       ,IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(8).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(9)       ,IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(9).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),0            ,IW,IB, 1,KERR)
         IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
         IF(KERR.GT.0) RETURN
         CALL BUPCK(NBPW,KSEC2(IW),KEY(10)      ,IW,IB,26,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(10).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),0            ,IW,IB, 6,KERR)
         IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
         IF(KERR.GT.0) RETURN
         CALL BUPCK(NBPW,KSEC2(IW),KEY(11)      ,IW,IB,25,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(11).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),0            ,IW,IB, 7,KERR)
         IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
         IF(KERR.GT.0) RETURN
C
         IF(KEY(14).GT.1.OR.KEY(2).EQ.2.OR.KEY(2).EQ.3
     1      .OR.KEY(2).EQ.12.OR.KEY(2).EQ.8) THEN
            CALL BUPCK(NBPW,KSEC2(IW),KEY(12)   ,IW,IB,26,KERR)
            IF(KERR.GT.0) THEN
               WRITE(KNTN,*)  'ERROR PACKING KEY(12).'
               IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               RETURN
            END IF
            CALL BUPCK(NBPW,KSEC2(IW),0         ,IW,IB, 6,KERR)
            IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            IF(KERR.GT.0) RETURN
            CALL BUPCK(NBPW,KSEC2(IW),KEY(13)   ,IW,IB,25,KERR)
            IF(KERR.GT.0) THEN
               WRITE(KNTN,*)  'ERROR PACKING KEY(13).'
               IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               RETURN
            END IF
            CALL BUPCK(NBPW,KSEC2(IW),0         ,IW,IB, 7,KERR)
            IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            IF(KERR.GT.0) RETURN
            IF(KEY(14).GT.255.OR.KEY(3).GE.121.AND.KEY(3).LE.130) THEN
               CALL BUPCK(NBPW,KSEC2(IW),KEY(14),IW,IB,16,KERR)
               IF(KERR.GT.0) THEN
                  WRITE(KNTN,*)  'ERROR PACKING KEY(14).'
                  IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
                  RETURN
               END IF
               CALL BUPCK(NBPW,KSEC2(IW),KEY(15),IW,IB,16,KERR)
               IF(KERR.GT.0) THEN
                  WRITE(KNTN,*)  'ERROR PACKING KEY(15).'
                  IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
                  RETURN
               END IF
               CALL BUPKS(NBPW,KSEC2(IW),IDUM  ,IW,IB,8,0,4,KERR)
               IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               IF(KERR.GT.0) RETURN
               CALL BUPCK(NBPW,KSEC2(IW),0      ,IW,IB, 8,KERR)
               IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               IF(KERR.GT.0) RETURN
            ELSE
               CALL BUPCK(NBPW,KSEC2(IW),KEY(14),IW,IB, 8,KERR)
               IF(KERR.GT.0) THEN
                  WRITE(KNTN,*)  'ERROR PACKING KEY(14).'
                  IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
                  RETURN
               END IF
               CALL BUPCK(NBPW,KSEC2(IW),KEY(15),IW,IB,16,KERR)
               IF(KERR.GT.0) THEN
                  WRITE(KNTN,*)  'ERROR PACKING KEY(15).'
                  IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
                  RETURN
               END IF
               CALL BUPKS(NBPW,KSEC2(IW),IDUM      ,IW,IB,8,0,4,KERR)
               IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               IF(KERR.GT.0) RETURN
               CALL BUPCK(NBPW,KSEC2(IW),0      ,IW,IB,16,KERR)
               IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               IF(KERR.GT.0) RETURN
            END IF
            GO TO 140
         ELSE
            CALL BUPKS(NBPW,KSEC2(IW),KEY(16),IW,IB,8,0,9,KERR)
            IF(KERR.GT.0) THEN
               WRITE(KNTN,*)  'ERROR PACKING KEY(16).'
               IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
               RETURN
            END IF
            CALL BUPKS(NBPW,KSEC2(IW),IDUM(1),IW,IB,8,0,8,KERR)
            IF(KERR.GT.0 .AND. LHOOK)
     $   CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            IF(KERR.GT.0) RETURN
         END IF
C
C
C*          1.4 SUB KEY INFORMATION.
C               --------------------
 140  CONTINUE
C
         CALL BUPCK(NBPW,KSEC2(IW),KEY(25),IW,IB,16,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(25).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(26),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(26).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(27),IW,IB, 5,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(27).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(28),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(28).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(29),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(29).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),0      ,IW,IB, 1,KERR)
         IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
         IF(KERR.GT.0) RETURN
C
         CALL BUPCK(NBPW,KSEC2(IW),KEY(30),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(30).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(31),IW,IB, 5,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(31).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(32),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(32).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(33),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(33).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),0      ,IW,IB, 1,KERR)
         IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
         IF(KERR.GT.0) RETURN
         CALL BUPCK(NBPW,KSEC2(IW),KEY(34),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(34).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(35),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(35).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(36),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(36).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(37),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(37).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(38),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(38).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(39),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(39).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(40),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(40).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(41),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(41).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(42),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(42).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(43),IW,IB, 6,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(43).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(44),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(44).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(45),IW,IB, 1,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(45).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
         CALL BUPCK(NBPW,KSEC2(IW),KEY(46),IW,IB, 8,KERR)
         IF(KERR.GT.0) THEN
            WRITE(KNTN,*)  'ERROR PACKING KEY(46).'
            IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
            RETURN
         END IF
C
C      ELSE
C         WRITE(KNTN,'(1H )')
C         WRITE(KNTN,'(1H ,A)') 'BUPKEY : KEY DEFINITION NOT PACKED.'
C         WRITE(KNTN,'(1H )')
C      END IF
C
      IF (LHOOK) CALL DR_HOOK('BUPKEY',1,ZHOOK_HANDLE)
      RETURN
      END
