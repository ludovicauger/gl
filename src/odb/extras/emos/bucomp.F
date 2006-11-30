      SUBROUTINE BUCOMP(KST,KEND,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,
     1                  KSEC4,KELEM,CNAMES,CUNITS,KVALS,VALUES,
     2                  CVALS,KTDLEN,KTDLST,KTDEXL,KTDEXP,
     3                  KBUFL,KBUFR,KERR)
C
C**** *BUCOMP*
C
C
C     PURPOSE.
C     --------
C         PACK NUMBER OF SUBSETS STARTING AT KST AND ENDING AT KEND
C         IN A COMPRESSED FORM.
C
C
C**   INTERFACE.
C     ----------
C
C          *CALL BUCOMP(KST,KEND,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,
C     1                  KSEC4,KELEM,CNAMES,CUNITS,KVALS,VALUES,
C     2                  CVALS,KTDLEN,KTDLST,KTDEXL,KTDEXP,
C     3                  KBUFL,KBUFR,KERR)*
C
C     METHOD.
C     -------
C
C          THE EXPANDED BUFR MESSAGE IS PACKED GIVEN STARING AND 
C          ENDING SUBSET INDEX.
C
C
C     EXTERNALS.
C     ----------
C
C          BUFR SOFTWARE
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       05/05/95.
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
#include "bpar.h"
C
C 
      DIMENSION KBUFR(*)
      DIMENSION KSUP(*)  ,KSEC0(*),KSEC1(*)
      DIMENSION KSEC2(*),KSEC3(*),KSEC4(*)
      DIMENSION IKEY  (JKEY)
C
      DIMENSION ISUP(JSUP)  ,ISEC0(JSEC0),ISEC1(JSEC1)
      DIMENSION ISEC2(JSEC2),ISEC3(JSEC3),ISEC4(JSEC4)

C
      DIMENSION VALUES(*),VALUE(JWORK)
      DIMENSION KTDLST(*),KTDEXP(*)
C
      DIMENSION KDATA(200)
C
      CHARACTER*64 CNAMES(*)
      CHARACTER*24 CUNITS(*)
      CHARACTER*80 CVALS(*)
      CHARACTER*80 CVAL(JELEM)
C
C                                                                       
C     ------------------------------------------------------------------
C*          1. INITIALIZE CONSTANTS AND VARIABLES.
C              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUCOMP',0,ZHOOK_HANDLE)
 100  CONTINUE
C
C     MISSING VALUE INDICATOR
C 
      IF(KERR.NE.0 .AND. LHOOK) CALL DR_HOOK('BUCOMP',1,ZHOOK_HANDLE)
      IF(KERR.NE.0) RETURN
C
      KERR=0
C
      RVIND=1.7E38
      NVIND=2147483647
      IOBS=0
      EPS=10.E-10
C
      DO 101 I=1,JSUP
      ISUP(I)=KSUP(I)
 101  CONTINUE
C
      DO 102 I=1,JSEC0
      ISEC0(I)=KSEC0(I)
 102  CONTINUE
C
      DO 103 I=1,JSEC1
      ISEC1(I)=KSEC1(I)
 103  CONTINUE
C
      DO 104 I=1,JSEC2
      ISEC2(I)=KSEC2(I)
 104  CONTINUE
C
      DO 105 I=1,JSEC3
      ISEC3(I)=KSEC3(I)
 105  CONTINUE
C
      DO 106 I=1,JSEC4 
      ISEC4(I)=KSEC4(I)
 106  CONTINUE
C
C
C     ----------------------------------------------------------------- 
C*          2. SET REQUEST FOR EXPANSION.
C              --------------------------
 200  CONTINUE
C
      KERR=0
C
C     -----------------------------------------------------------------
C*          3. COLLECT DATA FOR REPACKING.
C              ---------------------------
 300  CONTINUE
C      
      KKK=0
      NPACK=KEND-KST+1
      III=0
      DO 302 II=KST,KEND
      III=III+1
      DO 301 I=1,ISUP(5)
      IN=I+(II-1)*KELEM
      IO=I+(III-1)*KELEM
C
      IF(CUNITS(I).EQ.'CCITTIA5') THEN
         IPOS =NINT(VALUES(IN)/1000.)
         ICH=NINT(VALUES(IN)-IPOS*1000)
         KKK=KKK+1
         VALUE(IO)=KKK*1000+ICH
         CVAL(KKK)=CVALS(IPOS)
      ELSE
         VALUE(IO)=VALUES(IN)
      END IF
 301  CONTINUE
 302  CONTINUE
C
C     -----------------------------------------------------------------
C*          4. PACK BUFR MESSAGE BACK INTO BUFR.
C              ---------------------------------
 400  CONTINUE
C
    
      ISEC1(8)=1
      ISEC3(3)=NPACK
      ISEC3(4)=128            ! NO COMPRESSION
      IF(NPACK.GT.1)  ISEC3(4)=192
      KBUFL=JBUFL
C
C     GET REPLICATION FACTORS
C
      KK=0
      DO 401 K=1,ISUP(5)
      IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002.OR.
     1   KTDEXP(K).EQ.31011.OR.KTDEXP(K).EQ.31012) THEN
         KK=KK+1
         KDATA(KK)=NINT(VALUE(K))
      END IF
 401  CONTINUE
C
      KDLEN=2
      IF(KK.NE.0) KDLEN=KK
C
C     ------------------------------------------------------------------
C*          5. REPACK RDB KEY.
C              --------------
 500  CONTINUE
C
      CALL BUUKEY(ISEC1,ISEC2,IKEY,ISUP,KERR)
      IF(KERR.NE.0 .AND. LHOOK) CALL DR_HOOK('BUCOMP',1,ZHOOK_HANDLE)
      IF(KERR.NE.0) RETURN
C
      CALL BUCRKEY(KELEM,KTDEXP,ISUP,ISEC1,ISEC3,IKEY,
     1             VALUE,CVAL,KERR)
      IF(KERR.NE.0 .AND. LHOOK) CALL DR_HOOK('BUCOMP',1,ZHOOK_HANDLE)
      IF(KERR.NE.0) RETURN
C
      CALL BUPKEY(IKEY,ISEC1,ISEC2,KERR)
      IF(KERR.NE.0 .AND. LHOOK) CALL DR_HOOK('BUCOMP',1,ZHOOK_HANDLE)
      IF(KERR.NE.0) RETURN
C
C
C            6. ENCODE DATA INTO BUFR MESSAGE.
C               ------------------------------
C
      CALL BUFREN( ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,
     1             KTDLEN,KTDLST,KDLEN,KDATA,KELEM,
     2             KVALS,VALUE,CVAL,KBUFL,KBUFR,KERR)
C
      IF (LHOOK) CALL DR_HOOK('BUCOMP',1,ZHOOK_HANDLE)
      RETURN
      END
