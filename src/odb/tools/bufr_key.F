      PROGRAM BUFRKEY
!
!**** *BUFRKEY*
!
!
!     PURPOSE.
!     --------
!         PRINTS BUFR SECTION 2 RDB KEY CONTENT.
!
!
!**   INTERFACE.
!     ----------
!
!          NONE.
!
!     METHOD.
!     -------
!
!          NONE.
!
!
!     EXTERNALS.
!     ----------
!
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL BUPRS0
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!          M. DRAGOSAVAC    *ECMWF*       15/09/87.
!
!
!     MODIFICATIONS.
!     --------------
!
!          NONE.
!
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
!Disable because iargc() issue      IMPLICIT NONE
!
#include "bpar.h"
!
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=JELEM
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=JWORK
      INTEGER(KIND=JPIM) :: KTDEXP(JELEM)
      INTEGER(KIND=JPIM) :: KTDLST(JELEM)
      INTEGER(KIND=JPIM) :: I,IERR,II,IOBS,IRET,IUNIT,IUNIT1,J
      INTEGER(KIND=JPIM) :: KBOXR(JELEM*4)
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KERR
      INTEGER(KIND=JPIM) :: KREQ(2)
      INTEGER(KIND=JPIM) :: KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KRQL
      INTEGER(KIND=JPIM) :: N,NARG,NBYTPW,NPACK,NR,NVIND
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      REAL(KIND=JPRB) :: EPS
      REAL(KIND=JPRB) :: RQV(KELEM)
      REAL(KIND=JPRB) :: RVIND
      REAL(KIND=JPRB) :: VALS(KVALS)
      REAL(KIND=JPRB) :: VALUE(KVALS)
      REAL(KIND=JPRB) :: VALUES(KVALS)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
!     1          JSEC4=   2,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL=8192,
!     2          JBPW =  32,JTAB =1000,JCTAB=120,JCTST=1800,JCTEXT=1200,
!     3          JWORK=80000,JKEY=46,JBYTE=80000)
!C
!      PARAMETER (KELEM=20000)
!      PARAMETER (KVALS=80000)
!RJ #include "bpar.h"
!
      CHARACTER(LEN=256) :: CF
      CHARACTER(LEN=256) :: CARG(2)
      CHARACTER(LEN=64) :: CNAMES(KELEM)
      CHARACTER(LEN=64) :: CBOXN(JELEM*4)
      CHARACTER(LEN=24) :: CUNITS(KELEM)
      CHARACTER(LEN=24) :: CBOXU(JELEM*4)
      CHARACTER(LEN=80) :: CVALS(KVALS)
      CHARACTER(LEN=80) :: CVAL(KVALS)
      CHARACTER(LEN=80) :: YENC
!
      EXTERNAL :: GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUFRKEY',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      NBYTPW=JBPW/8
      RVIND=1.7E38_JPRB
      NVIND=2147483647
      IOBS=0
      EPS=10.E-10_JPRB
      NPACK=0
!
!     INPUT FILE NAME
!
!
!     GET INPUT AND OUTPUT FILE NAME.
!
      NARG=IARGC()
!
      IF(NARG.NE.2) THEN
         PRINT*,'USAGE -- bufr_key -i infile '
         STOP
      END IF
!
      DO 101 J=1,NARG
      CALL GETARG(J,CARG(J))
 101  CONTINUE
!
      IF(CARG(1).EQ.'-i') THEN
         CF=CARG(2)
      ELSE
          PRINT*,'USAGE -- bufr_key -i infile '
          STOP
      END IF
!
      II=INDEX(CF,' ')
      KRQL=0
      NR=0
      KREQ(1)=0
      KREQ(2)=0
      DO 103 I=1,KELEM
      RQV(I)=RVIND
      KRQ(I)=NVIND
 103  CONTINUE
!
!*          1.2 OPEN FILE CONTAINING BUFR DATA.
!               -------------------------------
 120  CONTINUE
!
      IRET=0
      CALL PBOPEN(IUNIT,CF(1:II),'R',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
!     -----------------------------------------------------------------
!*          3.  READ BUFR MESSAGE.
!               ------------------
 300  CONTINUE
!
      IERR=0
      KBUFL=0
!
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBUFL,KBUFL,IRET)
      IF(IRET.EQ.-1) THEN
!         IF(N.NE.0) GO TO 600
         PRINT*,'NUMBER OF SUBSETS     ',IOBS
         PRINT*,'NUMBER OF MESSAGES    ',N
         STOP 'EOF'
      END IF
      IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM'
      IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
      N=N+1
!      PRINT*,'----------------------------------',N
      KBUFL=KBUFL/NBYTPW+1
      IF(N.LT.NR) GO TO 300
!
!     -----------------------------------------------------------------
!*          4. EXPAND BUFR MESSAGE.
!              --------------------
 400  CONTINUE
!
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
      IF(KERR.NE.0) THEN
         PRINT*,'ERROR IN BUS012: ',KERR
         PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
         KERR=0
         GO TO 300
      END IF
!
 440  CONTINUE
!
!              AT ECMWF SECTION 2 CONTAINS RDB KEY.
!              SO UNPACK KEY
!
      IF(KSEC1(9).NE.96.OR.KSEC1(10).NE.4.OR.                           &
     &   KSEC1(11).NE.8) THEN
         PRINT*,'----------------------------------',N

      CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!
!              PRINT KEY
!
      CALL BUPRS2(KSUP ,KEY)
      END IF
!
      GO TO 300
!     -----------------------------------------------------------------
!
 900  CONTINUE
!
      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(IUNIT1,IRET)
!
      IF (LHOOK) CALL DR_HOOK('BUFRKEY',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFRKEY
