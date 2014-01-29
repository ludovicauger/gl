      PROGRAM SPLITBUFR
!
!**** *SPLITBUFR*
!
!
!     PURPOSE.
!     --------
!           SPLITS FILE CONTAINING BUFR DATA INTO FILES
!           ACCORDING TO BUFR SUBTYPES. THE CREATED FILE
!           NAMES ARE "ST" FOLLOWED BY BUFR SUBTYPE NUMBER.
!           (ST1 FOR SYNOP LAND)
!
!
!**   INTERFACE.
!     ----------
!
!         SPLIT_BUFR FILE_NAME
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
!         CALL BUFREX
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!          M. DRAGOSAVAC    *ECMWF*       15/09/94.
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
!Disable because iargc() issue       IMPLICIT NONE
!
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=40000
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=360000
      INTEGER(KIND=JPIM),PARAMETER :: JTYPE=89
!
      INTEGER(KIND=JPIM),PARAMETER :: JSUP  =9
      INTEGER(KIND=JPIM),PARAMETER :: JSEC0 =3
      INTEGER(KIND=JPIM),PARAMETER :: JSEC1 =40
      INTEGER(KIND=JPIM),PARAMETER :: JSEC2 =64
      INTEGER(KIND=JPIM),PARAMETER :: JSEC3 =4
      INTEGER(KIND=JPIM),PARAMETER :: JSEC4 =2
      INTEGER(KIND=JPIM),PARAMETER :: JELEM =40000
      INTEGER(KIND=JPIM),PARAMETER :: JSUBS =400
      INTEGER(KIND=JPIM),PARAMETER :: JCVAL =150
      INTEGER(KIND=JPIM),PARAMETER :: JBUFL =64000
      INTEGER(KIND=JPIM),PARAMETER :: JBPW  =32
      INTEGER(KIND=JPIM),PARAMETER :: JTAB  =1000
      INTEGER(KIND=JPIM),PARAMETER :: JCTAB =120
      INTEGER(KIND=JPIM),PARAMETER :: JCTST =1800
      INTEGER(KIND=JPIM),PARAMETER :: JCTEXT=1200
      INTEGER(KIND=JPIM),PARAMETER :: JWORK =360000
      INTEGER(KIND=JPIM),PARAMETER :: JKEY  =46
      INTEGER(KIND=JPIM),PARAMETER :: JBYTE =256000
      INTEGER(KIND=JPIM) :: I,IEND,IERR,II,IN
      INTEGER(KIND=JPIM) :: IO,IRET,IST,IUN,IUNIT,IUNITC
      INTEGER(KIND=JPIM) :: IZ,IZZ,J,KBUF
      INTEGER(KIND=JPIM) :: IUNIT1(JTYPE)
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(JELEM)
      INTEGER(KIND=JPIM) :: KTDLEN
      INTEGER(KIND=JPIM) :: KTDLST(JELEM)
      INTEGER(KIND=JPIM) :: N,NARG,NBYTES,NFILE,NR
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      INTEGER(KIND=JPIM) :: KSEC17
      REAL(KIND=JPRB) :: RVIND
      REAl(KIND=JPRB) :: VALUES(KVALS)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      CHARACTER(LEN=64) :: CNAMES(KELEM)
      CHARACTER(LEN=24) :: CUNITS(KELEM)
      CHARACTER(LEN=80) :: CVALS(KVALS)
!
      CHARACTER(LEN=80)  :: YENC
      CHARACTER(LEN=256) :: CINFILE
      CHARACTER(LEN=256) :: CF(100)
      CHARACTER(LEN=256) :: COUT
      CHARACTER(LEN=256) :: CARG(100)
      CHARACTER(LEN=5)   :: CFNAME(JTYPE)
!
      DATA CFNAME/'st001','st002','st003','st004','st005',              &
     &            'st006','st007','st008','st009','st010',              &
     &            'st011','st012','st013','st014','st016',              &
     &            'st017','st018','st019','st021','st022',              &
     &            'st023','st031','st049','st051','st053',              &
     &            'st054','st055','st056','st057','st059',              &
     &            'st061','st062','st063','st065','st071',              &
     &            'st072','st073','st075','st082','st083',              &
     &            'st084','st085','st086','st087','st088',              &
     &            'st089','st091','st092','st095','st096',              &
     &            'st097','st101','st102','st103','st104',              &
     &            'st105','st106','st110','st121',                      &
     &            'st122','st123','st124','st125','st126',              &
     &            'st127','st128','st129','st130',                      &
     &            'st131','st132','st133','st136','st137',              &
     &            'st138','st139','st140','st142',                      &
     &            'st143','st144','st145','st157','st159',              &
     &            'st161','st162','st164','st170','st189',              &
     &            'st206','st255'/
!
      EXTERNAL :: GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('SPLITBUFR',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      RVIND=1.7E38
      NBYTES=JBPW/8
!
!     INPUT FILE NAME
!
!
!              GET ARGUMENTS
!
!              1)  INPUT FILE NAME
!
      NARG=IARGC()
      IF(NARG.LT.2) THEN
         PRINT*,'USAGE -- bufr_split -i infiles '
         STOP
      END IF
      NFILE=NARG
!
      DO 104 J=1,NARG
      CALL GETARG(J,CARG(J))
 104  CONTINUE

      II=0
      IO=0
      DO 105 J=1,NARG
      IF(CARG(J).EQ.'-i') THEN
         IN=J
      END IF
 105  CONTINUE
      IF(IN.EQ.0) THEN
          PRINT*,'USAGE -- bufr_split -i infiles '
          STOP
      END IF
!
      IST=IN+1
      IEND=NARG
!
      DO 102 I=1,JTYPE
      COUT=' '
      COUT=CFNAME(I)
      IZZ=INDEX(COUT,' ')
      IZZ=IZZ-1
      CALL PBOPEN(IUNITC,COUT(1:IZZ),'W',IRET)
!     print*,i,' unit=',IUNITC,'-----',COUT(1:IZZ)
      IUNIT1(I)=IUNITC
 102  CONTINUE

!
      NR=0
!
!*          1.2 OPEN FILE CONTAINING BUFR DATA.
!               -------------------------------
 120  CONTINUE
!
      DO 121 IZ=IST,IEND
!
      CINFILE=' '
      CINFILE=CARG(IZ)
      IZZ=INDEX(CINFILE,' ')
      IZZ=IZZ-1
!
      IRET=0
      CALL PBOPEN(IUNIT,CINFILE(1:IZZ),'R',IRET)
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
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUF,IRET)
      IF(IRET.EQ.-1) THEN
         CALL PBCLOSE(IUNIT,IERR)
         GO TO 121
      END IF
      IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM'
      IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
      N=N+1
      KBUFL=KBUF/NBYTES+1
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
         CALL EXIT(2)
      END IF
!
      KSEC17=KSEC1(7)
!
      IF(KSEC1(7).GE.1.AND.KSEC1(7).LE.4) THEN
         KEL=KELEM
         IF(KSUP(6).GT.1) KEL=JWORK/KSUP(6)
!
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,              &
     &              KSEC3 ,KSEC4,                                       &
     &              KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
!
         IF(IERR.NE.0) THEN
            IF(IERR.EQ.45) GO TO 300
!            CALL EXIT(2)
         END IF
!
         CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
         IF(KERR.NE.0) CALL EXIT(2)
!
         KSEC17=KSEC1(7)
         IF(KTDLST(1).EQ.307007) THEN
            KSEC17=5
            DO 402 I=1,KTDLEN
            IF(KTDLST(I).EQ.013022) KSEC17=6
            IF(KTDLST(I).EQ.013021) KSEC17=7
            IF(KTDLST(I).EQ.013020) KSEC17=8
 402        CONTINUE

         ELSE
            DO 401 I=1,KTDLEN
            IF(KTDLST(I).EQ.013022) KSEC17=16
            IF(KTDLST(I).EQ.013021) KSEC17=17
            IF(KTDLST(I).EQ.013020) KSEC17=18
 401        CONTINUE
         END IF
      END IF
!
      IUN=-99
      IF(KSEC17.EQ.  1)IUN=IUNIT1( 1)
      IF(KSEC17.EQ.  2)IUN=IUNIT1( 2)
      IF(KSEC17.EQ.  3)IUN=IUNIT1( 3)
      IF(KSEC17.EQ.  4)IUN=IUNIT1( 4)
      IF(KSEC17.EQ.  5)IUN=IUNIT1( 5)
      IF(KSEC17.EQ.  6)IUN=IUNIT1( 6)
      IF(KSEC17.EQ.  7)IUN=IUNIT1( 7)
      IF(KSEC17.EQ.  8)IUN=IUNIT1( 8)
      IF(KSEC17.EQ.  9)IUN=IUNIT1( 9)
      IF(KSEC17.EQ. 10)IUN=IUNIT1(10)
      IF(KSEC17.EQ. 11)IUN=IUNIT1(11)
      IF(KSEC17.EQ. 12)IUN=IUNIT1(12)
      IF(KSEC17.EQ. 13)IUN=IUNIT1(13)
      IF(KSEC17.EQ. 14)IUN=IUNIT1(14)
      IF(KSEC17.EQ. 16)IUN=IUNIT1(15)
      IF(KSEC17.EQ. 17)IUN=IUNIT1(16)
      IF(KSEC17.EQ. 18)IUN=IUNIT1(17)
      IF(KSEC17.EQ. 19)IUN=IUNIT1(18)
      IF(KSEC17.EQ. 21)IUN=IUNIT1(19)
      IF(KSEC17.EQ. 22)IUN=IUNIT1(20)
      IF(KSEC17.EQ. 23)IUN=IUNIT1(21)
      IF(KSEC17.EQ. 31)IUN=IUNIT1(22)
      IF(KSEC17.EQ. 49)IUN=IUNIT1(23)
      IF(KSEC17.EQ. 51)IUN=IUNIT1(24)
      IF(KSEC17.EQ. 53)IUN=IUNIT1(25)
      IF(KSEC17.EQ. 54)IUN=IUNIT1(26)
      IF(KSEC17.EQ. 55)IUN=IUNIT1(27)
      IF(KSEC17.EQ. 56)IUN=IUNIT1(28)
      IF(KSEC17.EQ. 57)IUN=IUNIT1(29)
      IF(KSEC17.EQ. 59)IUN=IUNIT1(30)
      IF(KSEC17.EQ. 61)IUN=IUNIT1(31)
      IF(KSEC17.EQ. 62)IUN=IUNIT1(32)
      IF(KSEC17.EQ. 63)IUN=IUNIT1(33)
      IF(KSEC17.EQ. 65)IUN=IUNIT1(34)
      IF(KSEC17.EQ. 71)IUN=IUNIT1(35)
      IF(KSEC17.EQ. 72)IUN=IUNIT1(36)
      IF(KSEC17.EQ. 73)IUN=IUNIT1(37)
      IF(KSEC17.EQ. 75)IUN=IUNIT1(38)
      IF(KSEC17.EQ. 82)IUN=IUNIT1(39)
      IF(KSEC17.EQ. 83)IUN=IUNIT1(40)
      IF(KSEC17.EQ. 84)IUN=IUNIT1(41)
      IF(KSEC17.EQ. 85)IUN=IUNIT1(42)
      IF(KSEC17.EQ. 86)IUN=IUNIT1(43)
      IF(KSEC17.EQ. 87)IUN=IUNIT1(44)
      IF(KSEC17.EQ. 88)IUN=IUNIT1(45)
      IF(KSEC17.EQ. 89)IUN=IUNIT1(46)
      IF(KSEC17.EQ. 91)IUN=IUNIT1(47)
      IF(KSEC17.EQ. 92)IUN=IUNIT1(48)
      IF(KSEC17.EQ. 95)IUN=IUNIT1(49)
      IF(KSEC17.EQ. 96)IUN=IUNIT1(50)
      IF(KSEC17.EQ. 97)IUN=IUNIT1(51)
      IF(KSEC17.EQ.101)IUN=IUNIT1(52)
      IF(KSEC17.EQ.102)IUN=IUNIT1(53)
      IF(KSEC17.EQ.103)IUN=IUNIT1(54)
      IF(KSEC17.EQ.104)IUN=IUNIT1(55)
      IF(KSEC17.EQ.105)IUN=IUNIT1(56)
      IF(KSEC17.EQ.106)IUN=IUNIT1(57)

      IF(KSEC17.EQ.110)IUN=IUNIT1(58)
      IF(KSEC17.EQ.121)IUN=IUNIT1(59)
      IF(KSEC17.EQ.122)IUN=IUNIT1(60)
      IF(KSEC17.EQ.123)IUN=IUNIT1(61)
      IF(KSEC17.EQ.124)IUN=IUNIT1(62)
      IF(KSEC17.EQ.125)IUN=IUNIT1(63)
      IF(KSEC17.EQ.126)IUN=IUNIT1(64)
      IF(KSEC17.EQ.127)IUN=IUNIT1(65)
      IF(KSEC17.EQ.128)IUN=IUNIT1(66)
      IF(KSEC17.EQ.129)IUN=IUNIT1(67)
      IF(KSEC17.EQ.130)IUN=IUNIT1(68)
      IF(KSEC17.EQ.131)IUN=IUNIT1(69)
      IF(KSEC17.EQ.132)IUN=IUNIT1(70)
      IF(KSEC17.EQ.133)IUN=IUNIT1(71)
      IF(KSEC17.EQ.136)IUN=IUNIT1(72)
      IF(KSEC17.EQ.137)IUN=IUNIT1(73)
      IF(KSEC17.EQ.138)IUN=IUNIT1(74)
      IF(KSEC17.EQ.139)IUN=IUNIT1(75)
      IF(KSEC17.EQ.140)IUN=IUNIT1(76)
      IF(KSEC17.EQ.142)IUN=IUNIT1(77)
      IF(KSEC17.EQ.143)IUN=IUNIT1(78)
      IF(KSEC17.EQ.144)IUN=IUNIT1(79)
      IF(KSEC17.EQ.145)IUN=IUNIT1(80)
      IF(KSEC17.EQ.157)IUN=IUNIT1(81)
      IF(KSEC17.EQ.159)IUN=IUNIT1(82)
      IF(KSEC17.EQ.161)IUN=IUNIT1(83)
      IF(KSEC17.EQ.162)IUN=IUNIT1(84)
      IF(KSEC17.EQ.164)IUN=IUNIT1(85)
      IF(KSEC17.EQ.170)IUN=IUNIT1(86)
      IF(KSEC17.EQ.189)IUN=IUNIT1(87)
      IF(KSEC17.EQ.206)IUN=IUNIT1(88)
      IF(KSEC17.EQ.255)IUN=IUNIT1(89)
!
      IF(IUN.lt.0) THEN
         PRINT*,'SUBTYPE ',KSEC17,'FOUND.'
         print*,'unit number of iunit1(1)=',iunit1(1)
         GO TO 300
      END IF
!
!           6.3 WRITE PACKED BUFR MESSAGE INTO FILE.
!               ------------------------------------
 630  CONTINUE
!
      IERR=0
      CALL PBWRITE(IUN,KBUFF,KBUF,IERR)
      IF(IRET.EQ.-1) THEN
         PRINT*,'ERROR DURING WRITE ON OUTPUT FILE'
         CALL EXIT(2)
      END IF
!
      GO TO 300
!
 121  CONTINUE
!     -----------------------------------------------------------------
!
 900  CONTINUE
!
      PRINT*,'NUMBER OF MESSAGES PROCESSED ',N
!
      IF (LHOOK) CALL DR_HOOK('SPLITBUFR',1,ZHOOK_HANDLE)
      ENDPROGRAM SPLITBUFR
