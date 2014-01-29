      PROGRAM BUFR
!
!**** *BUFR*
!
!
!     PURPOSE.
!     --------
!         EXAMPLE OF USING BUFR UNPACKING/PACKING SOFTWARE.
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
!Disable because iargc() issue       IMPLICIT NONE
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      INTEGER(KIND=JPIM),PARAMETER :: JSUP  =9
      INTEGER(KIND=JPIM),PARAMETER :: JSEC0 =3
      INTEGER(KIND=JPIM),PARAMETER :: JSEC1 =40
      INTEGER(KIND=JPIM),PARAMETER :: JSEC2 =64
      INTEGER(KIND=JPIM),PARAMETER :: JSEC3 =4
      INTEGER(KIND=JPIM),PARAMETER :: JSEC4 =2
      INTEGER(KIND=JPIM),PARAMETER :: JELEM =20000
      INTEGER(KIND=JPIM),PARAMETER :: JSUBS =400
      INTEGER(KIND=JPIM),PARAMETER :: JCVAL =150
      INTEGER(KIND=JPIM),PARAMETER :: JBUFL =20000
      INTEGER(KIND=JPIM),PARAMETER :: JBPW  =32
      INTEGER(KIND=JPIM),PARAMETER :: JTAB  =1000
      INTEGER(KIND=JPIM),PARAMETER :: JCTAB =120
      INTEGER(KIND=JPIM),PARAMETER :: JCTST =1800
      INTEGER(KIND=JPIM),PARAMETER :: JCTEXT=1200
      INTEGER(KIND=JPIM),PARAMETER :: JWORK =80000
      INTEGER(KIND=JPIM),PARAMETER :: JKEY  =46
      INTEGER(KIND=JPIM),PARAMETER :: JBYTE =80000
!
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=20000
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=80000
!
      INTEGER(KIND=JPIM) :: I,ICH,ICODE,ICOMPRESS
      INTEGER(KIND=JPIM) :: IEL,IEND,IERR,II,ILEN,IN,IK
      INTEGER(KIND=JPIM) :: IRET,IOBS,IPOS,IST,IUNIT,IUNIT1,J
      INTEGER(KIND=JPIM) :: K,KAPP,KBOX
      INTEGER(KIND=JPIM) :: KBOXR(JELEM*4)
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KDLEN
      INTEGER(KIND=JPIM) :: KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KK,KKK,KLEN,KPMISS,KPRUS
      INTEGER(KIND=JPIM) :: KREQ(2)
      INTEGER(KIND=JPIM) :: KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KRQL
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(JELEM)
      INTEGER(KIND=JPIM) :: KTDLEN
      INTEGER(KIND=JPIM) :: KTDLST(JELEM)
      INTEGER(KIND=JPIM) :: N,NARG,NCOM,NR,NVIND,NBYTPW,NPACK
      LOGICAL :: OCOMP,OO,OPRT,OSEC3,OENC
      CHARACTER(LEN=8) :: YCOMP,YCODC
      REAL(KIND=JPRB) :: EPS,RVIND
      REAL(KIND=JPRB) :: RQV(KELEM)
      REAL(KIND=JPRB) :: VAL
      REAL(KIND=JPRB) :: VALS(KVALS)
      REAL(KIND=JPRB) :: VALUE(KVALS)
      REAL(KIND=JPRB) :: VALUES(KVALS)
!
      CHARACTER(LEN=256) :: CF
      CHARACTER(LEN=256) :: COUT
      CHARACTER(LEN=256) :: CARG(4)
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
      IF (LHOOK) CALL DR_HOOK('BUFR',0,ZHOOK_HANDLE)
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
      N=0
      OO=.FALSE.
!
!     INPUT FILE NAME
!
!     GET INPUT AND OUTPUT FILE NAME.
!
      NARG=IARGC()
!
      IF(NARG.NE.2) THEN
         PRINT*,'USAGE -- bufr_decode -i infile '
         STOP
      END IF
!
      DO 101 J=1,NARG
      CALL GETARG(J,CARG(J))
 101  CONTINUE
!
      IF(CARG(1).NE.'-i'.OR.                                            &
     &   CARG(2).EQ.' ') THEN
         PRINT*,'USAGE -- bufr_decode -i infile '
         STOP
      END IF
!
      CF=CARG(2)
      II=INDEX(CF,' ')
      II=II-1
!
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
!      CALL PBOPEN(IUNIT1,COUT,'W',IRET)
!      IF(IRET.EQ.-1) STOP 'OPEN FAILED ON BUFR.DAT'
!      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
!      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
!     -----------------------------------------------------------------
!*          2. SET REQUEST FOR EXPANSION.
!              --------------------------
 200  CONTINUE
!
      OPRT=.FALSE.
      OENC=.FALSE.
      WRITE(*,'(A,$)') ' DO YOU WANT TO PRINT( Y/N ) : '
      READ (*,'(A)') YENC
      IF(YENC(1:1).EQ.'Y'.OR.YENC(1:1).EQ.'y') THEN
         OPRT=.TRUE.
      END IF
      ICODE=0
      WRITE(*,'(A,$)') ' CODE TABLES TO BE PRINTED ( Y/N ) : '
      READ (*,'(A)') YCODC
      IF(YCODC(1:1).EQ.'Y'.OR.YCODC(1:1).EQ.'y') THEN
         ICODE=1
      END IF
      WRITE(*,'(A,$)') ' DO YOU WANT ENCODING( Y/N ) : '
      READ (*,'(A)') YENC
      IF(YENC(1:1).EQ.'Y'.OR.YENC(1:1).EQ.'y') THEN
          OENC=.TRUE.
         WRITE(*,'(A,$)') ' NUMBER OF SUBSETS TO PACK : '
         READ(*,'(BN,I4)')   NCOM
         OCOMP=.FALSE.
         WRITE(*,'(A,$)') ' DO YOU WANT COMPRESSION( Y/N ) : '
         READ (*,'(A)') YCOMP
         IF(YCOMP(1:1).EQ.'Y'.OR.YCOMP(1:1).EQ.'y') OCOMP=.TRUE.
      END IF
      WRITE(*,'(A,$)') ' RECORD NUMBER TO START FROM : '
      READ(*,'(BN,I6)')   NR
!
 201  CONTINUE
!
      WRITE(*,'(A,$)') ' REQUESTED ELEMENT : '
      READ(*,'(BN,I6)')   IEL
      WRITE(*,'(A,$)') ' REQUESTED VALUE   : '
      READ(*,'(BN,F12.2)')   VAL
      IF(IEL.EQ.0) THEN
         KRQL=J
      ELSE
         J=J+1
         KRQ(J)=IEL
         RQV(J)=VAL
         IF(VAL.EQ.0.0_JPRB) RQV(J)=RVIND
         GO TO 201
      END IF
!
      WRITE(*,'(A,$)') ' REQUESTED FLAG 1  : '
      READ(*,'(BN,I6)')  KREQ(1)
!
      WRITE(*,'(A,$)') ' REQUESTED FLAG 2  : '
      READ(*,'(BN,I6)')  KREQ(2)
!
      WRITE(*,'(A,$)') ' DO YOU WANT TO PRINT SECTION 0-3( Y/N ) : '
      READ (*,'(A,$)') YENC
      OSEC3=.FALSE.
      IF(YENC(1:1).EQ.'Y'.OR.YENC(1:1).EQ.'y') OSEC3=.TRUE.
!
!*          2.1 SET REQUEST FOR PARTIAL EXPANSION.
!               ----------------------------------
 210  CONTINUE
!
      KERR=0
      CALL BUSRQ(KREQ,KRQL,KRQ,RQV,KERR)
!
!     SET VARIABLE TO PACK BIG VALUES AS MISSING VALUE INDICATOR
!
      KPMISS=1
      KPRUS=0
!     CALL BUPRQ(KPMISS,KPRUS)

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
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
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
      PRINT*,'----------------------------------',N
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
      IF(KSUP(6).GT.1) THEN
         KEL=JWORK/KSUP(6)
!
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      ELSE
         KEL=KELEM
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      END IF
!
      IF(IERR.NE.0) THEN
         IF(IERR.EQ.45) GO TO 300
         IF(IERR.EQ.2) IERR=0
         CALL MY_EXIT(2)
      END IF
!
      IOBS=IOBS+KSEC3(3)
!
      NPACK=NPACK+1
!
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
!      DO 401 IK=1,KSEC3(3)
!
!      CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES,
!     1           KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU,IERR)
!
! 401  CONTINUE
!
!       CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!       IF(KSEC0(2).NE.KEY(25)) THEN
!          PRINT*,'WRONG BUFR MESSAGE LENGTH'
!          CALL MY_EXIT(2)
!       END IF
!      WRITE(*,'(5I2.2,1X,4I2.2,1X,4I2.2)')KSEC1(9),KSEC1(10),KSEC1(11),
!     1                    KSEC1(12),KSEC1(13),
!     2                    KEY(26),KEY(27),KEY(28),KEY(29),
!     2                    KEY(30),KEY(31),KEY(32),KEY(33)
!      GO TO 300
!
!*          4.1 PRINT CONTENT OF EXPANDED DATA.
!               -------------------------------
 410  CONTINUE
!
      IF(.NOT.OPRT) GO TO 500
      IF(.NOT.OSEC3) GO TO 450
!
!*          4.2 PRINT SECTION ZERO OF BUFR MESSAGE.
!               -----------------------------------
 420  CONTINUE
!

      CALL BUPRS0(KSEC0)
!
!*          4.3 PRINT SECTION ONE OF BUFR MESSAGE.
!               -----------------------------------
 430  CONTINUE
!
      CALL BUPRS1(KSEC1)
!
!
!*          4.4 PRINT SECTION TWO OF BUFR MESSAGE.
!               -----------------------------------
 440  CONTINUE
!
!              AT ECMWF SECTION 2 CONTAINS RDB KEY.
!              SO UNPACK KEY
!
      CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!
!              PRINT KEY
!
      CALL BUPRS2(KSUP ,KEY)
!
!*          4.5 PRINT SECTION 3 OF BUFR MESSAGE.
!               -----------------------------------
 450  CONTINUE
!
!               FIRST GET DATA DESCRIPTORS
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
!               PRINT  CONTENT
!
      IF(OSEC3) THEN
         CALL BUPRS3(KSEC3,KTDLEN,KTDLST,KTDEXL,KTDEXP,KEL,CNAMES)
      END IF
!
!*         4.6 PRINT SECTION 4 (DATA).
!              -----------------------
 460  CONTINUE
!
!          IN THE CASE OF MANY SUBSETS DEFINE RANGE OF SUBSETS
!
      IF(.NOT.OO) THEN
      WRITE(*,'(A,$)') ' STARTING SUBSET TO BE PRINTED : '
      READ(*,'(BN,I4)')   IST
      WRITE(*,'(A,$)') ' ENDING SUBSET TO BE PRINTED : '
      READ(*,'(BN,I4)')   IEND
      OO=.FALSE.
      END IF
!
!              PRINT DATA
!
      ICODE=0
      IF(KSEC1(6).EQ.11) THEN
!
         CALL BUPRT(ICODE,IST,IEND,KEL,CNAMES,CUNITS,CVALS,             &
     &              KVALS,VALUES,KSUP,KSEC1,IERR)
      ELSE
!
!              RESOLVE BIT MAPS
!
         IF(IEND.GT.KSEC3(3)) IEND=KSEC3(3)
!
         DO 461 IK=IST,IEND
!
         CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES,      &
     &              KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU,IERR)
!
         CALL BUPRTBOX(KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU)
!
 461     CONTINUE
      END IF
!
!     -----------------------------------------------------------------
!*          5. COLLECT DATA FOR REPACKING.
!              ---------------------------
 500  CONTINUE
!
      IF(.NOT.OENC) GO TO 300
!
!               FIRST GET DATA DESCRIPTORS
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
      IF(KSEC3(4).NE.192) THEN
!
         ICOMPRESS=0
!
         DO 501 I=1,KSUP(5)
         IN=I+(NPACK-1)*KSUP(5)
!
         IF(CUNITS(I).EQ.'CCITTIA5') THEN
            IPOS =VALUES(I)/1000.0_JPRB
            ICH=NINT(VALUES(I)-IPOS*1000)
            KKK=KKK+1
            VALUE(IN)=KKK*1000+ICH
            CVAL(KKK)=CVALS(IPOS)
         ELSE
            VALUE(IN)=VALUES(I)
         END IF
 501     CONTINUE
!
      ELSE
         ICOMPRESS=1
      END IF
!
      IF(NPACK.EQ.NCOM)    GO TO 600
!
      GO TO 300
!     -----------------------------------------------------------------
!*          6. PACK BUFR MESSAGE BACK INTO BUFR.
!              ---------------------------------
 600  CONTINUE
!

      KKK=0
!      KSEC1(5)=0
      KSEC3(3)=NPACK
      KSEC1(8)=1
      KSEC1(15)=2
      KSEC0(3)=2              ! EDITION 2 OF BUFR MESSAGE
      KSEC3(4)=128            ! NO COMPRESSION
      IF(OCOMP) KSEC3(4)=192  ! COMPRESSION
      NPACK=0
      KBUFL=JBUFL
!
!     GET REPLICATION FACTORS
!
      KK=0
      DO 601 K=1,KSUP(5)
      IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002) THEN
         KK=KK+1
         KDATA(KK)=NINT(VALUES(K))
      END IF
 601  CONTINUE
!
      KDLEN=2
      IF(KK.NE.0) KDLEN=KK
!
!*          6.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
 620  CONTINUE
!
!     REPACKING MULTISUBSET DATA ONE BY ONE
!
!      DO 621 IX=1,KSUP(6)
!      DO 622 IY=1,KSUP(5)
!      IZ=IY+(IX-1)*KEL
!      VALUE(IY)=VALUES(IZ)
!622   CONTINUE
!
      CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
      CALL BUPKEY(KEY,KSEC1,KSEC2,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
      IF(ICOMPRESS.EQ.1) THEN
!
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                       &
     &             KTDLEN,KTDLST,KDLEN,KDATA,KSUP(5),                   &!KEL
     &             KVALS,VALUE,CVAL,KBUFL,KBUFR,KERR)
      ELSE
!
         CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                    &
     &                 KTDLEN,KTDLST,KDLEN,KDATA,KSUP(5),               &! KEL
     &                 KVALS,VALUE,CVAL,KBUFL,KBUFR,KERR)
      END IF
!
      IF(KERR.NE.0) THEN
         PRINT*,'ERROR IS ',KERR
         PRINT*,'ERROR DURING ENCODING.'
         CALL MY_EXIT(2)
      END IF
!
!           6.3 WRITE PACKED BUFR MESSAGE INTO FILE.
!               ------------------------------------
 630  CONTINUE
!
      ILEN=KBUFL*NBYTPW
!
      IERR=0
!      CALL PBWRITE(IUNIT1,KBUFR,ILEN,IERR)
!      IF(IERR.LT.0) THEN
!         PRINT*,'ERROR WRITING INTO TARGET FILE.'
!         CALL MY_EXIT(2)
!      END IF
!      PRINT*,'RECORD WRITTEN INTO FILE '
! 621  CONTINUE
      GO TO 300
!     -----------------------------------------------------------------
!
 810  CONTINUE
!
      WRITE(*,'(1H ,A)') 'OPEN ERROR ON INPUT FILE'
      GO TO 900
!
 800  CONTINUE
!
      IF(IRET.EQ.-1) THEN
         PRINT*,'NUMBER OF RECORDS PROCESSED ',N
         PRINT*,'NUMBER OF OBSERVATIONS      ',IOBS
      ELSE
         PRINT*,' BUFR : ERROR= ',IERR
      END IF
!
 900  CONTINUE
!
      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(IUNIT1,IRET)
!
      IF (LHOOK) CALL DR_HOOK('BUFR',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFR
