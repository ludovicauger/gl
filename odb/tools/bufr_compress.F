      PROGRAM BUCOMPRESS
!
!**** *BUFR*
!
!
!     PURPOSE.
!     --------
!
!           PACKS BUFR MULTI SUBSET DATA IN THE COMPRESSED FORM
!           THE NUMBER OF SUBSETS TO BE COMPRESSED IS DEFINED IN
!           THE NAMLIST FILE.
!
!
!**   INTERFACE.
!     ----------
!
!          BUCOMPRESS OUTFILE NAMELIST_FILENAME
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
      IMPLICIT NONE
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      INTEGER :: JSUP,JSEC0,JSEC1,JSEC2,JSEC3,JSEC4,JELEM,JSUBS,JBYTE
      INTEGER :: JCVAL,JBUFL,JBPW,JTAB,JCTAB,JCTST,JCTEXT,JWORK,JKEY
      INTEGER :: JTYPE,KELEM,KVALS
      INTEGER :: I,ICHAR,ICODE,ICOMP,IERR,II,ILEN,IN,IO,IOS,IPOS,IRET
      INTEGER :: ITOTAL,IUNIT,IUNIT1,IV,J,JLAST
      INTEGER :: K,KBUFF,KBUFL,KBUFR,KDATA,KDLEN,KEL,KERR,KEY
      INTEGER :: KK,KKK,KLA,KLM,KLO,KREQ,KRQL
      INTEGER :: KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KSUP
      INTEGER :: KTDEXL,KTDEXP,KTDLEN,KTDLST
      INTEGER :: MAXLAT,MAXLON,MINLAT,MINLON
      INTEGER :: N,NARG,NBYTES,NCOM,NFILES,NR,NREAD,NSUBS,NVIND,NW
      LOGICAL :: OCOMP
      REAL(KIND=8) :: RMAXLAT,RMAXLON,RMINLAT,RMINLON
      REAL(KIND=8) :: RVIND,VALUE,VALUES,VALS
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4, &
     &          JSEC4=   2,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL=17000,&
     &          JBPW =  32,JTAB =1000,JCTAB=120,JCTST=1800,JCTEXT=1200, &
     &          JWORK=80000,JKEY=46,JBYTE=80000)
!
      PARAMETER (JTYPE=256)
      PARAMETER (KELEM=20000)
      PARAMETER (KVALS=80000)
!
      DIMENSION KBUFF(JBUFL)
      DIMENSION KBUFR(JBUFL)
      DIMENSION KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      DIMENSION KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      DIMENSION KEY  (JKEY),KREQ(2)
!
      DIMENSION VALUES(KVALS),VALUE(KVALS)
      DIMENSION KTDLST(JELEM),KTDEXP(JELEM)
      DIMENSION KDATA(200),VALS(KVALS)
      DIMENSION ICOMP(JTYPE)
!
      CHARACTER*256 CARG(4),COUT,CFIN
      CHARACTER*64 CNAMES(KELEM)
      CHARACTER*24 CUNITS(KELEM)
      CHARACTER*80 CVALS(KVALS)
      CHARACTER*80 CVAL(KVALS)
      CHARACTER*80 YENC
!
      CHARACTER*5 CFNAME(JTYPE)
!
!      DATA CFNAME/'st001','st002','st003','st004','st005',
!     1            'st009','st011','st012','st013','st014',
!     2            'st019','st021','st022','st023','st051',
!     2            'st061','st062','st063','st071','st072',
!     3            'st073','st082','st083','st084','st085',
!     4            'st091','st092','st095','st101','st102',
!     5            'st103','st104','st105','st106','st121',
!     6            'st122','st123','st124','st125','st127',
!     7            'st128','st131','st132','st133','st142',
!     8            'st144','st145','st164'/
!
!      DATA ICOMP/200,200,200,200,200,
!     1           200,200,200,200,200,
!     2           200,200,200,200,052,
!     2           052,052,052,052,052,
!     3           052,050,050,050,050,
!     4           001,001,001,001,001,
!     5           001,001,001,001,001,
!     5           361,001,001,001,001,
!     7            -1,001,200,200,200,
!     8           100/
!
       DATA CFNAME/JTYPE*' '/
      NAMELIST /COMPRESS/ CFNAME,ICOMP
      EXTERNAL GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUCOMPRESS',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      RVIND=1.7E38
      NVIND=2147483647
      NREAD=0
      NSUBS=0
      NW=0
      ITOTAL=0
      NBYTES=JBPW/8
!
!
!     GET INPUT AND OUTPUT FILE NAME.
!
      NARG=IARGC()
!
      IF(NARG.LT.4) THEN
         PRINT*,'USAGE -- bufr_compress -i namelist -o outfile'
         STOP
      END IF
!
      DO 101 J=1,NARG
      CALL GETARG(J,CARG(J))
 101  CONTINUE
!
      DO 102 J=1,NARG,2
      IF(CARG(J).EQ.'-i') THEN
         CFIN=CARG(J+1)
      ELSEIF(CARG(J).EQ.'-o') THEN
         COUT=CARG(J+1)
      ELSE
          PRINT*,'USAGE -- bufr_compress -i namelist -o outfile'
          STOP
      END IF
102   CONTINUE
!
      KRQL=0
      NR=0
      KREQ(1)=0
      KREQ(2)=0
!
!*          1.2 OPEN NAMELIST AND OUTPUT FILE
!               -----------------------------
 120  CONTINUE
!
!               OPEN NAMELIST
!
      OPEN(UNIT=60,FILE=CFIN,ERR=125,IOSTAT=IOS,                        &
     &                 STATUS='OLD',                                    &
     &                 FORM='FORMATTED')
!
      GO TO 126
!
 125  CONTINUE
!
      PRINT*,'OPEN ERRO ON NAMELIST FILE.'
      CALL MY_EXIT(2)
!
 126  CONTINUE
!
      READ(60,COMPRESS)
      CLOSE(60)
!
!     CHECK HOW MANY FILES IN THE NAMELIST
!
      NFILES=256
!     DO 127 I=1,JTYPE
!     IF(CFNAME(I).EQ.' ') THEN
!        NFILES=I-1
!        GO TO 128
!     END IF
!127  CONTINUE
!
 128  CONTINUE
!
!               OPEN OUTPUT FILE
!
      PRINT*,'NUMBER OF FILES TO PROCESS=',NFILES
      II=INDEX(COUT,' ')
      II=II-1
      CALL PBOPEN(IUNIT1,COUT(1:II),'A',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED ON OUTPUT FILE'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
!               OPEN INPUT FILES
!
      DO 121 IO=1,NFILES
!
      IRET=0
      CALL PBOPEN(IUNIT,CFNAME(IO),'R',IRET)
      IF(IRET.EQ.-1) THEN
        GO TO 121
      END IF
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
!
!     -----------------------------------------------------------------
!*          2. SET REQUEST FOR EXPANSION.
!              --------------------------
 200  CONTINUE
!
      ICODE=0
      NCOM=ICOMP(IO)
      OCOMP=.TRUE.
!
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
         IF(N.NE.0) GO TO 600
         GO TO 122
      END IF
      IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM'
      IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
      NREAD=NREAD+1
      KBUFL=KBUFL/NBYTES+1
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
      KEL=KELEM
      IF(KSUP(6).GT.1) KEL=JWORK/KSUP(6)
!
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,    &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
!
      IF(IERR.NE.0) THEN
         IF(IERR.EQ.2) THEN
            IERR=0
         ELSE
            CALL MY_EXIT(2)
         END IF
      END IF
!
      NSUBS=NSUBS+KSEC3(3)
!
!     -----------------------------------------------------------------
!*          5. COLLECT DATA FOR REPACKING.
!              ---------------------------
 500  CONTINUE
!
!               FIRST GET DATA DESCRIPTORS
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
!     CHECK IF ANOUGH SPACE FOR COMPRESSION
!
!
!     CHECK FOR MAXIMUM NUMBER OF SUBSETS TO BE PACKED
!
      IF(NCOM.LT.0) THEN
         NCOM=JWORK/KTDEXL
         WRITE(*,'(I4,A,I3)')                                           &
     &   NCOM,' SUB-SETS COMPRESSED FOR SUB-TYPE ',KSEC1(7)
      ELSE
         IF(NCOM*KTDEXL.GT.JWORK) THEN
         PRINT*,'TOO MANY SUBSETS TO BE PACKED.'
         PRINT*,'MAXIMUM NUMBER OF SUBSETS TO BE PACKED =',JWORK/KTDEXL
         CALL MY_EXIT(2)
         END IF
      END IF
!
      DO 503 J=1,KSUP(6)
      N=N+1
!
      DO 502 I=1,KSUP(5)
      IV=I+(J-1)*KEL
      IN=I+(N-1)*KSUP(5)
!
      IF(CUNITS(I).EQ.'CCITTIA5') THEN
         IPOS =VALUES(IV)/1000.
         ICHAR=NINT(VALUES(IV)-IPOS*1000)
         KKK=KKK+1
         VALUE(IN)=KKK*1000+ICHAR
         CVAL(KKK)=CVALS(IPOS)
      ELSE
         VALUE(IN)=VALUES(IV)
      END IF
 502  CONTINUE
      IF(N.EQ.NCOM) THEN
        JLAST=J
        GO TO 600
      END IF
 503  CONTINUE
!
      IF(N.EQ.NCOM)    GO TO 600
!
      GO TO 300
!     -----------------------------------------------------------------
!*          6. PACK BUFR MESSAGE BACK INTO BUFR.
!              ---------------------------------
 600  CONTINUE
!

      KKK=0
      KSEC3(3)=N
      KSEC1(8)=1
      KSEC3(4)=128                    ! NO COMPRESSION
      IF(KSEC3(3).GT.1) KSEC3(4)=192  ! COMPRESSION
      N=0
      KBUFL=JBUFL
!
!     GET REPLICATION FACTORS
!
      KK=0
      DO 601 K=1,KSUP(5)
      IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002.OR.                   &
     &   KTDEXP(K).EQ.31011.OR.KTDEXP(K).EQ.31012) THEN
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
!       CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!
!      PACK RDB KEY
!
!
       KLM=KSUP(5)
!
       CALL SETLALO(KSEC1(7),KLA,KLO,KERR)
       IF(KERR.NE.0) CALL MY_EXIT(2)
!
       CALL FMMH( KLA,KLO,KLM,VALUE,KSEC3,RMINLAT,RMINLON,              &
     &           RMAXLAT,RMAXLON)
!       CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!       IF(KERR.NE.0) THEN
!          CALL MY_EXIT(2)
!       END IF
!
       MINLAT=NINT(RMINLAT*100000)+9000000
       MAXLAT=NINT(RMAXLAT*100000)+9000000
       MINLON=NINT(RMINLON*100000)+18000000
       MAXLON=NINT(RMAXLON*100000)+18000000
!
       KEY(10)=MINLON
       KEY(11)=MINLAT
       KEY(12)=MAXLON
       KEY(13)=MAXLAT
       KEY(14)=KSEC3(3)
!
!       CALL BUPKEY(KEY,KSEC1,KSEC2,KERR)
!       IF(KERR.NE.0) THEN
!          PRINT*,'FILE IN PROCESS IS ',CFNAME(IO)
!          CALL MY_EXIT(2)
!       END IF
!
       CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                      &
     &              KTDLEN,KTDLST,KDLEN,KDATA,KSUP(5),                  &
     &              KVALS,VALUE,CVAL,KBUFL,KBUFR,KERR)
!
      IF(KERR.NE.0) THEN
         PRINT*,'ERROR DURING ENCODING.'
         CALL MY_EXIT(2)
      END IF
!
!           6.3 WRITE PACKED BUFR MESSAGE INTO FILE.
!               ------------------------------------
 630  CONTINUE
!
      ILEN=KBUFL*NBYTES
!
      IERR=0
      CALL PBWRITE(IUNIT1,KBUFR,ILEN,IERR)
      IF(IERR.LT.0)  THEN
         PRINT*,'PBWRITE: WRITE ERROR ',IERR
         CALL MY_EXIT(2)
      END IF
!
      ITOTAL=ITOTAL+KSEC3(3)
!
      IF(IRET.EQ.-1) THEN
         NW=NW+1
         GO TO 122
      END IF
!
      NW=NW+1
!
      N=0
      IF(JLAST.LT.KSUP(6)) THEN
!
!        MOVE THE REST OF DATA INTO VALUE ARRAY
!
         DO 505 J=JLAST+1,KSUP(6)
         N=N+1
         DO 504 I=1,KSUP(5)
         IV=I+(J-1)*KEL
         IN=I+(N-1)*KSUP(5)
!
         IF(CUNITS(I).EQ.'CCITTIA5') THEN
            IPOS =VALUES(I)/1000.
            ICHAR=NINT(VALUES(IV)-IPOS*1000)
            KKK=KKK+1
            VALUE(IN)=KKK*1000+ICHAR
            CVAL(KKK)=CVALS(IPOS)
         ELSE
            VALUE(IN)=VALUES(IV)
         END IF
 504     CONTINUE
 505     CONTINUE
      END IF
!
      IF(NCOM.LE.KSUP(6)-JLAST) THEN
         KSUP(6)=KSUP(6)-JLAST
         N=0
        GO TO 500
      END IF
!
      GO TO 300
!
 122  CONTINUE
!
      IRET=0
      CALL PBCLOSE(IUNIT,IRET)
!
 121  CONTINUE
!
!     -----------------------------------------------------------------
 900  CONTINUE
!
       PRINT*,'NUMBER OF MESSAGES READ        ',NREAD
       PRINT*,'NUMBER OF MESSAGES WRITTEN     ',NW
       PRINT*,'NUMBER OF SUBSETS              ',NSUBS
       PRINT*,'NUMBER OF OBSERVATIONS WRITTEN ',ITOTAL
!
      CALL PBCLOSE(IUNIT1,IRET)
!
      IF (LHOOK) CALL DR_HOOK('BUCOMPRESS',1,ZHOOK_HANDLE)
      ENDPROGRAM BUCOMPRESS
