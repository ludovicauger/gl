      SUBROUTINE MBUGBTS( KSEC1,KERR )
C
C**** *BUGBTS*
C
C
C     PURPOSE.
C     --------
C          LOAD BUFR TABLE B, D AND C ACCORDING TO EDITION AND VERSION
C     OF BUFR CODE.
C
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *BUGBTS(KSEC1,KERR)*
C
C        OUTPUT:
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
C                            KSEC1(16) - KSEC1(JSEC1) -- LOCAL ADP CENTRE
C                                        INFORMATION(BYTE BY BYTE)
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
C          M. DRAGOSAVAC    *ECMWF*       17/01/91.
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
C
C
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
     1          JSEC4=   2,JELEM=100,JSUBS=400,JCVAL=150 ,JBUFL=64000,
#ifdef JBPW_64
     2          JBPW =  64,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#else
     2          JBPW =  32,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#endif
     3          JWORK=20000,JKEY=46)
C
      COMMON /BCOMUNIT/ KNTN
C
      COMMON /BCOMWORK/ NBPW,NWPT,NBPT,NWPTB,NBPTB,NMASK(JBPW)
     1,                 NVIND,RVIND,NBENP,NLTVNP,NWWP,NXXP,NYYP,NZZP,EPS
C
C             NBPW          -  NUMBER OF BITS PER COMPUTER WORD
C             NWPT          -  WORD POINTER
C             NBPT          -  BIT POINTER
C             NWPTB         -  POINTER TO WORD AT THE BEGINING OF NEXT SECTION
C             NBPTB         -  POINTER TO BIT AT THE BEGINING OF NEXT SECTION
C             NMASK         -  BIT MASK ARRAY
C             NVIND         -  MISSING VALUE INDICATOR (INTEGER)
C             RVIND         -  MISSING VALUE INDICATOR (REAL)
C             NBENP         -  PREVIOUS BUFR EDITION NUMBER
C             NLTVNP        -  PREVIOUS LOCAL TABLE VERSION NUMBER
C             NXXP          -  BUFR MASTER TABLE USED
C             NYYP          -  VERSION NUMBER OF MASTER TABLE USED
C             NZZP          -  VERSION NUMBER OF LOCAL TABLE USED
C
C
      COMMON /BCOMTAB/ NTABBTR(JTAB),NTABBS (JTAB),NTABBRV(JTAB),
     1                NTABBDW(JTAB),NTABDTR(JTAB),NTABDST(JTAB),
     2                NTABDL (JTAB),NTABDSQ(JTAB*20),NTABP(64,255)
C
C             NTABBTR    - TABLE B,  TABLE REFERENCE              ARRAY
C             NTABBS     - TABLE B,  SCALE                        ARRAY
C             NTABBRF    - TABLE B,  REFERENCE VALUE              ARRAY
C             NTABBDW    - TABLE B,  DATA WIDTH                   ARRAY
C             NTABDTR    - TABLE D,  TABLE REFERENCE              ARRAY
C             NTABDST    - TABLE D,  STARTING POINTERS            ARRAY
C             NTABDL     - TABLE D,  LENGTHS                      ARRAY
C             NTABDSQ    - TABLE D,  LIST OF SEQUENCE DESCRIPTORS ARRAY
C
C
      COMMON /BCOMTABC / CTABBEN(JTAB),CTABBU (JTAB)
C
C             CTABBEN      -  TABLE B, ELEMENT NAME           ARRAY
C             CTABBU       -  TABLE B, UNIT                   ARRAY
C
C
C      COMMON /BCOMCT/ NREF(JCTAB)   ,NSTART(JCTAB) ,NLEN(JCTAB),
C     1               NCODNUM(JCTST),NSTARTC(JCTST),
C     2               NLENC(JCTST)
C
C             NREF      - TABLE C REFERENCE
C             NSTART    - STARTING POINTERS TO ARRAY NCODNUM
C             NLEN      - LENGTHS
C             NCODNUM   - CODE/FLAG TABLE NUMBER
C             NSTARTC   - STARTING POINTERS TO ARRAY CTEXT
C             NLENC     - LENGTHS
C
C
C      COMMON /BCOMCTC/ CTEXT(JCTEXT)
C
C             CTEXT     - TEXT IN CODE/FLAG TABLES
C
C
      COMMON /BCOMROOT/ CROOT
C
C            CROOT    -  PATH FOR BUFR TABLES
C
C
      CHARACTER*256 YTAB ,YTAC ,YTAD
      CHARACTER*11  YTABB,YTABC,YTABD
      CHARACTER    CTABBEN*64,CTABBU*24,CTEXT*64
      CHARACTER*256 CROOT
C
      LOGICAL*4  OPN
C
      DIMENSION KSEC1(JSEC1)
C
      SAVE OFIRST
C
C     ------------------------------------------------------------------
C
C*          1.   GET BUFR TABLES/LOCAL BUFR TABLES.
C                ----------------------------------
 100  CONTINUE
C
      IF( KERR.NE.0) RETURN
C
C*          2.   SET UP BUFR TABLE FILE NAME.
C                ----------------------------
 200  CONTINUE
C
C
C             BUFR EDITION 2 NAMING CONVENTION
C
C             BXXXXXYYZZ , CXXXXXYYZZ , DXXXXXYYZZ
C
C             B      - BUFR TABLE 'B'
C             C      - BUFR TABLE 'C'
C             D      - BUFR TABLE 'D'
C             XXXXX  - ORIGINATING CENTRE
C             YY     - VERSION NUMBER OF MASTER TABLE
C                      USED( CURRENTLY 2 )
C             ZZ     - VERSION NUMBER OF LOCAL TABLE USED
C
C             BUFR EDITION 3 NAMING CONVENTION
C
C             BWWWXXXYYZZ , CWWWXXXYYZZ , DWWWXXXYYZZ
C
C             B      - BUFR TABLE 'B'
C             C      - BUFR TABLE 'C'
C             D      - BUFR TABLE 'D'
C             WWW    - ORIGINATING SUB-CENTRE
C             XXX    - ORIGINATING CENTRE
C             YY     - VERSION NUMBER OF MASTER TABLE
C                      USED( CURRENTLY 2 )
C             ZZ     - VERSION NUMBER OF LOCAL TABLE USED
C
C
            IXX=KSEC1(3)
            IYY=KSEC1(15)
            IZZ=KSEC1(08)
            IF(KSEC1(2).GE.3) THEN
               IWW=KSEC1(16)
            ELSE
               IWW=0
            END IF
C
C        IF STANDARD TABLES USED, USE ECMWF ORIGINATING CENTRE ID
C
         IF(KSEC1(8).EQ.0) IXX=98
C
         IF(OFIRST) THEN
            IF(IWW.EQ.NWWP.AND.IXX.EQ.NXXP.AND.IYY.EQ.NYYP.AND.
     1         IZZ.EQ.NZZP) RETURN
         END IF
C
         OFIRST=.TRUE.
C
         NXXP=IXX
         NYYP=IYY
         NZZP=IZZ
         NWWP=IWW
C
         IF(KSEC1(2).GE.3) THEN
            WRITE(YTABB,'(A1,I3.3,I3.3,I2.2,I2.2)') 'B',IWW,IXX,IYY,IZZ
C            WRITE(YTABC,'(A1,I3.3,I3.3,I2.2,I2.2)') 'C',IWW,IXX,IYY,IZZ
            WRITE(YTABD,'(A1,I3.3,I3.3,I2.2,I2.2)') 'D',IWW,IXX,IYY,IZZ
         ELSE
            WRITE(YTABB,'(A1,I5.5,I2.2,I2.2)') 'B',IXX,IYY,IZZ
C            WRITE(YTABC,'(A1,I5.5,I2.2,I2.2)') 'C',IXX,IYY,IZZ
            WRITE(YTABD,'(A1,I5.5,I2.2,I2.2)') 'D',IXX,IYY,IZZ
         END IF
C
          WRITE(KNTN,'(A,1X,A,A,A,A))') 'BUFR TABLES TO BE LOADED ',
     1    YTABB,',',YTABD
C
C     ----------------------------------------------------------------
C*          3. OPEN AND READ FILES CONTAINING BUFR TABLES.
C              -------------------------------------------
 300  CONTINUE
C
      I=INDEX(CROOT,' ')
      IF(I.NE.0) I=I-1
C
C*          3.1 READ BUFR TABLE B.
C               ------------------
 310  CONTINUE
C
      YTAB=CROOT(1:I)//YTABB
      II=I+11
C
      DO 301 JJ=1,100
       INQUIRE(UNIT=JJ,IOSTAT=IOS,OPENED=OPN)
       IF(.NOT.OPN) THEN
         IUNIT=JJ
         OPEN(UNIT=IUNIT,IOSTAT=IOS,ERR=311,FILE=YTAB(1:II),
     1     FORM='UNFORMATTED',
     2     ACCESS='SEQUENTIAL',
     5     STATUS='OLD')
         GO TO 312
       END IF
 301   CONTINUE
C
 311  CONTINUE
C
      CLOSE(IUNIT)
C
      WRITE(KNTN,*)  'OPEN ERROR ON ',YTAB(1:II)
      WRITE(KNTN,*)  'TRY ON /home/ma/emos/data/mrfs/tables/',
     1                'bufr/DIRECTORY'
C
C     TRY TO READ FROM :
C
      YTAB=' '
      YTAB='/home/ma/emos/data/mrfs/tables/bufr/'//YTABB
      II=INDEX(YTAB,' ')
      IF(II.NE.0) II=II-1
C
      OPEN(UNIT=IUNIT,IOSTAT=IOS,ERR=410,FILE=YTAB(1:II),
     1     FORM='UNFORMATTED',
     2     ACCESS='SEQUENTIAL',
     5     STATUS='OLD')

C
 312  CONTINUE
C
      READ(IUNIT,ERR=400,IOSTAT=IOS) NTABBTR,CTABBEN,CTABBU,NTABBS,
     1                            NTABBRV,NTABBDW,NTABP
C
      CLOSE(UNIT=IUNIT,IOSTAT=IOS,ERR=420)
C
C*          3.2 READ BUFR TABLE C.
C               ------------------
 320  CONTINUE
C
C      YTAC=CROOT(1:I)//YTABC
C
C      OPEN(UNIT=IUNIT,IOSTAT=IOS,ERR=510,FILE=YTAC(1:II),
C     1     FORM='UNFORMATTED',
C     2     ACCESS='SEQUENTIAL',
C     5     STATUS='OLD')
C
C      READ(IUNIT,ERR=500,IOSTAT=IOS)NREF   ,NSTART,NLEN,NCODNUM,
C     1                           NSTARTC,NLENC ,CTEXT
C
C      CLOSE(UNIT=IUNIT,IOSTAT=IOS,ERR=520)
C
C
C*          3.3 READ BUFR TABLE D.
C               ------------------
 330  CONTINUE
C
      YTAD=CROOT(1:I)//YTABD
C
      OPEN(UNIT=IUNIT,IOSTAT=IOS,ERR=331,FILE=YTAD(1:II),
     1     FORM='UNFORMATTED',
     2     ACCESS='SEQUENTIAL',
     5     STATUS='OLD')
C
      GO TO 332
C
 331  CONTINUE
C
      CLOSE(IUNIT)
C
      WRITE(KNTN,*)  'OPEN ERROR ON ',YTAD
      WRITE(KNTN,*)  'TRY ON /home/ma/emos/data/mrfs/tables/',
     1               'bufr/DIRECTORY'
C
      YTAD='/home/ma/emos/data/mrfs/tables/bufr/'//YTABD
C
      OPEN(UNIT=IUNIT,IOSTAT=IOS,ERR=610,FILE=YTAD(1:II),
     1     FORM='UNFORMATTED',
     2     ACCESS='SEQUENTIAL',
     5     STATUS='OLD')
C
 332  CONTINUE
C
      READ(IUNIT,ERR=600,IOSTAT=IOS) NTABDTR,NTABDL,NTABDST,NTABDSQ
C
      CLOSE(UNIT=IUNIT,IOSTAT=IOS,ERR=620)
C
C
      RETURN
C     ----------------------------------------------------------------
 400  CONTINUE
C
      KERR=6
      WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
      CALL MBUERR(KERR)
      OFIRST=.FALSE.
      RETURN
C
 410  CONTINUE
C
      KERR=9
      WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
      CALL MBUERR(KERR)
      OFIRST=.FALSE.
      RETURN
C
 420  CONTINUE
C
      KERR=10
      WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
      CALL MBUERR(KERR)
      OFIRST=.FALSE.
      RETURN
C     ----------------------------------------------------------------
C500  CONTINUE
C
C     KERR=7
C     WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
C     CALL MBUERR(KERR)
C     OFIRST=.FALSE.
C     RETURN
C
C510  CONTINUE
C
C     KERR=9
C     WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
C     CALL MBUERR(KERR)
C     OFIRST=.FALSE.
C     RETURN
C
C520  CONTINUE
C
C     KERR=11
C     WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
C     CALL MBUERR(KERR)
C     OFIRST=.FALSE.
C     RETURN
C     -----------------------------------------------------------------
 600  CONTINUE
C
      KERR=8
      WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
      CALL MBUERR(KERR)
      OFIRST=.FALSE.
      RETURN
C
 610  CONTINUE
C
      KERR=9
      WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
      CALL MBUERR(KERR)
      OFIRST=.FALSE.
      RETURN
C
 620  CONTINUE
C
      KERR=12
      WRITE(KNTN,'(A,1X,I3)') 'BUGBTS: IOS ',IOS
      CALL MBUERR(KERR)
      OFIRST=.FALSE.
      RETURN
C     -----------------------------------------------------------------
C
      END
