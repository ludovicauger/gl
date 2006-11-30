      PROGRAM BUTAMAIN
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('BUTAMAIN',0,ZHOOK_HANDLE)
      CALL BUTA
      IF (LHOOK) CALL DR_HOOK('BUTAMAIN',1,ZHOOK_HANDLE)
      END

c Library:bufr $RCSfile: BUTA.f,v $, $Revision: 1.2 $
c checked in by $Author: RayMcGrath $ at $Date: 2003/04/03 07:59:47 $
c $State: Exp $, $Locker:  $
c $Log: BUTA.f,v $
c Revision 1.2  2003/04/03 07:59:47  RayMcGrath
c (HIRLAM version 6.1.0)
c Trap out of range indices for NTABP
c
c Revision 1.1  1999/02/15 08:22:31  GCats
c Created anew, HIRLAM version 4.3.5
c
C<A NAME="header">
      SUBROUTINE BUTA
C
C**** *TABLES*
C
C
C     PURPOSE.
C     --------
C       CREATES BINARY BUFR TABLES USED BY BUFR EXPANSION
C       OR BUFR ENCODING SOFTWARE.
C       THE NAMES OF THE BUFR TEXT TABLES ARE PASSED TO THE PROGRAM
C       VIA ONE OR MORE LINES OF INPUT, EACH LINE CONTAINING A LIST
C       OF FILE NAMES (WHITE SPACE SEPARATED).
C
C
C       EACH NAME IS ASSUMED TO BE IN THE STYLE "NAME.EXT"
C       WHERE "NAME" IS CODED NORMALLY AS FOLLOWS:
C
C       [TYPE][SUBCENTRE][MAINCENTRE][VER MASTER TABLE][VER LOCAL TABLE]
C       [1   ][234      ][567       ][89              ][1011 ]

C       TYPE='B' OR 'D' ('C' NO LONGER USED)
C
C       HOWEVER OLDER STYLE TABLES STORED ONLY 2 DIGITS FOR THE SUBCENTR
C       AND THE LAYOUT OF THE ASCII TABLES DIFFERED FROM THE CURRENT
C       CODING: THESE ARE CORRECTLY PROCESSED HERE.
C
C
C       "EXT" IS TXT OR ASC ETC (IT IS NOT USED). FILE NAMES NOT IN THIS
C        FORMAT ARE SKIPPED.
C
C       INPUT FILE EXAMPLE: B0000980201.TXT (OLD STYLE: B000980201.TXT)
C
C       FOR EACH INPUT FILE A CORRESPONDING BINARY BUFR TABLE IS WRITTEN
C       (NAME WITHOUT EXTENSION) IN THE *LOCAL* DIRECTORY (ANY
C       PATHNAME IN THE INPUT FILE NAME IS STRIPPED OUT).
C       EXAMPLE:
C       B0000980201.TXT -> B0000980201
C
C**   INTERFACE.
C     ----------
C          NONE.
C
C
C     *METHOD.
C      -------
C          NONE.
C
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C
C
C
C     REFERENCE.
C     ----------
C
C          BINARY UNIVERSAL FORM FOR DATA REPRESENTATION, FM 94 BUFR.
C
C          J.K.GIBSON AND M.DRAGOSAVAC,1987: DECODING DATA
C          REPRESENTATION FM 94 BUFR,TECHNICAL MEMORANDUM NO.
C
C          J.K.GIBSON,1986:EMOS 2 - STANDARDS FOR SOFTWARE DEVELOPMENT
C          AND MAINTANANCE ,TECHICAL MEMORANDUM NO.       ECMWF.
C
C
C     AUTHOR.
C     -------
C
C     RMCGRATH DEC 1998. BASED ON SIMILAR SOFTWARE BY
C          M. DRAGOSAVAC       (ECMWF)
C
C
C
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
C
      CHARACTER*1000 YBIG
      CHARACTER*100 YINPUT,YASC,YBIN,YPATH
C
C     ------------------------------------------------------------------
C<A NAME="s1.">
C*          1.   CREATE BINARY BUFR TABLES BY LOOPING ON INPUT FILES.
C                __________________________
      IF (LHOOK) CALL DR_HOOK('BUTA',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      READ(5,FMT=1000,END=999,ERR=9999)YBIG
1000  FORMAT(A)
1     CONTINUE
      IF(YBIG.EQ.' ')THEN
       GO TO 100
      ELSE IF(YBIG(1:1).NE.' ')THEN
       GO TO 3
      ENDIF
      DO 2 I=1,1000
       IF(YBIG(I:I).NE.' ')THEN
       YBIG=YBIG(I:)
       GO TO 3
       ENDIF
2     CONTINUE
      GO TO 100
3     CONTINUE
      N=INDEX(YBIG,' ')
      IF(N.GT.0)THEN
       YINPUT=YBIG(1:N-1)
       YBIG=YBIG(N:)
      ELSE
       YINPUT=YBIG
       YBIG=' '
      ENDIF

      YASC=YINPUT
       write(6,*)YINPUT
C<A NAME="n10">
C STRIP OFF ANY PATH - NOT KEPT
C
      NPATH=0
      DO 10 I=1,100
      IF(YINPUT(I:I).EQ.'/')NPATH=I
10    CONTINUE
C
      IF(NPATH.GT.0)THEN
       YPATH=YINPUT(1:NPATH)
       YINPUT=YINPUT(NPATH+1:)
      ELSE
       YPATH=' '
      ENDIF
C
      WRITE(6,*)YINPUT,YPATH
      N=INDEX(YINPUT,'.')
      IF(N.EQ.12)THEN
         LNEW=.TRUE.
      ELSE IF(N.EQ.11)THEN
         LNEW=.FALSE.
      ELSE
       WRITE(6,*)' BAD ASCII TABLE FORMAT: ',YINPUT
       WRITE(6,*)' SKIPPED...'
       GO TO 1
      ENDIF
       YBIN=YINPUT(1:N-1)
       IF(YPATH.NE.' ')YBIN=YPATH(1:NPATH)//YINPUT(1:N-1)
C
C
       IERR=0
       IF(YINPUT(1:1).EQ.'B'.OR.YINPUT(1:1).EQ.'b')THEN
          CALL BTABLE(YASC,YBIN,LNEW,IERR)
       ELSE IF(YINPUT(1:1).EQ.'C'.OR.YINPUT(1:1).EQ.'c')THEN
          CALL CTABLE(YASC,YBIN,LNEW,IERR)
       ELSE IF(YINPUT(1:1).EQ.'D'.OR.YINPUT(1:1).EQ.'d')THEN
          CALL DTABLE(YASC,YBIN,LNEW,IERR)
       ELSE
          WRITE(6,*)' UNKNOWN TABLE (MUST BE B,C OR D): ',YINPUT(1:1)
          GO TO 100
       ENDIF
            IF(IERR.NE.0) THEN
             WRITE(6,*)' BINARY BUFR TABLE NOT CREATED: ',YBIN
             GO TO 100
            ENDIF
C<A NAME="n20">
C GET NEXT TABLE
C
       GO TO 1
C
9999    CONTINUE
        WRITE(6,*)' CORRUPT INPUT TO BUFR CREATION TABLES'
999     CONTINUE
       IF (LHOOK) CALL DR_HOOK('BUTA',1,ZHOOK_HANDLE)
       RETURN

      IF (LHOOK) CALL DR_HOOK('BUTA',1,ZHOOK_HANDLE)
      END
      SUBROUTINE BTABLE(YASC,YNAME,LNEW,KERR)
C<A NAME="n30">
C**** *BTABLE*
C
C
C     PURPOSE.
C     --------
C          CREATE BUFR TABLE B IN BINARY FORM.
C
C**   INTERFACE.
C     ----------
C          NONE.
C
C
C     *METHOD.
C      -------
C          NONE.
C
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C
C
C
C     REFERENCE.
C     ----------
C
C          BINARY UNIVERSAL FORM FOR DATA REPRESENTATION, FM 94 BUFR.
C
C          J.K.GIBSON AND M.DRAGOSAVAC,1987: DECODING DATA
C          REPRESENTATION FM 94 BUFR,TECHNICAL MEMORANDUM NO.
C
C          J.K.GIBSON,1986:EMOS 2 - STANDARDS FOR SOFTWARE DEVELOPMENT
C          AND MAINTANANCE ,TECHICAL MEMORANDUM NO.       ECMWF.
C
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC       *ECMWF*       JANUARY 1991.
C
C
C     MODIFICATIONS.
C     --------------
C
C     RMCG000915 - TRAP OUT OF RANGE INDICES FOR NTABP
C                  (POTENTIALLY NTABP(*,256) CAN BE ACCESSED BUT
C                  FOR HIRLAM THE CORRESPONDING BUFR INDICATORS ARE
C                  NOT USED SO THE ORIGINAL ARRAY SIZE (64,255) IS
C                  RETAINED)
C
C
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
C
C
C      PARAMETER(JP=1000)
      PARAMETER(JP=3000)
C
      CHARACTER CTABBEN(JP)*64,CTABBU(JP)*24,YENTRY*120
      CHARACTER*(*) YNAME,YASC
C
      DIMENSION NTABBTR(JP),NTABBS(JP),NTABBRF(JP),NTABBDW(JP)
      DIMENSION NTABP(64,255)
      DATA CTABBEN/JP*' '/,CTABBU/JP*' '/
C
C     ------------------------------------------------------------------
C<A NAME="s1.">
C*          1.   INITIALIZE CONSTANTS AND VARIABLES.
C                -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BTABLE',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      J=0
      ICLASS0=0
      IVIND=2147483647
C
      DO 101 I=1,64
      do 101 ii=1,255
      NTABP(I,ii)=0
 101  CONTINUE
C
      DO 102 i=1,JP
      NTABBTR(I)=IVIND
      NTABBS (I)=IVIND
      NTABBRF(I)=IVIND
      NTABBDW(I)=IVIND
      CTABBEN(I)=' '
      CTABBU (I)=' '
 102  CONTINUE
C
      OPEN(UNIT=21,FILE=YASC,
     1            ERR=401,
     2            IOSTAT=IOS,
     1            STATUS='OLD')
C     ------------------------------------------------------------------
C<A NAME="s2.">
C*          2.   READ IN TABLE B ELEMENT.
C                ------------------------
C
 200  CONTINUE
C
      YENTRY=' '
      READ(21,'(A)',ERR=402,END=300) YENTRY
C
      IF(.NOT.LNEW)THEN
      IF(YENTRY(1:7).EQ.' ') THEN
         CTABBEN(J)(33:64)=YENTRY( 9:40)
         GO TO 200
      END IF
      ENDIF
      J=J+1
      IF(J.GT.JP) THEN
         PRINT*,' DIMENSION TOO SMALL J=',J
         CALL ABORT
      END IF
C
C     ------------------------------------------------------------------
C<A NAME="s2.1">
C*          2.1  SET ARRAYS FOR TABLE REFERENCE, ELEMENT NAME, UNITS,
C*               REFERENCE VALUE AND DATA WIDTH.
C
 210  CONTINUE
C
C
      IF(.NOT.LNEW)THEN
      READ(YENTRY,'(1X,I6,33X,21X,I3,I12,I4)') NTABBTR(J),NTABBS (J),
     1                                         NTABBRF(J),NTABBDW(J)
C
      CTABBEN(J)(1:32)=YENTRY( 9:40)
      CTABBU (J)=YENTRY(42:61)
      ELSE
      READ(YENTRY,'(1X,I6,1x,64x,1x,24x,1x,I3,1x,I12,1x,I3)')
     1                                         NTABBTR(J),NTABBS (J),
     1                                         NTABBRF(J),NTABBDW(J)
C
      CTABBEN(J)=YENTRY( 9:72)
      CTABBU (J)=YENTRY(74:97)
      ENDIF
C
      ICLASS=NTABBTR(J)/1000
      iyyy  =ntabbtr(j)-iclass*1000+1
C
CRM
            IF(iyyy.gt.255)THEN
              write(6,*)'BUTA: ****  ntabp going out of range:'
              iyyy=255
            ENDIF

      iclass=iclass+1
      ntabp(iclass,iyyy)=j
C<A NAME="n40">
c      WRITE(*,1000) NTABBTR(J),CTABBEN(J),CTABBU(J),NTABBS(J),
c     1              NTABBRF(J),NTABBDW(J)
c 1000 FORMAT(1X ,1X,I6,1x,64x,1x,24x,1x,,I3,1x,I12,1x,I3)
C
      GO TO 200
C
C     ------------------------------------------------------------------
C*          3.   WRITE WORKING TABLE B INTO FILE.
C                --------------------------------
 300  CONTINUE
C
      OPEN(UNIT=10,FILE=YNAME,ERR=403,
     1             FORM='UNFORMATTED',
     2             ACCESS='SEQUENTIAL',
     3             STATUS='unknown')
C
C
      WRITE(10,IOSTAT=IOS,ERR=404)  NTABBTR,CTABBEN,CTABBU,
     1                              NTABBS ,NTABBRF,NTABBDW,
     2                              NTABP
C
      CLOSE(10)
C     -----------------------------------------------------------------
 400  CONTINUE
C
      write(*,'(1X )')
      write(*,'(1X ,a,i4)') 'Total number of entries in the Table B is',
     1                       j
C
      IF (LHOOK) CALL DR_HOOK('BTABLE',1,ZHOOK_HANDLE)
      RETURN
C
404   CONTINUE
      KERR=1
      WRITE(*,4404) IOS,yname
 4404 FORMAT(1X ,'Write error',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('BTABLE',1,ZHOOK_HANDLE)
      RETURN
C
403   CONTINUE
      KERR=1
      WRITE(*,4403) IOS,yname
4403  FORMAT(1X ,'Open error',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('BTABLE',1,ZHOOK_HANDLE)
      RETURN
C
C
402   CONTINUE
      KERR=1
      WRITE(*,4402) IOS,YASC
 4402 FORMAT(1X ,'Read error',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('BTABLE',1,ZHOOK_HANDLE)
      RETURN
C
C
 401  CONTINUE
C
      KERR=1
      WRITE(*,4401) IOS,YASC
 4401 FORMAT(1X ,'Open error',i4,' on ',a)
C
      IF (LHOOK) CALL DR_HOOK('BTABLE',1,ZHOOK_HANDLE)
      RETURN
      END
      SUBROUTINE DTABLE(YASC,YNAME,LNEW,KERR)
C<A NAME="n50">
C**** *DTABLE*
C
C
C     PURPOSE.
C     --------
C          THE MAIN PURPOSE OF THIS PROGRAMME IS TO CREATE WORKING
C          TABLE OF SEQUENCE DESCRIPTORS FOR *BUFR* DECODING.
C
C**   INTERFACE.
C     ----------
C          NONE.
C
C
C
C
C     *METHOD.
C      -------
C          NONE.
C
C
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C
C
C
C     REFERENCE.
C     ----------
C
C          BINARY UNIVERSAL FORM FOR DATA REPRESENTATION, *FM 94 BUFR*.
C
C          J.K.GIBSON AND *M.DRAGOSAVAC,1987:* DECODING *DATA *REPRESENT
C                          *FM 94 BUFR*,*TECHNICAL *MEMORANDUM *NO.
C
C          J.K.GIBSON,1986:*EMOS 2 - *STANDARDS FOR SOFTWARE DEVELOPMENT
C                           AND MAINTANANCE *,*TECHICAL MEMORANDUM *NO.
C                           *ECMWF*.
C
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC       *ECMWF*       JANUARY 1991.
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
C      PARAMETER(JP=1000,JL=20)
      PARAMETER(JP=3000,JL=20)
C
      CHARACTER*120 YENTRY
      CHARACTER*(*) YNAME,YASC
C
      DIMENSION NTABDTR(JP),NTABDL(JP),NTABDST(JP),NTABDSQ(JP*20),
     1          NLIST  (JL)
C
C     ------------------------------------------------------------------
C<A NAME="s1.">
C*          1.   SET INITIAL CONSTANTS.
C                ----------------------
      IF (LHOOK) CALL DR_HOOK('DTABLE',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      KERR=0
      J  =0
      IST=1
C
      DO 101 I=1,JP
      NTABDTR(I)=999999
      NTABDL (I)=0
      NTABDST(I)=0
 101  CONTINUE
C
      DO 102 I=1,JP*20
      NTABDSQ(I)=0
 102  CONTINUE
C
      DO 103 I=1,JL
      NLIST(I)=0
 103  CONTINUE
C
      OPEN(UNIT=21,ERR=401,FILE=YASC,STATUS='OLD')
C
C     ------------------------------------------------------------------
C<A NAME="s2.">
C*          2.   READ IN TABLE D
C                ---------------
C
 200  CONTINUE
C
      READ(21,'(A)',ERR=402,END=300) YENTRY
C
      J=J+1
C
      IF(J.GT.JP) THEN
         PRINT*,' DIMENSION TOO SMALL J=',J
         kerr=1
         CALL ABORT
      END IF
C
C     ------------------------------------------------------------------
C<A NAME="s2.1">
C*          2.1  SET ARRAYS FOR TABLE REFERENCE, DATA LENGTH,
C*               STARTING POINTER AND SEQUENCE DESCRIPTORS.
C
 210  CONTINUE
C
C
      READ(YENTRY,'(1X,I6,1X,I2)') NTABDTR(J),NTABDL (J)
C
      IF(J.EQ.1) THEN
         IST=1
         NTABDST(J)=IST
      ELSE
         IST=IST + NTABDL(J-1)
         NTABDST(J)=IST
      END IF
C
      IF(NTABDL(J).GT.1) THEN
         READ(YENTRY,'(11X,I6)') NTABDSQ(IST)
         IIST=IST
C
         DO 220 JA=1,NTABDL(J)-1
         IIST=IIST+1
         READ(21,'(A)',END=300) YENTRY
         READ(YENTRY,'(11X,I6)') NTABDSQ(IIST)
 220     CONTINUE
C
      ELSE
         READ(YENTRY,'(11X,I6)') NTABDSQ(IST)
      END IF
C
C<A NAME="n60">
c      WRITE(*,1000) NTABDTR(J),NTABDL(J),NTABDST(J),
c     1              (NTABDSQ(I),I=NTABDST(J),NTABDL(J)+NTABDST(J)-1)
C
c 1000 FORMAT(1X ,I6,1X,I2,1X,I6,1X,I6/ (18X,I6))
C
      GO TO 200
C
C     ------------------------------------------------------------------
C*          3.   WRITE WORKING TABLE D INTO FILE
C                --------------------------------
 300  CONTINUE
C
C
      OPEN(UNIT=22,FILE=YNAME,ERR=403,
     1             FORM='UNFORMATTED',
     2             ACCESS='SEQUENTIAL',
     3             STATUS='unknown')
C
      WRITE(22,IOSTAT=IOS,ERR=404) NTABDTR,NTABDL,NTABDST,NTABDSQ
C
      write(*,'(1X )')
      WRITE(*,'(1X ,a,i4)') 'Total number of entries in the Table D is',
     1                       j
C
      IF (LHOOK) CALL DR_HOOK('DTABLE',1,ZHOOK_HANDLE)
      RETURN
C     -----------------------------------------------------------------
 400  CONTINUE
C
 401  CONTINUE
C
      KERR=1
      WRITE(*,4401) IOS,YASC
 4401 FORMAT(1X ,'Open error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('DTABLE',1,ZHOOK_HANDLE)
      RETURN
C
 402  CONTINUE
C
      KERR=1
      WRITE(*,4402) IOS,YASC
 4402 FORMAT(1X ,'Read error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('DTABLE',1,ZHOOK_HANDLE)
      RETURN
C
 403  CONTINUE
C
      KERR=1
      WRITE(*,4403) IOS,yname
 4403 FORMAT(1X ,'Open error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('DTABLE',1,ZHOOK_HANDLE)
      RETURN
C
404   CONTINUE
C
      KERR=1
      WRITE(*,4404) IOS,yname
 4404 FORMAT(1X ,'Write error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('DTABLE',1,ZHOOK_HANDLE)
      RETURN
C
      END
      SUBROUTINE CTABLE(YASC,YNAME,LNEW,KERR)
C<A NAME="n70">
C**** *CTABLE*
C
C
C     PURPOSE.
C     --------
C          THE MAIN PURPOSE OF THIS PROGRAMME IS TO CREATE WORKING
C          CODE TABLES FOR *BUFR* DECODING.
C
C**   INTERFACE.
C     ----------
C          NONE.
C
C
C
C
C     *METHOD.
C      -------
C          NONE.
C
C
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C
C
C
C     REFERENCE.
C     ----------
C
C          BINARY UNIVERSAL FORM FOR DATA REPRESENTATION, *FM 94 BUFR*.
C
C          J.K.GIBSON AND *M.DRAGOSAVAC,1987:* DECODING *DATA *REPRESENT
C                          *FM 94 BUFR*,*TECHNICAL *MEMORANDUM *NO. 134
C
C          J.K.GIBSON,1986:*EMOS 2 - *STANDARDS FOR SOFTWARE DEVELOPMENT
C                           AND MAINTANANCE *,*TECHICAL MEMORANDUM *NO.
C                           *ECMWF*.
C
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC       *ECMWF*       JANUARY 1991.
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
      PARAMETER(JP=120,JPN=15)
C
      CHARACTER CTEXT(JP*JPN*4)*64,YENTRY*120
      CHARACTER*(*) YNAME,YASC
C
      DIMENSION NREF(JP),NSTART(JP),NLEN(JP),NCODNUM(JP*JPN),
     1          NSTARTC(JP*JPN),NLENC(JP*JPN)
C
C     ------------------------------------------------------------------
C<A NAME="s1.">
C*          1.   SET INITIAL CONSTANTS AND POINTERS
C                ----------------------------------
      IF (LHOOK) CALL DR_HOOK('CTABLE',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      J=0
      JPN4=JP*JPN*4
C
      DO 101 I=1,JPN4
      CTEXT(I)=' '
 101  CONTINUE
C
      DO 102 I=1,JP
      NREF(I)=0
      NSTART(I)=0
      NLEN(I)=0
 102  CONTINUE
C
      DO 103 I=1,JP*JPN
      NCODNUM(I)=0
      NSTARTC(I)=0
      NLENC  (I)=0
 103  CONTINUE
C
      OPEN(UNIT=21,FILE=YASC,ERR=401,STATUS='OLD')
C
C     ------------------------------------------------------------------
C<A NAME="s2.">
C*          2.   READ IN CODE TABLE ENTRY
C                ------------------------
 200  CONTINUE
C
C
      READ(21,'(A)',ERR=402,END=300) YENTRY
C
      J = J+1
C
      IF(J.GT.JP) THEN
         PRINT*,' DIMENSION TOO SMALL J=',J
         CALL ABORT
      END IF
C
C     ------------------------------------------------------------------
C<A NAME="s2.1">
C*          2.1  SET ARRAYS FOR CODE TABLE TABLE REFERENCE, STARTING POI
C                FOR LIST OF CODE NUMBERS, LENGTH , LIST OF CODE NUMBERS
C                STARTING POINTERS AND LENGTH OF TEXT INFORMATION.
 210  CONTINUE
C
      READ(YENTRY,'(I6,1X,I4,1X,I4,1X,I2)') NREF(J),NLEN(J),NCODE,NLINE
C
      IF(J.EQ.1) THEN
         NSTART (J)  = 1
         NSTARTC(J)  = 1
         IPT = 1
         IIPT= 1
      ELSE
         NSTART(J)   = NSTART(J-1) + NLEN(J-1)
         IPT         = NSTART(J)
         IIPT        = IIPT + 1
         NSTARTC(IPT)= IIPT
      END IF
C
C
      NCODNUM(IPT)=NCODE
      NLENC ( IPT)=NLINE
C
      CTEXT (IIPT)=YENTRY(21:80)
C     ------------------------------------------------------------------
      IF(NLENC(IPT).GT.1) THEN
         DO 220 JA=1,NLENC(IPT)-1
         READ(21,'(A)',END=300) YENTRY
         IIPT=IIPT+1
         CTEXT(IIPT)=YENTRY(21:80)
 220     CONTINUE
      END IF
C
      IF(NLEN(J).GT.1) THEN
         DO 230 JA=1,NLEN(J)-1
         READ(21,'(A)',END=300) YENTRY
         READ(YENTRY,'(12X,I4,1X,I2)') NCODE,NLINE
         IPT   = IPT + 1
         IIPT  =IIPT + 1
         NCODNUM(IPT)= NCODE
         NSTARTC(IPT)=  IIPT
         NLENC  (IPT)=NLINE
         CTEXT(IIPT) = YENTRY(21:80)
         IF(NLENC(IPT).GT.1) THEN
            DO 240 JB=1,NLENC(IPT)-1
            READ(21,'(A)',END=300) YENTRY
            IIPT=IIPT+1
            CTEXT(IIPT)=YENTRY(21:80)
 240        CONTINUE
         END IF
 230     CONTINUE
      END IF
C
      GO TO 200
C
C     ------------------------------------------------------------------
C<A NAME="s3.">
C*          3.   WRITE WORKING CODE TABLE INTO FILE.
C                -----------------------------------
 300  CONTINUE
C
      OPEN(UNIT=22,FILE=YNAME,ERR=403,
     1             FORM='UNFORMATTED',
     3             STATUS='unknown')
c
      WRITE(22,IOSTAT=IOS,ERR=404) NREF,NSTART,NLEN,NCODNUM,
     1                             NSTARTC,NLENC,CTEXT
C
      CLOSE(21)
      CLOSE(22)
C     -----------------------------------------------------------------
C<A NAME="s3.1">
C*          3.1  WRITE TABLES ON OUTPUT FILE
C                ---------------------------
 310  CONTINUE
C
c      JEND=J
c      DO 311 J=1,JEND
C
c      IPT=NSTART(J)
c      IIPT=NSTARTC(IPT)
c      WRITE(*,999) NREF(J),NLEN(J),NCODNUM(IPT),NLENC(IPT),CTEXT(IIPT)
C
c      IF(NLENC(IPT).GT.1) THEN
c         DO 312 JA=1,NLENC(IPT)-1
c         IIPT = IIPT + 1
c         WRITE(*,998) CTEXT(IIPT)
c 312     CONTINUE
c      END IF
C
c      IF(NLEN(J).GT.1) THEN
c         DO 313 JB=1,NLEN(J)-1
c         IPT = IPT + 1
c         IIPT= NSTARTC(IPT)
c         WRITE(*,997) NCODNUM(IPT),NLENC(IPT),CTEXT(IIPT)
c         IF(NLENC(IPT).GT.1) THEN
c            DO 314 JC=1,NLENC(IPT)-1
c            IIPT= IIPT + 1
c            WRITE(*,998) CTEXT(IIPT)
c 314        CONTINUE
c         END IF
c 313     CONTINUE
c      END IF
C
c 311  CONTINUE
C
      write(*,'(1X )')
      write(*,'(1X ,a,i4)') 'Total number of entries in the Table C is',
     1                       j
C
      IF (LHOOK) CALL DR_HOOK('CTABLE',1,ZHOOK_HANDLE)
      RETURN
C     -----------------------------------------------------------------
 400  CONTINUE
C
 401  CONTINUE
C
      KERR=1
      WRITE(*,4401) IOS,YASC
 4401 FORMAT(1X ,'Open error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('CTABLE',1,ZHOOK_HANDLE)
      RETURN
C
 402  CONTINUE
      KERR=1
      WRITE(*,4402) IOS,YASC
 4402 FORMAT(1X ,'Read error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('CTABLE',1,ZHOOK_HANDLE)
      RETURN
C
 403  CONTINUE
C
      KERR=1
      WRITE(*,4403) IOS,yname
 4403 FORMAT(1X ,'Open error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('CTABLE',1,ZHOOK_HANDLE)
      RETURN
 404  CONTINUE
C
      KERR=1
      WRITE(*,4404) IOS,yname
 4404 FORMAT(1X ,'Write error ',i4,' on ',a)
      IF (LHOOK) CALL DR_HOOK('CTABLE',1,ZHOOK_HANDLE)
      RETURN
C
  997 FORMAT(1X ,14X,I4,1X,I2,1X,A)
  998 FORMAT(1X ,22X,A)
  999 FORMAT(1X ,2X,I6,1X,I4,1X,I4,1X,I2,1X,A)
C
      IF (LHOOK) CALL DR_HOOK('CTABLE',1,ZHOOK_HANDLE)
      END
