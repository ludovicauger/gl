      PROGRAM BUFRNT1
!
!**** *BUFRNT1*
!
!
!     PURPOSE.
!     --------
!         REPACKS BUFR MULTISUBSET DATA INTO SINGLE BUFR
!         MESSAGES AND  APPROPRIATE RDB KEY.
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
!          M. DRAGOSAVAC    *ECMWF*       15/02/95.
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
      INTEGER(KIND=JPIM),PARAMETER :: JSUP  =9
      INTEGER(KIND=JPIM),PARAMETER :: JSEC0 =3
      INTEGER(KIND=JPIM),PARAMETER :: JSEC1 =40
      INTEGER(KIND=JPIM),PARAMETER :: JSEC2 =64
      INTEGER(KIND=JPIM),PARAMETER :: JSEC3 =4
      INTEGER(KIND=JPIM),PARAMETER :: JSEC4 =2
      INTEGER(KIND=JPIM),PARAMETER :: JELEM =80000
      INTEGER(KIND=JPIM),PARAMETER :: JSUBS =400
      INTEGER(KIND=JPIM),PARAMETER :: JCVAL =150
      INTEGER(KIND=JPIM),PARAMETER :: JBUFL =64000
      INTEGER(KIND=JPIM),PARAMETER :: JBPW  =32
      INTEGER(KIND=JPIM),PARAMETER :: JTAB  =3000
      INTEGER(KIND=JPIM),PARAMETER :: JCTAB =120
      INTEGER(KIND=JPIM),PARAMETER :: JCTST =1800
      INTEGER(KIND=JPIM),PARAMETER :: JCTEXT=1200
      INTEGER(KIND=JPIM),PARAMETER :: JWORK =360000
      INTEGER(KIND=JPIM),PARAMETER :: JKEY  =46
      INTEGER(KIND=JPIM),PARAMETER :: JBYTE =80000
!
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=80000
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=360000
!
      INTEGER(KIND=JPIM) :: KRDEXL
      INTEGER(KIND=JPIM) :: KTDLEN
      INTEGER(KIND=JPIM) :: KTDLST(JELEM)
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(JELEM)
      INTEGER(KIND=JPIM) :: I,ICODE,IEND,IERR,II,IK,ILN,IN,IO,IOBS
      INTEGER(KIND=JPIM) :: IOUT(12800)
      INTEGER(KIND=JPIM) :: IRET,IST,ITL,ITLEN,IUNIT,IUNIT1
      INTEGER(KIND=JPIM) :: IX,IY,IZ,J,JJ,JZ
      INTEGER(KIND=JPIM) :: K,KAPP,KBOX,KBOXR
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KDLEN
      INTEGER(KIND=JPIM) :: KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KK,KKK,KLEN
      INTEGER(KIND=JPIM) :: KREQ(2)
      INTEGER(KIND=JPIM) :: KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KRQL
      INTEGER(KIND=JPIM) :: N,NARG,NBYTES,NFILE,NR,NVIND,NCOM
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      CHARACTER(LEN=8) :: CBOXN
      CHARACTER(LEN=8) :: CBOXU
      LOGICAL :: OCOMP,OO,OPRT,OSEC3,OENC
      REAL(KIND=JPRB) :: RQV(KELEM)
      REAL(KIND=JPRB) :: RVIND
      REAL(KIND=JPRB) :: VALS
      REAL(KIND=JPRB) :: VALUE(KVALS)
      REAl(KIND=JPRB) :: VALUES(KVALS)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      CHARACTER(LEN=256) :: CF(100)
      CHARACTER(LEN=256) :: COUT
      CHARACTER(LEN=256) :: CFIN
      CHARACTER(LEN=64)  :: CNAMES(KELEM)
      CHARACTER(LEN=24)  :: CUNITS(KELEM)
      CHARACTER(LEN=80)  :: CVALS(KVALS)
      CHARACTER(LEN=80)  :: YENC
      CHARACTER(LEN=256) :: CARG(10)
!
      EXTERNAL :: GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUFRNT1',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      KERR=0
      ITLEN=6400
      ITL=0
      JZ=0
      NBYTES=JBPW/8
      RVIND=1.7E38_JPRB
      NVIND=2147483647
      IOBS=0
      KRQL=0
      NR=0
      KREQ(1)=0
      KREQ(2)=0
      DO 102 I=1,KELEM
      RQV(I)=RVIND
      KRQ(I)=NVIND
 102  CONTINUE
!
!     INPUT FILE NAMES
!
      NARG=IARGC()
      IF(NARG.LT.4) THEN
         PRINT*,'USAGE -- bufr_nt1 -i infiles -o outfile'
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
      ELSEIF(CARG(J).EQ.'-o') THEN
         IO=J
      END IF
 105  CONTINUE
      IF(IO.EQ.0.OR.IN.EQ.0) THEN
          PRINT*,'USAGE -- bufr_nt1 -i infiles -o outfile'
          STOP
      END IF
!
      COUT=CARG(IO+1)
!
      IF(IO.LT.IN) THEN
         IST=IN+1
         IEND=NARG
      ELSE
         IST=IN+1
         IEND=IO-1
      END IF
!
      JJ=INDEX(COUT,' ')
!
      CALL PBOPEN(IUNIT1,COUT(1:JJ),'W',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED ON BUFR.DAT'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
      DO 101 II=IST,IEND
      CFIN=CARG(II)
      ILN=INDEX(CFIN,' ')
!
!*          1.2 OPEN FILE CONTAINING BUFR DATA.
!               -------------------------------
 120  CONTINUE
!
      IRET=0
      CALL PBOPEN(IUNIT,CFIN(1:ILN),'R',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
!     -----------------------------------------------------------------
!*          2. SET REQUEST FOR EXPANSION.
!              --------------------------
 200  CONTINUE
!
      OPRT=.FALSE.
      OENC=.TRUE.
      NCOM=1
      OCOMP=.FALSE.
      NR=1
      OSEC3=.FALSE.
!
!*          2.1 SET REQUEST FOR PARTIAL EXPANSION.
!               ----------------------------------
 210  CONTINUE
!
!     SET VARIABLE TO PACK BIG VALUES AS MISSING VALUE INDICATOR
!
!      KPMISS=1
!      KPRUS=0
!      CALL BUPRQ(KPMISS,KPRUS)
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
          GO TO 900
      END IF
      IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM'
      IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
      N=N+1
      KBUFL=KBUFL/NBYTES+1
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
         KEL=KVALS/KSUP(6)
         IF(KEL.GT.KELEM) KEL=KELEM
!
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      ELSE
         ITL=ITL+KBUFL
         IF(ITL.GT.ITLEN) THEN
            ITL=ITL-KBUFL
            ITL=ITL*NBYTES
            IERR=0
            CALL PBWRITE(IUNIT1,IOUT,ITL,IERR)
            IF(IERR.LT.0) THEN
               PRINT*,'ERROR WRITING INTO TARGET FILE.'
               CALL MY_EXIT(2)
            END IF
            JZ=0
            ITL=0
            ITL=ITL+KBUFL
            DO 432 IZ=1,KBUFL
            JZ=JZ+1
            IOUT(JZ)=KBUFF(IZ)
 432        CONTINUE

         ELSE
            DO 431 IZ=1,KBUFL
            JZ=JZ+1
            IOUT(JZ)=KBUFF(IZ)
 431        CONTINUE
!
         END IF
         GO TO 300

      END IF
!
      IF(IERR.NE.0) THEN
         IF(IERR.EQ.45) GO TO 300
         CALL MY_EXIT(2)
      END IF
!
      IOBS=IOBS+KSEC3(3)
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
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
      CALL BUPRT(ICODE,IST,IEND,KEL,CNAMES,CUNITS,CVALS,                &
     &           KVALS,VALUES,KSUP,KSEC1,IERR)
!
!              RESOLVE BIT MAPS
!
      IF(IEND.GT.KSEC3(3)) IEND=KSEC3(3)
!
      DO 461 IK=IST,IEND
!
      CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES,         &
     &           KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU,IERR)
!
      CALL BUPRTBOX(KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU)
!
 461  CONTINUE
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
!     -----------------------------------------------------------------
!*          6. PACK BUFR MESSAGE BACK INTO BUFR.
!              ---------------------------------
 600  CONTINUE
!

      KKK=0
      KSEC3(3)=1              ! ONE SUBSET
!     KSEC1(8)=1
!      KSEC1(15)=2
      KSEC3(4)=128            ! NO COMPRESSION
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
      IF(KSUP(6).EQ.0) THEN
         PRINT*,'ZERO SUBSETS'
         CALL MY_EXIT(2)
      END IF
!
      DO 621 IX=1,KSUP(6)
      DO 622 IY=1,KSUP(5)
      IZ=IY+(IX-1)*KEL
      VALUE(IY)=VALUES(IZ)
622   CONTINUE
!
!     REPACKING MULTISUBSET DATA ONE BY ONE
!
      IF(IAND(KSEC1(5),128).NE.0) THEN
         CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
         IF(KERR.NE.0) THEN
            PRINT*,'BUUKEY: ERROR'
            CALL MY_EXIT(2)
         END IF

!
!        GET INFORMATION FOR RDB KEY
!
         CALL BUCREKEY(KTDEXP,KSUP,KSEC1,KEY,VALUE,CVALS,KERR)
         IF(KERR.NE.0) THEN
            PRINT*,'BUCREKEY: ERROR ',KERR
            KERR=0
            GO TO 621
         END IF
!
!        PACK NEW RDB KEY
!

         CALL BUPKEY(KEY,KSEC1,KSEC2,KERR)
         IF(KERR.NE.0) THEN
            PRINT*,'BUPKEY:ERROR'
            CALL MY_EXIT(2)
         END IF
      END IF
!
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                       &
     &             KTDLEN,KTDLST,KDLEN,KDATA,KEL,                       &!KSUP(5),
     &             KVALS,VALUE,CVALS,KBUFL,KBUFR,KERR)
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
      ITL=ITL+KBUFL
      IF(ITL.GT.ITLEN) THEN
         ITL=ITL-KBUFL
         ITL=ITL*NBYTES
         IERR=0
         CALL PBWRITE(IUNIT1,IOUT,ITL,IERR)
         IF(IERR.LT.0) THEN
            PRINT*,'ERROR WRITING INTO TARGET FILE.'
            CALL MY_EXIT(2)
         END IF
         JZ=0
         ITL=0
         ITL=ITL+KBUFL
         DO 632 IZ=1,KBUFL
         JZ=JZ+1
         IOUT(JZ)=KBUFR(IZ)
 632     CONTINUE
      ELSE
         DO 631 IZ=1,KBUFL
         JZ=JZ+1
         IOUT(JZ)=KBUFR(IZ)
 631     CONTINUE
!
      END IF

 621  CONTINUE
!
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
      ELSE
         PRINT*,' BUFR : ERROR= ',IERR
      END IF
!
 900  CONTINUE
!
      CALL PBCLOSE(IUNIT,IRET)
 101  CONTINUE
!
      ITL=ITL*NBYTES
      IERR=0
      CALL PBWRITE(IUNIT1,IOUT,ITL,IERR)
      IF(IERR.LT.0) THEN
         PRINT*,'ERROR WRITING INTO TARGET FILE.'
         CALL MY_EXIT(2)
      END IF
      CALL PBCLOSE(IUNIT1,IRET)
!
      IF (LHOOK) CALL DR_HOOK('BUFRNT1',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFRNT1
!
!
      SUBROUTINE  BUCREKEY(KTDEXP,KSUP,KSEC1,KEY,VALUES,CVALS,KERR)
!**** *BUCREKEY*
!
!
!     PURPOSE.
!     --------
!
!          EXTRACT ELEMENTS NEEDED FOR RDB KEY DEFINITION
!          FROM VALUES AND CVALS ARRAYS.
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
!          NONE.
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!
!          M. DRAGOSAVAC    *ECMWF*       06/02/95.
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
!      IMPLICIT LOGICAL(O,G), CHARACTER*8(C,H,Y)
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: KTDEXP(*)
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: KSUP(*)
      INTEGER(KIND=JPIM) :: KEY(*)
      INTEGER(KIND=JPIM) :: KERR
      INTEGER(KIND=JPIM) :: I,IP,IPAID,IPARN,IPBLOK,IPBUOY
      INTEGER(KIND=JPIM) :: IPDAY,IPHOUR,IPLAT,IPLON
      INTEGER(KIND=JPIM) :: IPMINUTE,IPMONTH,IPSECOND
      INTEGER(KIND=JPIM) :: IPSHIP,IPSID,IPSTAT,IPYEAR,INCH,J
      REAL(KIND=JPRB) :: VALUES(*)
      REAL(KIND=JPRB) :: EPS,RVIND
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!     -------------------------------------------------------------
      CHARACTER(LEN=*) :: CVALS(*)
      CHARACTER(LEN=5) :: CBLOCK
!
      IF (LHOOK) CALL DR_HOOK('BUCREKEY',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     IPAID - AIRCRAFT FLIGHT NUMBER INDEX
!     IPSID - SATELLITE IDENTIFIER INDEX
!     IPBUOY - BUOY/PLATFORM IDENTIFIER INDEX
!     IPARN - AIRCRAFT REGISTRATION NUMBER INDEX
!     IPSHIP - SHIPS' CALL SIGN INDEX
!     IPBLOK - WMO BLOCK NUMBER INDEX
!     IPSTAT - WMO STATION NUMBER INDEX
!     IPYEAR - YEAR INDEX
!     IPMONTH - MONTH INDEX
!     IPDAY - DAY INDEX
!     IPHOUR - HOUR INDEX
!     IPMINUTE - MINUTE INDEX
!     IPSECOND - SECOND INDEX
!     IPLAT - LATITUDE INDEX
!     IPLON - LONGITUDE INDEX
!     IPLAT - LATITUDE INDEX
!     IPLON - LONGITUDE INDEX
!
      KERR=0
      EPS=10.E-11_JPRB
      RVIND=1.7E38_JPRB
      IPAID=0
      IPSID=0
      IPBUOY=0
      IPARN=0
      IPSHIP=0
      IPBLOK=0
      IPSTAT=0
      IPYEAR=0
      IPMONTH=0
      IPDAY=0
      IPHOUR=0
      IPMINUTE=0
      IPSECOND=0
      IPLAT=0
      IPLON=0
      DO 107 I=16,24
      KEY(I)=32
 107  CONTINUE
!
      DO 101 I=1,23
!     IF(KTDEXP(I).EQ.001006) IPAID=I
      IF(KTDEXP(I).EQ.001007) IPSID=I
      IF(KTDEXP(I).EQ.001005) IPBUOY=I
!     IF(KTDEXP(I).EQ.001008) IPARN=I
!     IF(KTDEXP(I).EQ.001011) IPSHIP=I
      IF(KTDEXP(I).EQ.001001) IPBLOK=I
      IF(KTDEXP(I).EQ.001002) IPSTAT=I
      IF(KTDEXP(I).EQ.004001) IPYEAR=I
      IF(KTDEXP(I).EQ.004002) IPMONTH=I
      IF(KTDEXP(I).EQ.004003) IPDAY=I
      IF(KTDEXP(I).EQ.004004) IPHOUR=I
      IF(KTDEXP(I).EQ.004005) IPMINUTE=I
      IF(KTDEXP(I).EQ.004006) IPSECOND=I
      IF(KTDEXP(I).EQ.005001) IPLAT=I
      IF(KTDEXP(I).EQ.006001) IPLON=I
      IF(KTDEXP(I).EQ.005002) IPLAT=I
      IF(KTDEXP(I).EQ.006002) IPLON=I
 101  CONTINUE
!
      KEY(4)=VALUES(IPYEAR)
      KEY(5)=VALUES(IPMONTH)
      KEY(6)=VALUES(IPDAY)
      KEY(7)=VALUES(IPHOUR)
      KEY(8)=VALUES(IPMINUTE)
      IF(IPSECOND.NE.0) KEY(9)=VALUES(IPSECOND)
!
      IF((ABS(VALUES(IPLON)-RVIND)).LT.EPS.OR.                          &
     &   (ABS(VALUES(IPLAT)-RVIND)).LT.EPS) THEN
          KERR=1
          PRINT*,'FOUND VALUES(IPLON)=',VALUES(IPLON)
          PRINT*,'FOUND VALUES(IPLAT)=',VALUES(IPLAT)
          IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
          RETURN
      ELSE
         KEY(10)=NINT(VALUES(IPLON)*100000.0_JPRB+18000000)
         KEY(11)=NINT(VALUES(IPLAT)*100000.0_JPRB+9000000)
         KEY(12)=NINT(VALUES(IPLON)*100000.0_JPRB+18000000)
         KEY(13)=NINT(VALUES(IPLAT)*100000.0_JPRB+9000000)
      END IF
      KEY(14)=1
!
!        SATELITTE ID
!
      IF(IPSID.NE.0) THEN
         KEY(15)=VALUES(IPSID)
      END IF
!
!        WMO BLOCK AND STATION NUMBER
!
      IF(IPBLOK.NE.0) THEN
         IF(ABS(VALUES(IPBLOK)-RVIND).LT.EPS.OR.                        &
     &       ABS(VALUES(IPSTAT)-RVIND).LT.EPS) THEN
             KERR=1
             PRINT*,'FOUND VALUES(IPBLOK)=',VALUES(IPBLOK)
             PRINT*,'FOUND VALUES(IPSTAT)=',VALUES(IPSTAT)
             IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
             RETURN
         END IF
!
         KEY(16)=NINT(VALUES(IPBLOK))*1000+NINT(VALUES(IPSTAT))
         WRITE(CBLOCK,'(I5.5)') KEY(16)
         J=15
         DO 105 I=1,5
         KEY(J+I)=ICHAR(CBLOCK(I:I))
 105     CONTINUE
      END IF
!
!        BUOY/PALTFORM ID
!
      IF(IPBUOY.NE.0) THEN
         IF(ABS(VALUES(IPBUOY)-RVIND).LT.EPS) THEN
             KERR=1
             PRINT*,'FOUND VALUES(IPBUOY)=',VALUES(IPBUOY)
             IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
             RETURN
         END IF

         KEY(16)=NINT(VALUES(IPBUOY))
         WRITE(CBLOCK,'(I5.5)') KEY(16)
         J=15
         DO 106 I=1,5
         KEY(J+I)=ICHAR(CBLOCK(I:I))
 106     CONTINUE
      END IF
!
!        AIRCRAFT IDENTIFIER
!
      IF(IPAID.NE.0) THEN
        IF(ABS(VALUES(IPAID)-RVIND).LT.EPS) THEN
           KERR=1
           PRINT*,'FOUND VALUES(IPAID)=',VALUES(IPAID)
           IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
           RETURN
        END IF
        IP=(VALUES(IPAID)/1000)
        INCH=NINT(VALUES(IPAID)-IP*1000)
        J=15
        DO 102 I=1,INCH
        KEY(J+I)=ICHAR(CVALS(IP)(I:I))
 102    CONTINUE
      END IF
!
!        AIRCRAFT REGISTRATION NUMBER
!
      IF(IPARN.NE.0) THEN
        IF(ABS(VALUES(IPARN)-RVIND).LT.EPS) THEN
           KERR=1
           PRINT*,'FOUND VALUES(IPARN)=',VALUES(IPARN)
           IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
           RETURN
        END IF
        IP=(VALUES(IPARN)/1000)
        INCH=NINT(VALUES(IPARN)-IP*1000)
        J=15
        DO 103 I=1,INCH
        KEY(J+I)=ICHAR(CVALS(IP)(I:I))
 103    CONTINUE
      END IF
!
!       SHIP'S CALL SIGN
!
      IF(IPSHIP.NE.0) THEN
        IF(ABS(VALUES(IPSHIP)-RVIND).LT.EPS) THEN
           KERR=1
           PRINT*,'FOUND VALUES(IPSHIP)=',VALUES(IPSHIP)
           IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
           RETURN
        END IF
        IP=(VALUES(IPSHIP)/1000)
        INCH=NINT(VALUES(IPSHIP)-IP*1000)
        J=15
        DO 104 I=1,INCH
        KEY(J+I)=ICHAR(CVALS(IP)(I:I))
 104    CONTINUE
      END IF
      IF (LHOOK) CALL DR_HOOK('BUCREKEY',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE  BUCREKEY
