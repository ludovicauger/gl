      PROGRAM BUFRREPACK
!
!**** *BUFRREPACK*
!
!
!     PURPOSE.
!     --------
!         REPACKS BUFR  DATA.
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
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=40000
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=360000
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
      INTEGER(KIND=JPIM),PARAMETER :: JBYTE =80000
!
      INTEGER(KIND=JPIM) :: IOUT(12800)
      INTEGER(KIND=JPIM) :: IHEIGHT(10000)
      INTEGER(KIND=JPIM) :: I,IA,IB,IBB,IEND,IERR
      INTEGER(KIND=JPIM) :: IFOUND,ICODE,II,III,IIII
      INTEGER(KIND=JPIM) :: IK,IKBUFL,IL,ILN,IN
      INTEGER(KIND=JPIM) :: IO,IOBS,IOS,IRET,IST,ITL
      INTEGER(KIND=JPIM) :: ITLEN,IUNIT,IUNIT1,IUNIT2
      INTEGER(KIND=JPIM) :: J,JJ,JJL,JZ
      INTEGER(KIND=JPIM) :: K,KAPP,KBOX,KBOXR
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KK,KKK,KLEN,KPMISS,KPRUS
      INTEGER(KIND=JPIM) :: KREQ(2)
      INTEGER(KIND=JPIM) :: KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KRQL
      INTEGER(KIND=JPIM) :: KDLEN
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(JELEM)
      INTEGER(KIND=JPIM) :: KTDEXP1(JELEM)
      INTEGER(KIND=JPIM) :: KTDLEN
      INTEGER(KIND=JPIM) :: KTDLEN1
      INTEGER(KIND=JPIM) :: KTDLST(JELEM)
      INTEGER(KIND=JPIM) :: KTDLST1(JELEM)
      INTEGER(KIND=JPIM) :: N,NARG,NBYTES,NCOM,NFILE,NHEIGHT
      INTEGER(KIND=JPIM) :: NOKEY,NR,NVIND,NW
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      LOGICAL :: OCOMP,OHEIGHT,OO,OPRT,OENC,OSEC3
      CHARACTER(LEN=8) :: CBOXN,CBOXU
      REAL(KIND=JPRB) :: RQV(KELEM)
      REAL(KIND=JPRB) :: RVIND
      REAL(KIND=JPRB) :: VALS
      REAL(KIND=JPRB) :: VALUE(KVALS)
      REAL(KIND=JPRB) :: VALUES(KVALS)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      CHARACTER(LEN=9)   :: callsn(10000)
      CHARACTER(LEN=9)   :: csgn
      CHARACTER(LEN=256) :: CF(100)
      CHARACTER(LEN=256) :: COUT,CFIN,clist
      CHARACTER(LEN=64)  :: CNAMES(KELEM)
      CHARACTER(LEN=24)  :: CUNITS(KELEM)
      CHARACTER(LEN=80)  :: CVALS(KVALS)
      CHARACTER(LEN=80)  :: YENC
      CHARACTER(LEN=256) :: CARG(10)
!
      LOGICAL :: olist
      EXTERNAL :: GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUFRREPACK',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      olist=.false.
      callsn(1)=' '
      iunit2=55
      ITLEN=6400
      ITL=0
      IL=0
      JZ=0
      NW=0
      N=0
      NBYTES=JBPW/8
      RVIND=1.7E38_JPRB
      NVIND=2147483647
      IOBS=0
      KRQL=0
      NR=2555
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
         PRINT*,'USAGE -- bufr_ship_anmh -f list -i infile -o outfile'
         STOP
      END IF
      NFILE=NARG
!
      DO 104 J=1,NARG
      CALL GETARG(J,CARG(J))
 104  CONTINUE

      IL=0
      II=0
      IO=0
      DO 105 J=1,NARG
      IF(CARG(J).EQ.'-i') THEN
         IN=J
      ELSEIF(CARG(J).EQ.'-o') THEN
         IO=J
      ELSEIF(CARG(J).EQ.'-f') THEN
         IL=J
      END IF
 105  CONTINUE
!
      IF(IO.EQ.0.OR.IN.EQ.0) THEN
         PRINT*,'USAGE -- bufr_ship_anmh -f list -i infile -o outfile'
         STOP
      END IF
!
      COUT=CARG(IO+1)
!
      if(IL.ne.0) then
         olist=.true.
         clist=carg(IL+1)
!
         jjl=INDEX(clist,' ')
         jjl=jjl-1
      end if
!
!
      JJ=INDEX(COUT,' ')
      JJ=JJ-1
!
      CALL PBOPEN(IUNIT1,COUT(1:JJ),'W',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED ON BUFR.DAT'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
      CFIN=CARG(IN+1)
      ILN=INDEX(CFIN,' ')
      iln=iln-1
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
      IF(OLIST) THEN
         open(iunit2,file=clist(1:jjl),iostat=ios,status='old')
         if(ios.ne.0) then
            stop 'Open error on list'
         end if
!
         I=0
         DO WHILE(IOS.EQ.0)
         I=I+1
         READ(IUNIT2,'(A,1X,I5)',IOSTAT=IOS) CALLSN(I),IHEIGHT(I)
         END DO
!
         close(IUNIT2)
!
      END IF
      NHEIGHT=I-1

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
      NR=0
      OSEC3=.FALSE.
!
!*          2.1 SET REQUEST FOR PARTIAL EXPANSION.
!               ----------------------------------
 210  CONTINUE
!
!     SET VARIABLE TO PACK BIG VALUES AS MISSING VALUE INDICATOR
!
      KPMISS=1
      KPRUS=0
      NOKEY=0
      CALL BUPRQ(KPMISS,KPRUS,NOKEY)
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
      IKBUFL=KBUFL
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
         CALL MY_EXIT(2)
      END IF
!
       if(ksec1(7).ne.9.and.ksec1(7).ne.11.and.                         &
     &    ksec1(7).ne.13.and.ksec1(7).ne.19) go to 630
!
      IF(KSUP(6).GT.1) THEN
         KEL=JWORK/KSUP(6)
         IF(KEL.GT.JELEM) KEL=JELEM
      ELSE
         KEL=KELEM
      END IF
!
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,    &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
!
      IF(IERR.NE.0) THEN
         CALL MY_EXIT(2)
      END IF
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
!     IF(.NOT.OENC) GO TO 300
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
      KBUFL=JBUFL
!
!     GET REPLICATION FACTORS
!
      KK=0
      DO 601 K=1,KSUP(5)
      IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002.OR.                   &
     &   KTDEXP(K).EQ.31000) THEN
         KK=KK+1
         KDATA(KK)=NINT(VALUES(K))
      END IF
 601  CONTINUE
!
      KDLEN=2
      IF(KK.NE.0) KDLEN=KK
!
!     --------------------------------
!     |Modification to sections error|
!     --------------------------------
!
!     If ship already got ship anemometer height
!     write data to target file
!
      oheight=.true.
      do i=1,ktdlen
       if(KTDLST(i).eq.010197) then
          oheight=.false.
          go to 630
       end if
      end do
!
      j=0
      do i=1,2
       j=j+1
       ktdlst1(j)=ktdlst(i)
      end do
      j=j+1
      ktdlst1(j)=010197
      j=j+1
      ktdlst1(j)=222000
      j=j+1
      ktdlst1(j)=101034
      j=j+1
      ktdlst1(j)=031031
      j=j+1
      ktdlst1(j)=001031
      j=j+1
      ktdlst1(j)=001032
      j=j+1
      ktdlst1(j)=101034
      j=j+1
      ktdlst1(j)=033007

      ktdlen1=j

!
!    ----------------------------------------
!    ! Modification to data section         !
!    ----------------------------------------
!
      ib=0
      do iii=1,ksup(6)
      do iiii=1,33
        ia=iiii+(iii-1)*kel
        ib=ib+1
        ibb=ib+(iii-1)*kel
        value(ibb)=values(ia)
      end do
      end do
!
      if(olist) then
         do iii=1,ksup(6)
         do iiii=34,34
           ia=iiii+(iii-1)*kel
           ib=ib+1
           ibb=ib+(iii-1)*kel
           ifound=0
           csgn=cvals(1)(1:9)
           call search(callsn,nheight,csgn,ifound)
           if(ifound.ne.0) then
              value(ibb)=iheight(ifound)
           else
              value(ibb)=rvind
           end if
         end do
         end do
      else
         do iii=1,ksup(6)
         do iiii=34,34
           ia=iiii+(iii-1)*kel
           ib=ib+1
           ibb=ib+(iii-1)*kel
           value(ibb)=rvind
         end do
         end do
      end if
!
      do iii=1,ksup(6)
      do iiii=34,67
        ia=iiii+(iii-1)*kel
        ib=ib+1
        ibb=ib+(iii-1)*kel
        value(ibb)=values(ia)
      end do
      end do
!
!     insert data present indicator
!
      ib=ib+1
      do iii=1,ksup(6)
        ibb=ib+(iii-1)*kel
        value(ibb)=0.
      end do
      do iii=1,ksup(6)
      do iiii=68,102
        ia=iiii+(iii-1)*kel
        ib=ib+1
        ibb=ib+(iii-1)*kel
        value(ibb)=values(ia)
      end do
      end do
!
!     insert% confidance
!
      ib=ib+1
      do iii=1,ksup(6)
        ibb=ib+(iii-1)*kel
        value(ibb)=70.
      end do
!
      kdata(1)=kdata(1)+1
      kdata(2)=kdata(2)+1
!
!     -----------------------------------------------------------------------
!
!*          6.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
 620  CONTINUE
!
      IF(KSEC1(5).NE.0) THEN
         CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
         IF(KERR.NE.0) THEN
            PRINT*,'BUUKEY: ERROR ',KERR
            CALL MY_EXIT(2)
         END IF
      END IF
!
      IF(KSUP(6).EQ.0) THEN
         PRINT*,'ZERO SUBSETS'
         CALL MY_EXIT(2)
      END IF
!
!
!     GET INFORMATION FOR RDB KEY
!
!     CALL BUCREKEY(KEL,KTDEXP,KSUP,KSEC1,KSEC3,KEY,
!    1              VALUES,CVALS,KERR)
!     IF(KERR.NE.0) THEN
!        PRINT*,'ERROR IN BUCREKEY.'
!        CALL MY_EXIT(2)
!     END IF
!
!     PACK NEW RDB KEY
!
      ksec1(5)=128
      ksec2(1)=52
!
      CALL BUPKEY(KEY,KSEC1,KSEC2,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
!     KSEC3(4)=128
!     IF(KSEC3(3).GT.1) KSEC3(4)=192
!     IF(KSEC3(4).EQ.0) KSEC3(4)=192
!
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                       &
     &             KTDLEN1,KTDLST1,KDLEN,KDATA,KEL,                     &!KSUP(5),
     &             KVALS,VALUE,CVALS,KBUFL,KBUFR,KERR)
!
      IF(KERR.GT.0) THEN
         PRINT*,'ERROR DURING ENCODING.'
         CALL MY_EXIT(2)
      END IF
!
!           6.3 WRITE PACKED BUFR MESSAGE INTO FILE.
!               ------------------------------------
 630  CONTINUE
!
      if((ksec1(7).eq.9.or.ksec1(7).eq.11.or.                           &
     &   ksec1(7).eq.13.or.ksec1(7).eq.19).and.oheight) then
         IKBUFL=KBUFL*4
         CALL PBWRITE(IUNIT1,KBUFR,IKBUFL,IERR)
         IF(IERR.LT.0) THEN
            PRINT*,'ERROR WRITING INTO TARGET FILE.'
            CALL MY_EXIT(2)
         END IF
      else
         CALL PBWRITE(IUNIT1,KBUFF,IKBUFL,IERR)
         IF(IERR.LT.0) THEN
            PRINT*,'ERROR WRITING INTO TARGET FILE.'
            CALL MY_EXIT(2)
         END IF
      end if
!
      NW=NW+1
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
         PRINT*,'NUMBER OF RECORDS CONVERTED ',NW
!
      ELSE
         PRINT*,' BUFR : ERROR= ',IERR
      END IF
!
 900  CONTINUE
!
      PRINT*,'NUMBER OF RECORDS PROCESSED ',N
      PRINT*,'NUMBER OF RECORDS CONVERTED ',NW
!
      CALL PBCLOSE(IUNIT,IRET)
!
      CALL PBCLOSE(IUNIT1,IRET)
!
      IF (LHOOK) CALL DR_HOOK('BUFRREPACK',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFRREPACK

      SUBROUTINE  BUCREKEY(KELEM,KTDEXP,KSUP,KSEC1,KSEC3,KEY,           &
     &                     VALUES,CVALS,KERR)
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
      INTEGER(KIND=JPIM) :: KELEM
      INTEGER(KIND=JPIM) :: KTDEXP(*)
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: KSEC3(*)
      INTEGER(KIND=JPIM) :: KSUP(*)
      INTEGER(KIND=JPIM) :: KEY(*)
      INTEGER(KIND=JPIM) :: KERR
      INTEGER(KIND=JPIM) :: I,IP,IPAID,IPARN,IPBLOK,IPBUOY
      INTEGER(KIND=JPIM) :: IPDAY,IPHOUR,IPLAT,IPLON
      INTEGER(KIND=JPIM) :: IPMINUTE,IPMONTH,IPSECOND
      INTEGER(KIND=JPIM) :: IPSHIP,IPSID,IPSTAT
      INTEGER(KIND=JPIM) :: IPYEAR,INCH,J
      REAL(KIND=JPRB) :: VALUES(*)
      REAL(KIND=JPRB) :: EPS,RVIND,RMINLAT,RMINLON,RMAXLAT,RMAXLON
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
      IF(KTDEXP(I).EQ.001006) IPAID=I
      IF(KTDEXP(I).EQ.001007) IPSID=I
      IF(KTDEXP(I).EQ.001005) IPBUOY=I
      IF(KTDEXP(I).EQ.001008) IPARN=I
      IF(KTDEXP(I).EQ.001011) IPSHIP=I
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
         CALL FMMH( IPLAT,IPLON,KELEM,VALUES,KSEC3,RMINLAT,RMINLON,     &
     &           RMAXLAT,RMAXLON)

         KEY(10)=NINT(RMINLON*100000.0_JPRB+18000000)
         KEY(11)=NINT(RMINLAT*100000.0_JPRB+9000000)
         KEY(12)=NINT(RMAXLON*100000.0_JPRB+18000000)
         KEY(13)=NINT(RMAXLAT*100000.0_JPRB+9000000)
      END IF
!
      KEY(14)=KSEC3(3)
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
!
!
      SUBROUTINE FMMH(KLA,KLO,KELEM,VALUES,KSEC3,RMINLAT,RMINLON,       &
     &                RMAXLAT,RMAXLON)
!
!**** *FMM*
!
!
!     PURPOSE.
!     --------
!         FIND MINIMUM AND MAXIMUM LATITUDE AND LOGITUDE.
!
!**   INTERFACE.
!     ----------
!
!         *CALL* *FMMH(KLA,KLO,VALUES,KSEC3,RMINLAT,RMINLON,
!                      RMAXLAT,RMAXLON)*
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
!         NONE.
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!          M. DRAGOSAVAC    *ECMWF*       15/04/1991.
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
      INTEGER(KIND=JPIM) :: KLA
      INTEGER(KIND=JPIM) :: KLO
      INTEGER(KIND=JPIM) :: KELEM
      INTEGER(KIND=JPIM) :: KSEC3(*)
      INTEGER(KIND=JPIM) :: I,ISUB,KLAI,KLOI
      REAL(KIND=JPRB) :: RMINLAT
      REAL(KIND=JPRB) :: RMINLON
      REAL(KIND=JPRB) :: RMAXLAT
      REAL(KIND=JPRB) :: RMAXLON
      REAL(KIND=JPRB) :: RNLAT,RNLON
      REAL(KIND=JPRB) :: RVIND
      REAL(KIND=JPRB) :: VALUES(*)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!     -----------------------------------------------------------------
!*          1.   FIND MIN/MAX LATITUDES/LONGITUDES.
!                ----------------------------------
      IF (LHOOK) CALL DR_HOOK('FMMH',0,ZHOOK_HANDLE)
 100  CONTINUE
!
      RVIND=1.7E38_JPRB
!
      ISUB=KSEC3(3)
!
!
      DO 101 I=1,ISUB
      KLAI=KELEM*(I-1)+KLA
      IF(VALUES( KLAI).NE.RVIND)                                        &
     &   THEN
            RMINLAT=VALUES( KLAI)
            GO TO 105
         END IF
 101  CONTINUE
!
 105  CONTINUE
!
      DO 110 I=1,ISUB
!
      KLAI=KELEM*(I-1)+KLA
      IF(VALUES( KLAI).EQ.RVIND) GO TO 110
      RNLAT=VALUES( KLAI)
      IF(RNLAT.LT.RMINLAT) RMINLAT=RNLAT
!
 110  CONTINUE
!
      DO 111 I=1,ISUB
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).NE.RVIND) THEN
         RMINLON=VALUES( KLOI)+180.0_JPRB
         GO TO 115
      END IF
 111  CONTINUE
!
 115  CONTINUE
!
      DO 120 I=1,ISUB
!
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).EQ.RVIND) GO TO 120
      RNLON=VALUES( KLOI)+180.0_JPRB
      IF(RNLON.LT.RMINLON) RMINLON=RNLON
!
 120  CONTINUE
!
      DO 121 I=1,ISUB
      KLAI=KELEM*(I-1)+KLA
      IF(VALUES(KLAI).NE.RVIND) THEN
         RMAXLAT=VALUES( KLAI)
         GO TO 125
      END IF
 121  CONTINUE
!
 125  CONTINUE
!
      DO 130 I=1,ISUB
!
      KLAI=KELEM*(I-1)+KLA
      IF(VALUES( KLAI).EQ.RVIND) GO TO 130
      RNLAT=VALUES( KLAI)
      IF(RNLAT.GT.RMAXLAT) RMAXLAT=RNLAT
!
 130  CONTINUE
!
!
      DO 131 I=1,ISUB
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).NE.RVIND) THEN
         RMAXLON=VALUES( KLOI)+180.0_JPRB
         GO TO 135
      END IF
 131  CONTINUE
!
 135  CONTINUE
!
      DO 140 I=1,ISUB
!
      IF(VALUES( KLOI).EQ.RVIND) GO TO 140
      RNLON=VALUES( KLOI)+180.0_JPRB
      IF(RNLON.GT.RMAXLON) RMAXLON=RNLON
!
 140  CONTINUE
!
      RMINLON=RMINLON-180.0_JPRB
      RMAXLON=RMAXLON-180.0_JPRB
!
!
!*          2. CHECK IF ALL OBSERVATION FITS IN THE BOX.
!              -----------------------------------------
 200  CONTINUE
!
      DO 201 I=1,ISUB
!
      KLAI=KELEM*(I-1)+KLA
      KLOI=KELEM*(I-1)+KLO
      IF((VALUES( KLAI).LT.RMINLAT.AND.VALUES( KLAI).GT.RMAXLAT).OR.    &
     &   (VALUES( KLOI).LT.RMINLON.AND.VALUES( KLOI).GT.RMAXLON) )      &
     &   GO TO 210
 201  CONTINUE
!
!     ALL DATA IN THE BOX
!
      IF (LHOOK) CALL DR_HOOK('FMMH',1,ZHOOK_HANDLE)
      RETURN
!
!*          2.1 FIND MAX NEGATIVE LONGITUDE AND MIN POSITIVE LONGITUDE.
!               -------------------------------------------------------
 210  CONTINUE
!
      DO 211 I=1,ISUB
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).NE.RVIND) THEN
         IF(VALUES( KLOI).LT.0) THEN
            RMAXLON=VALUES( KLOI)
            GO TO 215
         END IF
      END IF
 211  CONTINUE
!
!     NEGATIVE LONGITUDES NOT FOUND
!
      PRINT*,'FMM:NEGATIVE LONGITUDES NOT FOUND'
      IF (LHOOK) CALL DR_HOOK('FMMH',1,ZHOOK_HANDLE)
      RETURN
!
 215  CONTINUE
!
      DO 220 I=1,ISUB
!
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).EQ.RVIND) GO TO 220
      IF(VALUES( KLOI).LT.0) THEN
         RNLON=VALUES( KLOI)
         IF(RNLON.GT.RMAXLON) RMAXLON=RNLON
      END IF
!
 220  CONTINUE
!
!*          2.3 FIND MIN POSITIVE LONGITUDE.
!
 230  CONTINUE
      DO 231 I=1,ISUB
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).NE.RVIND) THEN
         IF(VALUES( KLOI).GE.0) THEN
            RMINLON=VALUES( KLOI)
            GO TO 235
         END IF
      END IF
 231  CONTINUE
!
!     POSITIVE LONGITUDES NOT FOUND
!
      PRINT*,'FMM:POSITIVE LONGITUDES NOT FOUND'
      IF (LHOOK) CALL DR_HOOK('FMMH',1,ZHOOK_HANDLE)
      RETURN
!
 235  CONTINUE
!
      DO 232 I=1,ISUB
!
      KLOI=KELEM*(I-1)+KLO
      IF(VALUES( KLOI).EQ.RVIND) GO TO 232
      IF(VALUES( KLOI).GE.0) THEN
         RNLON=VALUES( KLOI)
         IF(RNLON.LT.RMINLON) RMINLON=RNLON
      END IF
!
 232  CONTINUE

      IF (LHOOK) CALL DR_HOOK('FMMH',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE FMMH
!
!
      SUBROUTINE CUTZERO(CHARPAR,KMIN)
!
!**** CUTZERO - SUBROUTINE TO REMOVE ZERO CHARACTERS.
!
!**   PURPOSE
!     -------
!
!     TO REMOVE ZERO-FILL CHARACTERS FROM THE END OF A CHARACTER
!     VARIABLE.
!
!     INTERFACE
!     ---------
!
!     CALL CUTZERO(CHARPAR,KMIN)
!
!          CHARPAR  - CHARACTER VARIABLE WHICH MAY HAVE ZEROS AT THE
!                     END OF THE VALID CHARACTERS, WHICH NEED TO BE
!                     REMOVED;
!                     RETURNED WITH THE ZERO CHARACTERS CONVERTED TO
!                     BLANK.
!
!          KMIN     - INTEGER VARIABLE INDICATING A MINIMUM NUMBER OF
!                     CHARACTERS AT THE BEGINNING OF THE STRING WHICH
!                     MUST NOT BE CHANGED
!
!     THUS:
!
!     CHARPAR='ABC0000'
!     CALL CUTZERO(CHARPAR,4)
!
!     WOULD RETURN THE VALUE 'ABC0   ' IN CHAR, AND WOULD NOT
!     ALTER THE FIRST 4 CHARACTERS.
!
!     METHOD
!     ------
!
!     THE STRIG IS TESTED FOR THE EXISTANCE OF A ZERO CHARACTER.
!     IF NONE IS FOUND, NO CHANGE TAKES PLACE.
!     IF ONE OR MORE ZERO CHARACTERS ARE PRESENT, THE END OF THE
!     STRING IS LOCATED. WORKING BACKWARDS FROM THE END TO THE
!     KMIN-1 POSITION, CHARACTERS ARE TESTED FOR ZERO. IF A ZERO
!     IS FOUND, IT IS REPLACED BY BLANK. IF A NON-ZERO IS FOUND,
!     THE REPLACEMENT LOOP TERMINATES.
!
!     MODIFICATIONS
!     -------------
!
!     ORIGINAL VERSION - 25.01.95 - REX GIBSON - ECMWF.
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: KMIN
      INTEGER(KIND=JPIM) :: I1,I2,I3,J
!
      CHARACTER(LEN=*) :: CHARPAR
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      CHARACTER(LEN=1) :: YZERO
      INTEGER(KIND=JPIM) :: LEN
!
!     -----------------------------------------------------------
!
!*     1.     FIND AND REPLACE THE ZERO CHARACTERS.
!
      IF (LHOOK) CALL DR_HOOK('CUTZERO',0,ZHOOK_HANDLE)
  100 CONTINUE
      YZERO=CHAR(0)
      I1=INDEX(CHARPAR,'0')
      IF (I1.GT.0) THEN
         I2=MAX(I1,KMIN+1)
         I3=INDEX(CHARPAR,' ')-1
         IF (I3.LE.0) THEN
            I3=LEN(CHARPAR)
         ENDIF
         DO 112 J=I3,I2,-1
         IF (CHARPAR(J:J).EQ.'0') THEN
             CHARPAR(J:J)=' '
         ELSEIF (CHARPAR(J:J).EQ.YZERO) THEN
             GO TO 112
         ELSE
             GO TO 114
         ENDIF
  112    CONTINUE
!
  114    CONTINUE
      ENDIF
!
!     -----------------------------------------------------------
!
!*     2.     RETURN.
!
  200 CONTINUE
!
      IF (LHOOK) CALL DR_HOOK('CUTZERO',1,ZHOOK_HANDLE)
      ENDSUBROUTINE CUTZERO
!
!
      SUBROUTINE SEARCH(KARRAY,K,KVAL,KINDEX)
!
!**** *SEARCH*
!
!
!     PURPOSE.
!     --------
!
!
!
!**   INTERFACE.
!     ----------
!
!         *CALL* *SEARCH(KARRAY,K,KVAL,KINDEX)*
!             KARRAY  - list
!             K       - number of elements in the list
!             KVAL    - value to be searched for
!             KINDEX  - index of matched value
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
!          M. DRAGOSAVAC    *ECMWF*       15/01/92.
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
      INTEGER(KIND=JPIM) :: K
      INTEGER(KIND=JPIM) :: KINDEX
      INTEGER(KIND=JPIM) :: IHIGH,ILOW,NUMBIS,MID
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
      CHARACTER(LEN=*) :: KARRAY(*)
      CHARACTER(LEN=*) :: KVAL
      LOGICAL :: found
      INTEGER(KIND=JPIM) :: count
!
!     ------------------------------------------------------------------
!*          1.   Binary search.
!                _____________
      IF (LHOOK) CALL DR_HOOK('SEARCH',0,ZHOOK_HANDLE)
 100  CONTINUE
!
      IHIGH = K
      ILOW  = 1
!
      count=0
      found=.false.
      kindex=0
      numbis= int(log(REAL(k,KIND=JPRB))/log(2.0_JPRB)) +1

      ihigh = K+1
      ilow  = 1

      do while(.not.found .and.count .ne. numbis)

            mid = (ihigh + ilow)/2
            if(karray(mid).eq.kval) then
               found=.true.
            elseif(kval .lt.karray(mid)) then
               ihigh= mid
            elseif(kval.gt.karray(mid)) then
               ilow= mid
            end if
            count=count+1
      end do

      if(found) kindex=mid

!
      IF (LHOOK) CALL DR_HOOK('SEARCH',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE SEARCH
