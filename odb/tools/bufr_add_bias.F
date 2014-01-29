      PROGRAM BUFR_ADD_BIAS
!
!**** *BUFR_ADD_BIAS*
!
!
!     PURPOSE.
!     --------
!         Add bias information to the existing synop bufr data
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
!          M. DRAGOSAVAC    *ECMWF*       /17/03/2004.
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
      INTEGER(KIND=JPIM),PARAMETER :: KELEM =40000
      INTEGER(KIND=JPIM),PARAMETER :: KVALS =360000
      INTEGER(KIND=JPIM),PARAMETER :: NSTATIONS=15000
!
      INTEGER(KIND=JPIM) :: I_007004,I_010004,I_010051,I_222000
      INTEGER(KIND=JPIM) :: I,ICODE,IEND,IERR,II,IKBUFL
      INTEGER(KIND=JPIM) :: IL,ILL,ILN,IN,IO,IOBS
      INTEGER(KIND=JPIM) :: IP,IRET,IST,ITL,ITLEN
      INTEGER(KIND=JPIM) :: IOS,IUNIT,IUNIT1,IZ,J,JJ,JZ,K
      INTEGER(KIND=JPIM) :: ITYPE(NSTATIONS)
      INTEGER(KIND=JPIM) :: ISBT(NSTATIONS)
      INTEGER(KIND=JPIM) :: IPC(NSTATIONS)
      INTEGER(KIND=JPIM) :: IOUT(12800)
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KDLEN
      INTEGER(KIND=JPIM) :: KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KK,KKK,KPMISS,KPRUS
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
      INTEGER(KIND=JPIM) :: N,NARG,NBYTES,NCOM,NFILE
      INTEGER(KIND=JPIM) :: NOKEY,NR,NUM_STATIONS
      INTEGER(KIND=JPIM) :: NVIND,NW
      LOGICAL :: OCOMP,OENC,OO,OPRT,OSEC3,OSURF
!
      REAL(KIND=JPRB) :: BIAS(NSTATIONS)
      REAL(KIND=JPRB) :: BIAS_VALUE0,BIAS_VALUE1
      REAL(KIND=JPRB) :: RQV(KELEM)
      REAL(KIND=JPRB) :: RVIND,TRESHOLD
      REAL(KIND=JPRB) :: VALUE(KVALS)
      REAL(KIND=JPRB) :: VALUES(KVALS)
      CHARACTER(LEN=8) :: CLINE
!
      CHARACTER(LEN=256) :: CF(100),COUT,CFIN,CLIST
      CHARACTER(LEN=64)  :: CNAMES(KELEM)
      CHARACTER(LEN=24)  :: CUNITS(KELEM)
      CHARACTER(LEN=80)  :: CVALS(KVALS)
      CHARACTER(LEN=80)  :: YENC
      CHARACTER(LEN=256) :: CARG(10)
      CHARACTER(LEN=8)   :: CIDENT, CTEMP
      INTEGER(KIND=JPIM) :: DATE
      CHARACTER(LEN=8)   :: CID(NSTATIONS)
!
      EXTERNAL GETARG
!
!     ------------------------------------------------------------------
!*          1. INITIALIZE CONSTANTS AND VARIABLES.
!              -----------------------------------
      IF (LHOOK) CALL DR_HOOK('BUFR_ADD_BIAS',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!     MISSING VALUE INDICATOR
!
      ITLEN=6400
      ITL=0
      JZ=0
      NW=0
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
         PRINT*,'USAGE -- bufr_add_bias -i infile -o outfile -l list'
         STOP
      END IF
      NFILE=NARG
!
      DO 104 J=1,NARG
      CALL GETARG(J,CARG(J))
 104  CONTINUE

      II=0
      IO=0
      IN=0
      IL=0
      DO 105 J=1,NARG
      IF(CARG(J).EQ.'-i') THEN
         IN=J
      ELSEIF(CARG(J).EQ.'-o') THEN
         IO=J
      ELSEIF(CARG(J).EQ.'-l') THEN
         IL=J
      END IF
 105  CONTINUE
      IF(IO.EQ.0.OR.IN.EQ.0) THEN
         PRINT*,'USAGE -- bufr_add_bias -i infile -o outfile -l list'
         STOP
      END IF
!
      COUT=CARG(IO+1)
      CFIN=CARG(IN+1)
      CLIST=CARG(IL+1)
!
      JJ=INDEX(COUT,' ')
!
      CALL PBOPEN(IUNIT1,COUT(1:JJ),'W',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED ON BUFR.DAT'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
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
      IF(IL.NE.0) THEN
         ILL=INDEX(CLIST,' ')
!
         OPEN(UNIT=37,FILE=CLIST(1:ILL-1),IOSTAT=IOS,                   &
     &        STATUS='OLD',FORM='FORMATTED')
!
         READ(37,'(A)') CLINE
         READ(37,'(10x,I10.10)') DATE
         READ(37,'(16x,I12.12)') NUM_STATIONS
         READ(37,'(19x,F8.2)')   TRESHOLD
         READ(37,'(A)') CLINE
         READ(37,'(A)') CLINE
!
         if(NUM_STATIONS.GT.NSTATIONS) THEN
            print*,'Error: too many stations in the list.'
            call exit(2)
         end if
         DO I=1,NUM_STATIONS
         READ(37,'(A8,I4,I5,I3,F11.2)') CID(I), ITYPE(I),ISBT(I),       &
     &                                  IPC(I),BIAS(I)
!        write(*,*) CID(I), ITYPE(I),ISBT(I),IPC(I),BIAS(I)
         END DO

      END IF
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
         GO TO 300
      END IF
!
      OSURF=.false.
      IF(ksec1(6).ne.0.and.ksec1(6).ne.1) then
         CALL PBWRITE(IUNIT1,KBUFF,IKBUFL,IERR)
         go to 300
      else
         if(ksec1(7).eq.  1) OSURF=.true.
         if(ksec1(7).eq.  3) OSURF=.true.
         if(ksec1(7).eq.  9) OSURF=.true.
         if(ksec1(7).eq. 11) OSURF=.true.
         if(ksec1(7).eq. 13) OSURF=.true.
         if(ksec1(7).eq. 19) OSURF=.true.
         if(ksec1(7).eq. 21) OSURF=.true.
         if(ksec1(7).eq.140) OSURF=.true.
      end if
!
      if(.not.OSURF) then
         CALL PBWRITE(IUNIT1,KBUFF,IKBUFL,IERR)
         go to 300
      end if
!
      IF(KSUP(6).GT.1) THEN
         KEL=JWORK/KSUP(6)
      ELSE
         KEL=KELEM
      END IF
!
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,    &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
!
      IF(IERR.NE.0) THEN
         IF(IERR.EQ.45) GO TO 300
         CALL EXIT(2)
      END IF
      IOBS=IOBS+KSEC3(3)
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL EXIT(2)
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
      IF(KERR.NE.0) CALL EXIT(2)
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
!     IF(IEND.GT.KSEC3(3)) IEND=KSEC3(3)
!
!     DO 461 IK=IST,IEND
!
!     CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES,
!    1           KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU,IERR)
!
!     CALL BUPRTBOX(KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU)
!
!461  CONTINUE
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
      IF(KERR.NE.0) CALL EXIT(2)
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
!     |Modification to sections 3
!     --------------------------------
!
      i_222000=0
      do i=1,ksup(5)
        if(ktdexp(i) .eq. 222000) i_222000=i
      end do
      ip=ktdlen
!
      ip=ip+1
      ktdlst(ip)=225000
      ip=ip+1
      ktdlst(ip)=236000
      ip=ip+1
      ktdlst(ip)=101000+i_222000-1
      ip=ip+1
      ktdlst(ip)=031031
      ip=ip+1
      ktdlst(ip)=001031
      ip=ip+1
      ktdlst(ip)=001032
      ip=ip+1
      ktdlst(ip)=008024
      ip=ip+1
      if(ksec1(7).eq.140) then
         ktdlst(ip)=101001
      else
         ktdlst(ip)=101002
      end if
      ip=ip+1
      ktdlst(ip)=225255
!
      ktdlen=ip
!
!     Add a new bit map and bias
!
      ip=ksup(5)

      ip=ip+1
      values(ip)=0.0_JPRB
      ip=ip+1
      values(ip)=0.0_JPRB
!
      i_010004=0
      i_010051=0
      i_007004=0
      do i=1,i_222000-1
        if(ktdexp(i) .eq. 010004) i_010004=i
        if(ktdexp(i) .eq. 010051) i_010051=i
        if(ktdexp(i) .eq. 007004) i_007004=i
      end do
!
      do iz=1,i_222000-1
       ip=ip+1
       values(ip)=1.0_JPRB
       if(iz.eq.i_010004) values(ip)=0.0_JPRB
       if(iz.eq.i_010051) values(ip)=0.0_JPRB
       if(iz.eq.i_007004) values(ip)=0.0_JPRB
      end do

      ip=ip+1
      values(ip)=98.0_JPRB
      ip=ip+1
      values(ip)=10.0_JPRB
      ip=ip+1
      values(ip)=40.0_JPRB      ! bias
      ip=ip+1
      if(IL.eq.0) then
         values(ip)=rvind
         if(ksec1(7).ne.140) then
           ip=ip+1
           values(ip)=rvind
         end if
      else
!        create identifier
         if(ksec1(7).eq.1.or.ksec1(7).eq.3) then
            cident=' '
            if(values(1).eq.rvind.or.values(2).eq.rvind) then
               print*,values(1),' ',values(2)
               cident=' '
            else
            write(cident,'(i2.2,i3.3)',iostat=ios) nint(values(1)),     &
     &      nint(values(2))
            if(ios.ne.0) then
               print*,'internal write error=',ios
               call exit(2)
            end if
            end if
         elseif(ksec1(7).eq.9.or.ksec1(7).eq.11.or.                     &
     &       ksec1(7).eq.13.or.ksec1(7).eq.19) then
             cident=cvals(1)
         elseif(ksec1(7).eq.21) then
             cident=' '
             write(cident,'(i5.5)',iostat=ios) nint(values(1))
            if(ios.ne.0) then
               print*,'internal write error=',ios
               call exit(2)
            end if
         elseif(ksec1(7).eq.140) then
             cident=' '
             cident=cvals(1)
         else
             cident=' '
         end if
         ctemp=adjustr(cident)
         call get_bias(ctemp,ksec1,NUM_STATIONS,cid,itype,              &
     &        isbt,ipc,bias,bias_value0,bias_value1,ierr)
         values(ip)=bias_value1
         if(ksec1(7).ne.140) then
            ip=ip+1
            values(ip)=bias_value0
         end if
      end if

      kel =ip
!
!*          6.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
 620  CONTINUE
!
      KSEC3(4)=128
      IF(KSEC3(3).GT.1) KSEC3(4)=192
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                       &
     &             KTDLEN,KTDLST,KDLEN,KDATA,KEL,                       &
     &             KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
!
      IF(KERR.GT.0) THEN
         PRINT*,'ERROR DURING ENCODING.'
         CALL EXIT(2)
      END IF

      NW=NW+1
!
!           6.3 WRITE PACKED BUFR MESSAGE INTO FILE.
!               ------------------------------------
 630  CONTINUE
!
      IKBUFL=KBUFL*4
      CALL PBWRITE(IUNIT1,KBUFR,IKBUFL,IERR)
      IF(IERR.LT.0) THEN
         PRINT*,'ERROR WRITING INTO TARGET FILE.'
         CALL EXIT(2)
      END IF
!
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
      IF (LHOOK) CALL DR_HOOK('BUFR_ADD_BIAS',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFR_ADD_BIAS
!
!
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
      INTEGER(KIND=JPIM) :: KSUP(*)
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: KSEC3(*)
      INTEGER(KIND=JPIM) :: KEY(*)
      INTEGER(KIND=JPIM) :: KERR
      INTEGER(KIND=JPIM) :: I,J,INCH,IP,IPAID,IPARN,IPBLOK,IPBUOY
      INTEGER(KIND=JPIM) :: IPDAY,IPHOUR,IPLAT,IPMINUTE,IPMONTH,IPSECOND
      INTEGER(KIND=JPIM) :: IPSHIP,IPSID,IPLON,IPSTAT,IPYEAR
      REAL(KIND=JPRB) :: VALUES(*)
      REAL(KIND=JPRB) :: EPS,RMAXLAT,RMAXLON,RMINLAT,RMINLON,RVIND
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
      DO 101 I=1,26
      IF(KTDEXP(I).EQ.001006) IPAID=I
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
      CHARACTER(LEN=*) :: CHARPAR
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      CHARACTER(LEN=1) :: YZERO
!RJ: fishy...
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
      SUBROUTINE  GET_BIAS(CIDENT,KSEC1,K_STATIONS,CID,KTYPE,KSBT,      &
     &          KPC,BIAS,BIAS_VALUE0,BIAS_VALUE1,KERR)
!**** *GET_BIAS*
!
!
!     PURPOSE.
!     --------
!
!          Get bias value for particular station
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
!          M. DRAGOSAVAC    *ECMWF*       06/11/2004.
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
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: K_STATIONS
      INTEGER(KIND=JPIM) :: KTYPE(*)
      INTEGER(KIND=JPIM) :: KSBT(*)
      INTEGER(KIND=JPIM) :: KERR
      INTEGER(KIND=JPIM) :: KPC(*)
      INTEGER(KIND=JPIM) :: I
      REAL(KIND=JPRB) :: BIAS(*)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!     -------------------------------------------------------------

      CHARACTER(LEN=8) :: CIDENT
      CHARACTER(LEN=*) :: CID(*)
      REAL(KIND=JPRB) :: BIAS_VALUE0
      REAL(KIND=JPRB) :: BIAS_VALUE1

      IF (LHOOK) CALL DR_HOOK('GET_BIAS',0,ZHOOK_HANDLE)
      KERR=0
      BIAS_VALUE0=1.7E38_JPRB
      BIAS_VALUE1=1.7E38_JPRB
!
      IF (K_STATIONS.EQ.0) THEN
         IF (LHOOK) CALL DR_HOOK('GET_BIAS',1,ZHOOK_HANDLE)
         RETURN
      ENDIF

      DO I=1,K_STATIONS
        if(CIDENT.eq.CID(I)) THEN
           IF(KSEC1(6).EQ.KTYPE(I).AND.KSEC1(7).EQ.KSBT(I).AND.         &
     &        KPC(i).EQ.0) THEN
              BIAS_VALUE0=BIAS(I)
           ELSEIF(KSEC1(6).EQ.KTYPE(I).AND.KSEC1(7).EQ.KSBT(I).AND.     &
     &        KPC(I).EQ.1) THEN
              BIAS_VALUE1=BIAS(I)
           END IF
        END IF
      END DO
      IF (LHOOK) CALL DR_HOOK('GET_BIAS',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE  GET_BIAS
