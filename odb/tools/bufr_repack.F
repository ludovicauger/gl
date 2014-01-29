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
#include "bpar.h"
!
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=JELEM
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=JWORK
      INTEGER(KIND=JPIM) ::  I,IC,ICODE,IDAY,IEND,IERR,IHOUR
      INTEGER(KIND=JPIM) :: II,IK,IJ,IJJ
      INTEGER(KIND=JPIM) :: IKBUFL,ILN,IMIN,IMONTH,IN
      INTEGER(KIND=JPIM) :: IO,IOBS,IRET,IS,IST
      INTEGER(KIND=JPIM) :: ISUBST,ITL,ITLEN,IUNIT,IUNIT1,IYEAR
      INTEGER(KIND=JPIM) :: IOUT(12800)
      INTEGER(KIND=JPIM) :: J,JJ,JZ
      INTEGER(KIND=JPIM) :: K,KAPP,KBOXR,KBOX
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KK,KKK,KLEN,KPMIS,KPRUS
      INTEGER(KIND=JPIM) :: KREQ(2)
      INTEGER(KIND=JPIM) :: KDLEN
      INTEGER(KIND=JPIM) :: KPMISS
      INTEGER(KIND=JPIM) :: KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KRQL
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(JELEM)
      INTEGER(KIND=JPIM) :: KTDLEN
      INTEGER(KIND=JPIM) :: KTDLST(JELEM)
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      INTEGER(KIND=JPIM) :: N,NARG,NBYTES,NCOM,NFILE,NOKEY,NR,NVIND,NW
      CHARACTER(LEN=8) :: CSHIP,CBOXN,CBOXU
      LOGICAL :: OCOMP,OO,OENC,OPRT,OSEC3
      REAL(KIND=JPRB) :: RQV(KELEM)
      REAL(KIND=JPRB) :: RVIND
      REAL(KIND=JPRB) :: VALS
      REAL(KIND=JPRB) :: VALUE(KVALS)
      REAL(KIND=JPRB) :: VALUES(KVALS)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
!     1          JSEC4=   2,JELEM=80000,JSUBS=400,JCVAL=150 ,JBUFL=64000,
!     2          JBPW =  32,JTAB =1000,JCTAB=120,JCTST=1800,JCTEXT=1200,
!     3          JWORK=360000,JKEY=46,JBYTE=80000)
!C
!      PARAMETER (KELEM=40000)
!      PARAMETER (KVALS=360000)
!RJ #include "bpar.h"
!
      CHARACTER(LEN=256) :: CF(100)
      CHARACTER(LEN=256) :: COUT
      CHARACTER(LEN=256) :: CFIN
      CHARACTER(LEN=64)  :: CNAMES(KELEM)
      CHARACTER(LEN=24)  :: CUNITS(KELEM)
      CHARACTER(LEN=80)  :: CVALS(KVALS)
      CHARACTER(LEN=80)  :: YENC
      CHARACTER(LEN=256) :: CARG(10)
      INTEGER(KIND=JPIM) :: iskip(0:255)
      INTEGER(KIND=JPIM) :: isubtype
!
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
         WRITE(0,*)'USAGE -- bufr_repack -i infile -o outfile'
         CALL MY_EXIT2(1,'USAGE -- bufr_repack -i infile -o outfile')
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
         WRITE(0,*)'USAGE -- bufr_repack -i infile -o outfile'
         CALL MY_EXIT2(1,'USAGE -- bufr_repack -i infile -o outfile')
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
      IF(IRET.EQ.-1) CALL MY_EXIT2(-1,                                  &
     &     'OPEN/WRITE FAILED ON '//COUT(1:JJ))
      IF(IRET.EQ.-2) CALL MY_EXIT2(-2,'INVALID FILE NAME '//COUT(1:JJ))
      IF(IRET.EQ.-3) CALL MY_EXIT2(-3,                                  &
     &     'INVALID OPEN MODE SPECIFIED FOR FILE '//COUT(1:JJ))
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
      IF(IRET.EQ.-1) CALL MY_EXIT2(-1,                                  &
     &     'OPEN/READ FAILED ON '//CFIN(1:ILN))
      IF(IRET.EQ.-2) CALL MY_EXIT2(-2,'INVALID FILE NAME '//CFIN(1:ILN))
      IF(IRET.EQ.-3) CALL MY_EXIT2(-3,                                  &
     &     'INVALID OPEN MODE SPECIFIED FOR FILE '//CFIN(1:ILN))
!
!     -----------------------------------------------------------------
!*          2. SET REQUEST FOR EXPANSION.
!              --------------------------
 200  CONTINUE
!
      OO=.FALSE.
      OPRT=.FALSE.
      OENC=.TRUE.
      NCOM=1
      OCOMP=.FALSE.
      NR=0
      OSEC3=.FALSE.
      iskip(:) = 0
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
      CALL PBBUFR(IUNIT,KBUFF,JBUFL,KBUFL,IRET)
      IF(IRET.EQ.-1) THEN
          GO TO 900
      END IF
      IF(IRET.EQ.-2) CALL MY_EXIT2(-2,'FILE HANDLING PROBLEM')
      IF(IRET.EQ.-3) CALL MY_EXIT2(-3,'ARRAY TOO SMALL FOR PRODUCT')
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
         WRITE(0,*)'ERROR IN BUS012: ',KERR
         WRITE(0,*)' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
         KERR=0
         GO TO 300
      END IF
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
         IF(IERR.EQ.23) THEN
           isubtype = ksec1(7)
           if (isubtype >=0 .and. isubtype <= 255) then
              if (iskip(isubtype) == 0) then
                 WRITE(0,'(1x,a,i10)')                                  &
     &                '*** Skipping subtypes ',isubtype
              endif
              iskip(isubtype) = iskip(isubtype) + 1
           endif
           GO TO 300
         ENDIF
         CALL BUERR(IERR)
         CALL MY_EXIT2(IERR,'FROM BUFREX')
      END IF
      IOBS=IOBS+KSEC3(3)
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) THEN
        CALL BUERR(IERR)
        CALL MY_EXIT2(KERR,'BUSEL AFTER BUFREX')
      ENDIF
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
      IF(KERR.NE.0) THEN
        CALL BUERR(IERR)
        CALL MY_EXIT2(KERR,'BUSEL AT GET DATA DESCRIPTORS')
      ENDIF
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
      WRITE(0,'(A,$)') ' STARTING SUBSET TO BE PRINTED : '
      READ(*,'(BN,I4)')   IST
      WRITE(0,'(A,$)') ' ENDING SUBSET TO BE PRINTED : '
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
      kk=0
      do i=1,ksup(5)
        if(ktdexp(i).eq.004001) then
           if(kk.eq.0) kk=i
        end if
      end do
!
      isubst=0
      do 2222 j=1,ksup(6)
        if(values(kk+(j-1)*kel).eq.0) then
           ksec3(3)=ksec3(3)-1
           go to 2222
        end if
        isubst=isubst+1
        ijj=(j-1)*kel
        is=(isubst-1)*kel
      do i=1,ksup(5)
      value(i+is)=values(i+ijj)
      end do
 2222 continue

      ksup(6)=ksec3(3)
      do i=1,ksec3(3)
      do j=1,ksup(5)
      ij=j+(i-1)*kel
      values(ij)=value(ij)
      end do
      end do
!
!     ERS1 DATA ORIGINATING CENTRE IS 97
!
      KSEC1(3)=98
!
!     HIGH RESOLUTION TOVS 120 KM GOT WRONG SUBTYPE
!     AND RDB TYPE
!
      IF(KSEC1(2).EQ.0.AND.KSEC1(6).EQ.3.AND.KSEC1(7).EQ.0) THEN
         KSEC1(3)=98
         KSEC1(7)=51
         KSEC1(6)=3
         KEY(2)=2
         KEY(3)=51
      END IF
!
!     SOME SHIP CALL SIGNS HAVE ZERO APPEND
!
      IF(KSEC1(7).GE.11.AND.KSEC1(7).LE.14.OR.KSEC1(7).EQ.19.OR.        &
     &   KSEC1(7).EQ.92.OR.KSEC1(7).EQ.102) THEN
         IF(CVALS(1)(9:9).EQ.'0') THEN
            CSHIP=' '
            CALL CUTZERO(CVALS(1),1)
            DO 505 IC=1,9
            CSHIP(IC:IC)=CHAR(KEY(IC+15))
 505        CONTINUE
            CALL CUTZERO(CSHIP,1)
            DO 506 IC=1,9
            KEY(IC+15)=ICHAR(CSHIP(IC:IC))
 506        CONTINUE
         END IF
      END IF
!
!
!     FOR SOME OCEANOGRAPHIC DATA DATE IN THE SECTION 1 IS BAD
!
      IF(KSEC1(7).EQ.131) THEN
         IYEAR=NINT(VALUES(5))-1900
         IMONTH=NINT(VALUES(6))
         IDAY=NINT(VALUES(7))
         IHOUR=NINT(VALUES(8))
         IMIN=NINT(VALUES(9))
         IF(KSEC1(9).NE.IYEAR) THEN
            KSEC1(9)=IYEAR
            KSEC1(10)=IMONTH
            KSEC1(11)=IDAY
            KSEC1(12)=IHOUR
            KSEC1(13)=IMIN
         END IF
      END IF
      IF(KSEC1(7).GE.132.AND.KSEC1(7).LE.133) THEN
         IYEAR=NINT(VALUES(2))-1900
         IMONTH=NINT(VALUES(3))
         IDAY=NINT(VALUES(4))
         IHOUR=NINT(VALUES(5))
         IMIN=NINT(VALUES(6))
         IF(KSEC1(9).NE.IYEAR) THEN
            KSEC1(9)=IYEAR
            KSEC1(10)=IMONTH
            KSEC1(11)=IDAY
            KSEC1(12)=IHOUR
            KSEC1(13)=IMIN
         END IF
         IF(KSEC1(7).GE.132.AND.KSEC1(7).LE.133) THEN
             IF(CVALS(1)(9:9).EQ.'0') THEN
                CSHIP=' '
                CALL CUTZERO(CVALS(1),1)
                DO 507 IC=1,9
                CSHIP(IC:IC)=CHAR(KEY(IC+15))
 507            CONTINUE
                CALL CUTZERO(CSHIP,1)
                DO 508 IC=1,9
                KEY(IC+15)=ICHAR(CSHIP(IC:IC))
 508            CONTINUE
             END IF
         END IF
      END IF
!     -----------------------------------------------------------------------
!
!*          6.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
 620  CONTINUE
!
      IF(KSEC1(5).NE.0) THEN
         CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
         IF(KERR.NE.0) THEN
            WRITE(0,*)'BUUKEY: ERROR ',KERR
            CALL MY_EXIT(2)
         END IF
      END IF
!
      IF(KSEC1(6).eq.3.and.KSEC1(7).eq.130) then
         key(2)=2
         key(3)=130
      end if
!
      IF(KSUP(6).EQ.0) THEN
         WRITE(0,*)'ZERO SUBSETS'
         CALL MY_EXIT(2)
      END IF
!
!     GET INFORMATION FOR RDB KEY
!
      CALL BUCREKEY(KEL,KTDEXP,KSUP,KSEC1,KSEC3,KEY,                    &
     &              VALUES,CVALS,KERR)
      IF(KERR.NE.0) THEN
         WRITE(0,*)'ERROR IN BUCREKEY.'
         go to 300
      END IF
!
!
!     PACK NEW RDB KEY
!
      ksec1(5)=128
      ksec2(1)=52
!
      CALL BUPKEY(KEY,KSEC1,KSEC2,KERR)
      IF(KERR.NE.0) CALL MY_EXIT(2)
!
      KSEC3(4)=128
      IF(KSEC3(3).GT.1) KSEC3(4)=192
      IF(KSEC3(4).EQ.0) KSEC3(4)=192
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,                       &
     &             KTDLEN,KTDLST,KDLEN,KDATA,KEL,                       &!KSUP(5),
     &             KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
!
      IF(KERR.GT.0) THEN
         WRITE(0,*)'ERROR DURING ENCODING.'
         CALL MY_EXIT(2)
      END IF
!
!           6.3 WRITE PACKED BUFR MESSAGE INTO FILE.
!               ------------------------------------
 630  CONTINUE
!
      IKBUFL=KBUFL*4
      CALL PBWRITE(IUNIT1,KBUFR,IKBUFL,IERR)
      IF(IERR.LT.0) THEN
         WRITE(0,*)'ERROR WRITING INTO TARGET FILE.'
         CALL MY_EXIT(2)
      END IF
!
      NW=NW+1
!
      GO TO 300
!     -----------------------------------------------------------------
!
 810  CONTINUE
!
      WRITE(0,'(1H ,A)') 'OPEN ERROR ON INPUT FILE'
      GO TO 900
!
 800  CONTINUE
!
      IF(IRET.EQ.-1) THEN
         WRITE(0,*)'NUMBER OF RECORDS PROCESSED ',N
         WRITE(0,*)'NUMBER OF RECORDS CONVERTED ',NW
!
      ELSE
         WRITE(0,*)' BUFR : ERROR= ',IERR
      END IF
!
 900  CONTINUE
!
      WRITE(0,*)'NUMBER OF RECORDS PROCESSED ',N
      WRITE(0,*)'NUMBER OF RECORDS CONVERTED ',NW
!
      CALL PBCLOSE(IUNIT,IRET)
 101  CONTINUE
!
      CALL PBCLOSE(IUNIT1,IRET)
!
      do jj=0,255
         if (iskip(jj) > 0) then
            WRITE(0,'(1x,a,i10,a,i10)')                                 &
     &           '*** Skipped subtypes ',jj,                            &
     &           ' : total =',iskip(jj)
         endif
      enddo
      IF (LHOOK) CALL DR_HOOK('BUFRREPACK',1,ZHOOK_HANDLE)
      ENDPROGRAM BUFRREPACK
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
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: KSEC3(*)
      INTEGER(KIND=JPIM) :: KSUP(*)
      INTEGER(KIND=JPIM) :: KEY(*)
      INTEGER(KIND=JPIM) :: KERR
      INTEGER(KIND=JPIM) :: I,IP,IPAID,IPARN,IPBLOK,IPBUOY
      INTEGER(KIND=JPIM) :: IPDAY,IPHOUR,IPLAT,IPLON
      INTEGER(KIND=JPIM) :: IPMINUTE,IPMONTH,IPSECOND
      INTEGER(KIND=JPIM) :: IPSHIP,IPSID,IPSTAT,IPYEAR,INCH,J
      REAL(KIND=JPRB) :: VALUES(*)
      REAL(KIND=JPRB) :: EPS,RVIND,RMAXLON,RMAXLAT,RMINLON,RMINLAT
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
      DO 101 I=1,26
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
          WRITE(0,*)'FOUND VALUES(IPLON)=',VALUES(IPLON)
          WRITE(0,*)'FOUND VALUES(IPLAT)=',VALUES(IPLAT)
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
