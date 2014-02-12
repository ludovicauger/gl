      PROGRAM GETBUFR
!
!**** *GETBUFR*
!
!
!     PURPOSE.
!     --------
!         FILTER BUFR MESSAGES FROM INPUT FILE
!         ACCORDING TO REQUEST.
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
!          THE INPUT FILE IS READ ONE MESSAGE AT A TIME.
!          BUFR MESSAGE IS EXPANDED AND CHECKED AGAINST
!          REQUEST. IF BUFR MESSAGE IS NEEDED IT IS WRITTEN
!          INTO THE OUTPUT FILE. IF THERE IS MORE THAN ONE
!          SUBSET IN THE BUFR MESSAGE, ONLY REQUESTED ARE REPACKED
!          AND WRITTEN INTO THE OUTPUT FILE.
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
!          M. DRAGOSAVAC    *ECMWF*       06/12/93.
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
!Disable because iargc() issue       IMPLICIT NONE
!
#include "bpar.h"
!
      INTEGER(KIND=JPIM),PARAMETER :: KELEM=JELEM
      INTEGER(KIND=JPIM),PARAMETER :: KVALS=JWORK
      INTEGER(KIND=JPIM) :: ITR,IDATES,ITIMES,IAR,IBL,IBLOCK,ITP,ITYPES
      INTEGER(KIND=JPIM) :: I,ICIN,ICREM,ICRQ,IERR
      INTEGER(KIND=JPIM) :: IFILTER,ILNGTH,IMULTI,ISING
      INTEGER(KIND=JPIM) :: IOS,IOUT,IREAD,IREM,IRET
      INTEGER(KIND=JPIM) :: ITOTAL,IUN,IUNIT,IUNIT2
      INTEGER(KIND=JPIM) :: J,JBYTE,JLEN,K,KK,KEL,KERR
      INTEGER(KIND=JPIM) :: KEY(JKEY)
      INTEGER(KIND=JPIM) :: KEY1(JKEY)
      INTEGER(KIND=JPIM) :: KEY2(JKEY)
      INTEGER(KIND=JPIM) :: KBUFL
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KDATA(200)
      INTEGER(KIND=JPIM) :: KDLEN
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(KELEM)
      INTEGER(KIND=JPIM) :: KTDLEN
      INTEGER(KIND=JPIM) :: KTDLST(KELEM)
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0)
      INTEGER(KIND=JPIM) :: KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2)
      INTEGER(KIND=JPIM) :: KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)
      INTEGER(KIND=JPIM) :: KSEC11(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC12(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC31(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC32(JSEC3)
      INTEGER(KIND=JPIM) :: N,NARG,NBYTES
      LOGICAL :: OCREMFILE,OREQ
      REAL(KIND=JPRB) :: RVIND
      REAL(KIND=JPRB) :: VALUES(KVALS)
      REAL(KIND=JPRB) :: VALUES1(KVALS)
      REAL(KIND=JPRB) :: VALUES2(KVALS)
!
      INTEGER(KIND=JPIM) :: ISBT,ISBTYPES,IRDBT,IRDBTS
      INTEGER(KIND=JPIM) :: IMDBT,IMDBTS,IQC,IQCS,IDN
      INTEGER(KIND=JPIM) :: IMT,IMETHOD,ISE,ISENSOR,IPR,IPRODUCT
      REAL(KIND=JPRB) :: FLATS
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
!     1          JSEC4=   2,JBUFL=64000,JBPW =  32,JKEY=46, JELEM=80000,
!     2          JWORK=360000)
!C
!      PARAMETER (KELEM=80000)
!      PARAMETER (KVALS=360000)
!RJ #include "bpar.h"
!
!
      COMMON /COMRQB/ CTIME,CAREA,CBLOCK,CIDN,CTYPE,CSBTYPE,CRDBT,      &
     &                CMDBT,CQC,CIDENTS(99),CMETHOD,CSENSOR,CPRODUCT
!
      COMMON /COMIRQC/ ITR,IDATES(2),ITIMES(2),IAR,FLATS(4),            &
     &                 IBL,IBLOCK(9999),ITP,ITYPES(9999),               &
     &                 ISBT,ISBTYPES(9999),IRDBT,IRDBTS(9999),          &
     &                 IMDBT,IMDBTS(9999),IQC,IQCS(9999),IDN,           &
     &                 IMT,IMETHOD(9999),ISE,ISENSOR(9999),             &
     &                 IPR,IPRODUCT(9999)
!
      CHARACTER(LEN=64) :: CNAMES(KELEM)
      CHARACTER(LEN=24) :: CUNITS(KELEM)
      CHARACTER(LEN=80) :: CVALS(KVALS)
      CHARACTER(LEN=9)  :: CIDENTS
      CHARACTER(LEN=16000) :: CRECORD
      CHARACTER(LEN=256) :: CARG(8)
!
      CHARACTER(LEN=255) :: CRQFILE,CINFILE,COUTFILE,CREMFILE
      CHARACTER(LEN=4)   :: CTIME,CAREA,CBLOCK,CIDN,CTYPE,CSBTYPE
      CHARACTER(LEN=4)   :: CRDBT,CMDBT,CQC,CKIND
      CHARACTER(LEN=4)   :: CMETHOD,CSENSOR,CPRODUCT
!
      EXTERNAL :: GETARG
!
!
!     ------------------------------------------------------------------
!*          1. GET FILE NAMES.
!              ---------------
      IF (LHOOK) CALL DR_HOOK('GETBUFR',0,ZHOOK_HANDLE)
 100  CONTINUE
!
      IREAD=0
      ISING=0
      IMULTI=0
      IFILTER=0
      ITOTAL=0
      irem=0
!
      NBYTES=JBPW/8
      RVIND=1.7E38_JPRB
      JBYTE=JBUFL*NBYTES
      ITR=0
      IAR=0
      IBL=0
      ITP=0
      ISBT=0
      IRDBT=0
      IMDBT=0
      IQC=0
      IDN=0
      IPR=0
!
      CRQFILE=' '
      CINFILE=' '
      COUTFILE=' '
      CREMFILE=' '
      ocremfile=.false.
!
!              GET ARGUMENTS
!
!              1)  REQUEST FILE NAME
!              2)  INPUT FILE NAME
!              3)  OUTPUT FILE NAME
!
      NARG=IARGC()
      IF(NARG.lt.6) THEN
         PRINT*,'USAGE -- bufr_filter -r request -i infile -o outfile'
         PRINT*,'                     -t remfile'
         STOP
      END IF
      DO 101 J=1,NARG
      CARG(J)=' '
      CALL GETARG(J,CARG(J))
 101  CONTINUE
!
      DO 102 J=1,NARG,2
      IF(CARG(J).EQ.'-i') THEN
         CINFILE=CARG(J+1)
         icin=index(CINFILE,' ')
         icin=icin-1
      ELSEIF(CARG(J).EQ.'-o') THEN
         COUTFILE=CARG(J+1)
         iout=index(COUTFILE,' ')
         iout=iout-1
      ELSEIF(CARG(J).EQ.'-r') THEN
         CRQFILE=CARG(J+1)
         icrq=index(CRQFILE,' ')
         icrq=icrq-1
      ELSEIF(CARG(J).EQ.'-t') THEN
         CREMFILE=CARG(J+1)
         icrem=index(CREMFILE,' ')
         icrem=icrem-1
         ocremfile=.true.
      ELSE
          PRINT*,'USAGE -- bufr_filter -r request -i infile -o outfile'
          PRINT*,'                     -t remfile'
          STOP
      END IF
 102  CONTINUE
!
!
!*          1.1 OPEN IN REQUEST
!               ---------------
 110  CONTINUE
!
      OPEN(47,FILE=CRQFILE(1:icrq),IOSTAT=IOS,ERR=111,                  &
     &        STATUS='OLD')
!
      CALL PBOPEN(IUN,COUTFILE(1:iout),'W',IRET)
      IF(IRET.NE.0) THEN
         PRINT*,'OPEN ERROR ',IOS,' ON FILE ',COUTFILE
         CALL EXIT(2)
      END IF
!
      GO TO 120
!
 111  CONTINUE
!
      PRINT*,'OPEN ERROR ',IOS,' ON FILE ',CRQFILE
      CALL EXIT(2)
!
!
!*          1.2 READ IN REQUEST
!               ---------------
 120  CONTINUE
!
!               TIME RANGE
!
      READ(47,'(A)',IOSTAT=IOS,ERR=121,END=130) CRECORD
      CKIND=CRECORD(1:4)
!
      IF(CKIND.EQ.'TIME') THEN
         READ(CRECORD,'(A4,1X,I4,2(1X,I8,I6))',                         &
     &         IOSTAT=IOS,ERR=121)                                      &
     &   CTIME,ITR,(IDATES(I),ITIMES(I),I=1,ITR)
         PRINT*,CTIME,ITR,(IDATES(I),ITIMES(I),I=1,ITR)
         GO TO 120
      END IF
!
!               AREA
!
      IF(CKIND.EQ.'AREA') THEN
        READ(CRECORD,'(A4,1X,I4,4(3X,F12.0))',                          &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CAREA,IAR,(FLATS(I),I=1,IAR)
        PRINT*,CAREA,IAR,(FLATS(I),I=1,IAR)
        GO TO 120
      END IF
!
!               BLOCK
!
      IF(CKIND.EQ.'BLOK') THEN
        READ(CRECORD,'(A4,1X,I4,30(13X,I2))',                           &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CBLOCK,IBL,(IBLOCK(I),I=1,IBL)
        PRINT*,CBLOCK,IBL,(IBLOCK(I),I=1,IBL)
        GO TO 120
      END IF
!
!
!               METHOD
!
      IF(CKIND.EQ.'METH') THEN
        READ(CRECORD,'(A4,1X,I4,30(13X,I2))',                           &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CMETHOD,IMT,(IMETHOD(I),I=1,IMT)
        PRINT*,CMETHOD,IMT,(IMETHOD(I),I=1,IMT)
        GO TO 120
      END IF
!
!               SENSOR

      IF(CKIND.EQ.'SENS') THEN
        READ(CRECORD,'(A4,1X,I4,30(13X,I2))',                           &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CSENSOR,ISE,(ISENSOR(I),I=1,ISE)
!        READ(CRECORD,*) (ISENSOR(I),I=1,ISE)
        PRINT*,CSENSOR,ISE,(ISENSOR(I),I=1,ISE)
        GO TO 120
      END IF

!
!               PRODUCT TYPE
!
      IF(CKIND.EQ.'PRTP') THEN
        READ(CRECORD,'(A4,1X,I4,30(13X,I2))',                           &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CPRODUCT,IPR,(IPRODUCT(I),I=1,IPR)
!        READ(CRECORD,*) (IPRODUCT(I),I=1,IPR)
        PRINT*,CPRODUCT,IPR,(IPRODUCT(I),I=1,IPR)
        GO TO 120
      END IF

!
!               IDENT
!
      IF(CKIND.EQ.'IDEN') THEN
        READ(CRECORD,'(A4,1X,I4,30(1X,A9,5X))',                         &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CIDN,IDN,(CIDENTS(I),I=1,IDN)
        PRINT*,CIDN,IDN,(CIDENTS(I),I=1,IDN)
        GO TO 120
      END IF
!
!               TYPES
!
      IF(CKIND.EQ.'TYPE') THEN
        READ(CRECORD,'(A4,1X,I4,30(12X,I3))',                           &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CTYPE,ITP,(ITYPES(I),I=1,ITP)
        PRINT*,CTYPE,ITP,(ITYPES(I),I=1,ITP)
        GO TO 120
      END IF
!
!               SUBTYPES
!
      IF(CKIND.EQ.'STYP') THEN
        READ(CRECORD,'(A4,1X,I4,30(12X,I3))',                           &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CSBTYPE,ISBT,(ISBTYPES(I),I=1,ISBT)
        write(*,'(A4,1X,I4,30(12X,I3))') CSBTYPE,ISBT,                  &
     &                          (ISBTYPES(I),I=1,ISBT)
        GO TO 120
      END IF
!
!               RDB TIME
!
      IF(CKIND.EQ.'RDBT') THEN
        READ(CRECORD,'(A4,1X,I4,30(7X,I8))',                            &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CRDBT,IRDBT,(IRDBTS(I),I=1,IRDBT)
        PRINT*,CRDBT,IRDBT,(IRDBTS(I),I=1,IRDBT)
        GO TO 120
      END IF
!
!               MDB TIME
!
      IF(CKIND.EQ.'MDBT') THEN
        READ(CRECORD,'(A4,1X,I4,30(7X,I8))',                            &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CMDBT,IMDBT,(IMDBTS(I),I=1,IMDBT)
        PRINT*,CMDBT,IMDBT,(IMDBTS(I),I=1,IMDBT)
        GO TO 120
      END IF
!
!               LOWEST QUALITY CONTROL
!
      IF(CKIND.EQ.'LQCT') THEN
        READ(CRECORD,'(A4,1X,I4,2(12X,I3))',                            &
     &         IOSTAT=IOS,ERR=121)                                      &
     &  CQC,IQC,(IQCS(I),I=1,IQC)
        PRINT*,CQC,IQC,(IQCS(I),I=1,IQC)
        GO TO 120
      END IF
!
!      GO TO 130
!
 121  CONTINUE
!
      PRINT*,'READ ERROR ',IOS,' ON ',CRQFILE(1:I),' FILE.'
      CALL EXIT(2)
!---------------------------------------------------------------------
!*          1.3 OPEN FILE CONTAINING BUFR DATA.
!               -------------------------------
 130  CONTINUE
!
      IRET=0
!
      CALL PBOPEN(IUNIT,CINFILE(1:icin),'R',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
      IF(CREMFILE.NE.' ') then
         CALL PBOPEN(IUNIT2,CREMFILE(1:icrem),'W',IRET)
         IF(IRET.EQ.-1) STOP 'OPEN FAILED'
         IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
         IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
      end if

!
!     -----------------------------------------------------------------
!*          2.  READ BUFR MESSAGE.
!               ------------------
 200  CONTINUE
!
      IERR=0
      KBUFL=0
!     DO 201 I=1,JBUFL
!     KBUFF(I)=0
!201  CONTINUE
!
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
      IF(IRET.EQ.-1) THEN
         PRINT*,'NUMBER OF MESSAGES READ          ',IREAD
         PRINT*,'NUMBER OF OBSERVATIONS READ      ',ITOTAL
         PRINT*,'NUMBER OF SINGLE SUBSET MESSAGES ',ISING
         PRINT*,'NUMBER OF MULTISUBSET MESSAGES   ',IMULTI
         PRINT*,'NUMBER OF FILTERED OBSERVATIONS  ',IFILTER
         STOP 'EOF'
      END IF
      IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM'
      IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
      IREAD=IREAD+1
      JLEN=KBUFL
      KBUFL=KBUFL/NBYTES
!
!
!     -----------------------------------------------------------------
!*          2.1 EXPAND BUFR MESSAGE SECTION 0,1,2
!               ---------------------------------
 210  CONTINUE
!
      IERR=0
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,IERR)
      IF(IERR.NE.0) GO TO 200
!
      ITOTAL=ITOTAL+KSUP(6)
!
!            2.1.1  UNPACK KEY
!
      CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!
!              PRINT KEY
!
!      CALL BUPRS2(KSUP ,KEY)
!
!*           2.2 CHECK IF MESSAGE CONTAIN SUBSETS
!                --------------------------------
 220  CONTINUE
!
      IF(KSUP(6).EQ.1.AND.KSEC1(7).NE.87.and.                           &
     &   KSEC1(7).NE.82.and.KSEC1(7).NE.83.and.                         &
     &   KSEC1(7).NE.206) THEN
!
!        CHECK IF MESSAGE IS REQUESTED
!
         OREQ=.FALSE.
         CALL KEYCHK(KSEC1,KEY,OREQ)
!
!        WRITE MESSAGE ON OUTPUT
!
         IF(OREQ)  THEN
           CALL PBWRITE(IUN,KBUFF,JLEN,IRET)
           IF(IRET.EQ.-1) THEN
              WRITE(*,'(A,A)') 'WRITE ERROR ON ',COUTFILE(1:K)
              CALL EXIT(2)
           END IF
           IFILTER=IFILTER+1
           ISING=ISING+1
!
         else
           if(ocremfile) then
           CALL PBWRITE(IUNIT2,KBUFF,JLEN,IRET)
           IF(IRET.EQ.-1) THEN
              WRITE(*,'(A,A)') 'WRITE ERROR ON ',CREMFILE(1:K)
              CALL EXIT(2)
           END IF
           irem=irem+1
           end if
         END IF
!
         GO TO 200
!
      END IF
!----------------------------------------------------------------
!
!            2.3 MULTI-SUBSET MESSAGE
!
 230  CONTINUE
!
      IF(KSUP(6).GT.1)  THEN
         KEL=KVALS/KSUP(6)
         IF(KEL.GT.JELEM) KEL=JELEM
      ELSE
         KEL=KELEM
      END IF
!
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,    &
     &            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
!
      IF(IERR.NE.0) CALL EXIT(2)
!
!*          2.4 PRINT EXPANDED BUFR MESSAGE.
!               ----------------------------
 240  CONTINUE
!
!      CALL BUPRS0(KSEC0)
!      CALL BUPRS1(KSEC1)
!      CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!      CALL BUPRS2(KSUP ,KEY)
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL EXIT(2)
!      CALL BUPRS3(KSEC3,KTDLEN,KTDLST,KTDEXL,KTDEXP,KEL,CNAMES)
!      IST=1
!      IEND=KSUP(6)
!      CALL BUPRT(ICODE,IST,IEND,KEL,CNAMES,CUNITS,CVALS,
!     1           KVALS,VALUES,KSUP,KSEC1,IERR)
!
!
!            2.5 COLLECT REQUESTED MESSAGES.
!
 250  CONTINUE
!
      IERR=0
!
      OREQ=.FALSE.
      CALL MESSCHCK(OREQ,KEY,KTDEXL,KTDEXP,                             &
     &              KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,              &
     &              KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,               &
     &                    ksec11,ksec12,ksec31,ksec32,                  &
     &                    key1,key2,values1,values2)
!
!     IF(.NOT.OREQ.AND.OCREMFILE) THEN
      IF(ksec31(3).eq.0.AND.OCREMFILE) THEN
!
           CALL PBWRITE(IUNIT2,KBUFF,JLEN,IRET)
           IF(IRET.EQ.-1) THEN
              WRITE(*,'(A,A)') 'WRITE ERROR ON ',CREMFILE(1:K)
              CALL EXIT(2)
           END IF
           IREM=IREM+1
         GO TO 200
!
      END IF
!     -----------------------------------------------------------------
!*          3. PACK BUFR MESSAGE BACK INTO BUFR.
!              ---------------------------------
 300  CONTINUE
!
      KBUFL=JBUFL
!
!     GET REPLICATION FACTORS
!
      if(ksec31(3).ne.0) then
         KK=0
         DO 301 K=1,KSUP(5)
         IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002.OR.                &
     &      KTDEXP(K).EQ.31011.OR.KTDEXP(K).EQ.31012) THEN
            KK=KK+1
            KDATA(KK)=NINT(VALUES1(K))
         END IF
 301     CONTINUE
!
         KDLEN=2
         IF(KK.NE.0) KDLEN=KK
!
!*          3.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
 320  CONTINUE
!
!        Create key if multi subset data
!
         CALL BUPKEY(KEY1,KSEC11,KSEC2,IERR)
         IERR=0
         CALL BUFREN( KSEC0,KSEC11,KSEC2,KSEC31,KSEC4,                  &
     &                KTDLEN,KTDLST,KDLEN,KDATA,KEL,                    &
     &                KVALS,VALUES1,CVALS,KBUFL,KBUFR,IERR)
!
         IF(IERR.NE.0) then
           print*,'filter'
            print*,'----------------',iread
            CALL EXIT(2)
         end if
!
         ILNGTH=KBUFL*NBYTES
!
!        IF(OREQ) THEN
            CALL PBWRITE(IUN,KBUFR,ILNGTH,IRET)
            IF(IRET.EQ.-1) THEN
               PRINT*,'WRITE ERROR ON FILE ',COUTFILE(1:K)
               CALL EXIT(2)
            END IF
            IFILTER=IFILTER+KSEC3(3)
!        END IF
!
         IMULTI=IMULTI+1
!
      END IF
!
      IF(KSEC32(3).NE.0.AND. OCREMFILE) THEN

         KK=0
         DO  K=1,KSUP(5)
         IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002.OR.                &
     &      KTDEXP(K).EQ.31011.OR.KTDEXP(K).EQ.31012) THEN
            KK=KK+1
            KDATA(KK)=NINT(VALUES2(K))
         END IF
         END DO
!
         KDLEN=2
         IF(KK.NE.0) KDLEN=KK
!
!*          3.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
!
!        Create key if multi subset data
!
         CALL BUPKEY(KEY2,KSEC12,KSEC2,IERR)
         IERR=0
         CALL BUFREN( KSEC0,KSEC12,KSEC2,KSEC32,KSEC4,                  &
     &                KTDLEN,KTDLST,KDLEN,KDATA,KEL,                    &
     &                KVALS,VALUES2,CVALS,KBUFL,KBUFR,IERR)
!
         IF(IERR.NE.0) then
            print*,'reminder'
            print*,'----------------',iread
            CALL EXIT(2)
         end if
!
         ILNGTH=KBUFL*NBYTES
!
!        IF(OREQ) THEN
            CALL PBWRITE(IUNIT2,KBUFR,ILNGTH,IRET)
            IF(IRET.EQ.-1) THEN
               PRINT*,'WRITE ERROR ON FILE ',COUTFILE(1:K)
               CALL EXIT(2)
            END IF
!        END IF
!
      END IF
!
      GO TO 200
!
 321  CONTINUE
!
      WRITE(*,'(A)') 'ERROR WRITING INTO ',COUTFILE
      CALL EXIT(2)
!     -----------------------------------------------------------------
!
 400  CONTINUE
!
      IF (LHOOK) CALL DR_HOOK('GETBUFR',1,ZHOOK_HANDLE)
      ENDPROGRAM GETBUFR
!
!
      SUBROUTINE KEYCHK(KSEC1,KEY,OREQ)
!
!**** *KEYCHK*
!
!
!     PURPOSE.
!     --------
!         FILTER BUFR MESSAGES FROM INPUT FILE
!         ACCORDING TO REQUEST.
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
!         RDB KEY IN UNPACKED FORM IS USED TO CHECK AGAINST
!         USER REQUEST. IF REQUST IS MEETED LOGICAL VARIABLE
!         IS SET TO TRUE.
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
!          M. DRAGOSAVAC    *ECMWF*       06/12/93.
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
      INTEGER(KIND=JPIM) :: I,IAR,IBL,IBLOCK,IDATES,IDL
      INTEGER(KIND=JPIM) :: IKBLOCK,IKMDB,IKQC
      INTEGER(KIND=JPIM) :: IKRDB,IKSBTYPE,IKTYPE,IOS
      INTEGER(KIND=JPIM) :: ITIMES,ITP,ITR,ITYPES
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: KEY(*)
      LOGICAL :: OREQ
      LOGICAL :: OBLOCK,OCIDENT,OSBT,OTYPE
      REAL(KIND=JPRB) :: RKLAT,RKLON,RLO3,RLO4
!
      INTEGER(KIND=JPIM) :: ISBT,ISBTYPES,IRDBT,IRDBTS
      INTEGER(KIND=JPIM) :: IMDBT,IMDBTS,IQC,IQCS,IDN
      INTEGER(KIND=JPIM) :: IMT,IMETHOD,ISE,ISENSOR,IPR,IPRODUCT
      REAL(KIND=JPRB) :: FLATS
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      COMMON /COMRQB/ CTIME,CAREA,CBLOCK,CIDN,CTYPE,CSBTYPE,CRDBT,      &
     &                CMDBT,CQC,CIDENTS(99),CMETHOD,CSENSOR,CPRODUCT
!
      COMMON /COMIRQC/ ITR,IDATES(2),ITIMES(2),IAR,FLATS(4),            &
     &                 IBL,IBLOCK(9999),ITP,ITYPES(9999),               &
     &                 ISBT,ISBTYPES(9999),IRDBT,IRDBTS(9999),          &
     &                 IMDBT,IMDBTS(9999),IQC,IQCS(9999),IDN,           &
     &                 IMT,IMETHOD(9999),ISE,ISENSOR(9999),             &
     &                 IPR,IPRODUCT(9999)
!
      CHARACTER(LEN=4)  :: CTIME,CAREA,CBLOCK,CTYPE
      CHARACTER(LEN=4)  :: CSBTYPE,CRDBT,CMDBT,CQC
      CHARACTER(LEN=4)  :: CIDN,CMETHOD,CSENSOR,CPRODUCT
      CHARACTER(LEN=9)  :: CIDENTS,CIDENT
      CHARACTER(LEN=14) :: cdate_first,cdate_last,cdate_current
!
!     -----------------------------------------------------------------
!*                  1. RDB KEY DEFINITION
!
      IF (LHOOK) CALL DR_HOOK('KEYCHK',0,ZHOOK_HANDLE)
 100  CONTINUE
!
!
!            KEY( 1)-- LENGTH OF SECTION 2 (BYTES)
!            KEY( 2)-- RDB TYPE
!            KEY( 3)-- RDB SUBTYPE
!            KEY( 4)-- YEAR
!            KEY( 5)-- MONTH
!            KEY( 6)-- DAY
!            KEY( 7)-- HOUR
!            KEY( 8)-- MINUTE
!            KEY( 9)-- SECOND
!            KEY(10)-- LONGITUDE1
!            KEY(11)-- LATITUDE1
!            KEY(12)-- LONGITUDE2
!            KEY(13)-- LATITUDE2
!            KEY(14)-- NUMBER OF SUBSETS
!            KEY(15)-- IDENT (NUMERIC)
!            KEY(16)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(17)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(18)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(19)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(20)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(21)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(22)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(23)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(24)-- IDENT ( CCITTIA5) ONE CHARACTER
!            KEY(25)-- TOTAL BUFR MESSAGE LENGTH
!            KEY(26)-- DAY    (RDB INSERTION)
!            KEY(27)-- HOUR   (RDB INSERTION)
!            KEY(28)-- MINUTE (RDB INSERTION)
!            KEY(29)-- SECOND (RDB INSERTION)
!            KEY(30)-- DAY    (MDB INSERTION)
!            KEY(31)-- HOUR   (MDB INSERTION)
!            KEY(32)-- MINUTE (MDB INSERTION)
!            KEY(33)-- SECOND (MDB INSERTION)
!            KEY(34)-- CORRECTION NUMBER
!            KEY(35)-- PART
!            KEY(36)-- 0
!            KEY(37)-- CORRECTION NUMBER
!            KEY(38)-- PART
!            KEY(39)-- 0
!            KEY(40)-- CORRECTION NUMBER
!            KEY(41)-- PART
!            KEY(42)-- 0
!            KEY(43)-- CORRECTION NUMBER
!            KEY(44)-- PART
!            KEY(45)-- 0
!            KEY(46)-- THE LOWEST Q/C % CONFIDENCE
!
!     -----------------------------------------------------------------
!
!*               1.1 GET TIME,LATITUDE,LONGITUDE,IDENT,TYPE,SUBTYPE
!                    AND RECEPTION TIMES
!
 110  CONTINUE
!
!                    TIME
!
          write(cdate_current(1:4),'(i4.4)') KEY(4)
          write(cdate_current(5:6),'(i2.2)') KEY(5)
          write(cdate_current(7:8),'(i2.2)') KEY(6)
          write(cdate_current(9:10),'(i2.2)') KEY(7)
          write(cdate_current(11:12),'(i2.2)') KEY(8)
          cdate_current(13:14)='00'
!         write(cdate_current(13:14),'(i2.2)') KEY(9)
!
          write(cdate_first(1:8),'(i8.8)') IDATES(1)
          write(cdate_first(9:14),'(i6.6)') ITIMES(1)
!
          write(cdate_last(1:8),'(i8.8)') IDATES(2)
          write(cdate_last(9:14),'(i6.6)') ITIMES(2)
!
!
!                    LAT AND LONG
!
      RKLAT=(KEY(11)-9000000)/100000.0_JPRB
      RKLON=(KEY(10)-18000000)/100000.0_JPRB
      if(KEY(11).eq.0) RKLAT=-90.0_JPRB
      if(KEY(10).eq.0) RKLON=-180.0_JPRB
!
!                    IDENT
!
 105  CONTINUE
!
      CIDENT=' '
      IF(KEY(3).EQ.51.OR.KEY(3).EQ.61.OR.                               &
     &   KEY(3).EQ.62.OR.KEY(3).EQ.63.OR.                               &
     &   KEY(3).EQ.71.OR.KEY(3).EQ.72.OR.                               &
     &   KEY(3).EQ.73.OR.KEY(3).EQ.82.OR.                               &
     &   KEY(3).EQ.83.OR.KEY(3).EQ.84.OR.                               &
     &   KEY(3).EQ.85.OR.KEY(3).EQ.121.OR.                              &
     &   KEY(3).EQ.86.OR.KEY(3).EQ.87.OR.                               &
     &   KEY(3).EQ.88.OR.KEY(3).EQ.89.OR.                               &
     &   KEY(3).EQ.122.OR.KEY(3).EQ.123.OR.                             &
     &   KEY(3).EQ.124.OR.KEY(3).EQ.125.OR.                             &
     &   KEY(3).EQ.65.OR.KEY(3).EQ.75) THEN
         WRITE(CIDENT(1:3),'(I3)',IOSTAT=IOS) KEY(15)
         IF(IOS.NE.0) THEN
            PRINT*,'INTERNAL WRITE ERROR.'
            CALL EXIT(2)
         END IF
         IF(CIDENT(1:1).EQ.' ') THEN
            CIDENT(1:1)=CIDENT(2:2)
            CIDENT(2:2)=CIDENT(3:3)
            CIDENT(3:3)=' '
         END IF
         IF(CIDENT(1:1).EQ.' ') THEN
            CIDENT(1:1)=CIDENT(2:2)
            CIDENT(2:2)=CIDENT(3:3)
            CIDENT(3:3)=' '
         END IF
         IDL=INDEX(CIDENT,' ')
         IDL=IDL-1
      ELSE
         J=0
         DO 101 I=16,24
         J=J+1
         CIDENT(J:J)=CHAR(KEY(I))
 101     CONTINUE
         IDL=INDEX(CIDENT,' ')
         IDL=IDL-1
!         IF(IDL.EQ.0) THEN
!            J=15
!            DO 102 I=16,24
!            IF(KEY(I).EQ.32) THEN
!               GO TO 102
!            ELSE
!               J=J+1
!               KEY(J)=KEY(I)
!               KEY(I)=32
!            END IF
! 102      CONTINUE
!          GO TO 105
!          END IF
      END IF
!
!                    TYPE AND SUBTYPE
!
      IKTYPE=KEY(2)
      IKSBTYPE=KEY(3)
!
!                    LOWEST QUALITY CONTROL
      IKQC=KEY(46)
!
!                    RECEPTION TIME
!
      IKRDB=KEY(26)*10**6+KEY(27)*10**4+KEY(28)*10**2+KEY(29)
      IKMDB=KEY(30)*10**6+KEY(31)*10**4+KEY(32)*10**2+KEY(33)
!     ------------------------------------------------------------------
!*                   2. CHECK MATCHING
!
 200  CONTINUE
!
!     CHECK TIME
!
      IF(ITR.NE.0) THEN
          IF(ITR.EQ.1) THEN
             if(cdate_current.ne.cdate_first) then
                OREQ=.FALSE.
                IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
                RETURN
             END IF
          ELSE
             if(cdate_current.lt.cdate_first.or.                        &
     &          cdate_current.gt.cdate_last) then
                OREQ=.FALSE.
                IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
                RETURN
             END IF
          END IF
      END IF
!
!     CHECK AREA
!
      IF(IAR.NE.0) THEN
         IF(RKLAT.GT.FLATS(1).OR.RKLAT.LT.FLATS(3)) THEN
            OREQ=.FALSE.
            IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
            RETURN
         ELSE
            IF(FLATS(4).LT.FLATS(2)) THEN
               RLO3=180.00000_JPRB
               RLO4=-180.00000_JPRB
               IF(RKLON.LT.FLATS(2).OR.RKLON.GT.RLO3) THEN
                  IF(RKLON.LT.RLO4.OR.RKLON.GT.FLATS(4)) THEN
                     OREQ=.FALSE.
                     IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
                     RETURN
                  END IF
               END IF
            ELSE
               IF(RKLON.LT.FLATS(2).OR.RKLON.GT.FLATS(4)) THEN
                  OREQ=.FALSE.
                  IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
                  RETURN
               END IF
            END IF
         END IF
      END IF
!
!     CHECK BLOCK
!
      IF(IBL.NE.0) THEN
         IKBLOCK=(KEY(16)-48)*10+KEY(17)-48
         OBLOCK=.FALSE.
         DO 202 I=1,IBL
         IF(IKBLOCK.EQ.IBLOCK(I)) OBLOCK=.TRUE.
 202     CONTINUE
         IF(.NOT.OBLOCK) THEN
            OREQ=.FALSE.
            IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
            RETURN
         END IF
      END IF
!
!     IDENT
!
      IF(IDN.NE.0) THEN
         OCIDENT=.FALSE.
         DO 203 I=1,IDN
         IF(CIDENT(1:IDL).EQ.CIDENTS(I)(1:IDL)) OCIDENT=.TRUE.
 203     CONTINUE
         IF(.NOT.OCIDENT) THEN
            OREQ=.FALSE.
            IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
            RETURN
         END IF
      END IF
!
!     TYPE
!
      IF(ITP.NE.0) THEN
         OTYPE=.FALSE.
         DO 204 I=1,ITP
         IF(KSEC1(6).EQ.ITYPES(I)) OTYPE=.TRUE.
 204     CONTINUE
         IF(.NOT.OTYPE) THEN
           OREQ=.FALSE.
           IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
           RETURN
         END IF
      END IF
!
!     SUBTYPE
!
      IF(ISBT.NE.0) THEN
         OSBT=.FALSE.
         DO 205 I=1,ISBT
         IF(ISBTYPES(I).EQ.KSEC1(7)) OSBT=.TRUE.
 205     CONTINUE
         IF(.NOT.OSBT) THEN
           OREQ=.FALSE.
           IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
           RETURN
         END IF
      END IF
!
!     LOWEST QUALITY
!
      IF(IQC.NE.0) THEN
         IF(IQC.EQ.1) THEN
            IF(IKQC.NE.IQCS(1)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
               RETURN
            END IF
         ELSE
            IF(IKQC.LT.IQCS(1).OR.IKQC.GT.IQCS(2)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
               RETURN
            END IF
         END IF
      END IF
!
!     RDB TIME
!
      IF(IRDBT.NE.0) THEN
         IF(IRDBT.EQ.1) THEN
            IF(IKRDB.NE.IRDBTS(1)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
               RETURN
            END IF
         ELSE
            IF(IKRDB.LT.IRDBTS(1).OR.IKRDB.GT.IRDBTS(2)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
               RETURN
            END IF
         END IF
      END IF
!
!     MDB TIME
!
      IF(IMDBT.NE.0) THEN
         IF(IMDBT.EQ.1) THEN
            IF(IKMDB.NE.IMDBTS(1)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
               RETURN
            END IF
         ELSE
            IF(IKMDB.LT.IMDBTS(1).OR.IKMDB.GT.IMDBTS(2)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
               RETURN
            END IF
         END IF
      END IF

!
!     Computational method
!
      if(imt.ne.0) then
         oreq=.false.
         IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
         return
      end if
!
!     Product type
!
      if(ipr.ne.0) then
         oreq=.false.
         IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
         return
      end if
!     -----------------------------------------------------------------
      OREQ=.TRUE.
!
      IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
      RETURN
!
 401  CONTINUE
!
      PRINT*,'INTERNAL READ ERROR.'
      CALL EXIT(2)
      IF (LHOOK) CALL DR_HOOK('KEYCHK',1,ZHOOK_HANDLE)
      ENDSUBROUTINE KEYCHK
!
!
      SUBROUTINE MESSCHCK(OREQ,KEY,KTDEXL,KTDEXP,                       &
     &                    KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,              &
     &                    KSEC4,KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,   &
     &                    ksec11,ksec12,ksec31,ksec32,                  &
     &                    key1,key2,values1,values2)
!
!**** *MESSCHK*
!
!
!     PURPOSE.
!     --------
!         FILTER BUFR MESSAGES FROM INPUT FILE
!         ACCORDING TO REQUEST.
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
!          IN THE CASE OF MULTI-SUBSET BUFR MESSAGES TO FIND REQUESTED
!          OBSERVATION IT IS NEEDED TO USE FULLY EXPANDED MESSAGE.
!          EVERY SUBSET IS CHECKED AGAINST REQUEST. NEEDED MESSAGES ARE
!          COLLECTED AND RETURNED, AND LOGICAL VARIABLE OREQ SET TO
!          TRUE.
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
!          M. DRAGOSAVAC    *ECMWF*       06/12/93.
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
      INTEGER(KIND=JPIM) :: KEY(*)
      INTEGER(KIND=JPIM) :: KTDEXL
      INTEGER(KIND=JPIM) :: KTDEXP(*)
      INTEGER(KIND=JPIM) :: KEY1(*)
      INTEGER(KIND=JPIM) :: KEY2(*)
      INTEGER(KIND=JPIM) :: I,IAR,IB,IBB,IBL,IBLOCK,IBLST,IBS
      INTEGER(KIND=JPIM) :: ID,IDATES,IDL
      INTEGER(KIND=JPIM) :: IH,II,IKBLOCK,IKC,IKK
      INTEGER(KIND=JPIM) :: IKMDB,IKMETHOD,IKPRODUCT
      INTEGER(KIND=JPIM) :: IKQC,IKRDB,IKSBTYPE,IKSENSOR,IKTYPE
      INTEGER(KIND=JPIM) :: ILA,ILO,IM
      INTEGER(KIND=JPIM) :: IKEL,IMETH,IMM,IOS
      INTEGER(KIND=JPIM) :: IPAID,IPARN,IPBLOK,IPBUOY
      INTEGER(KIND=JPIM) :: IPDAY,IPHOUR,IPLAT,IPLON
      INTEGER(KIND=JPIM) :: IPMINUTE,IPMONTH,IPROD
      INTEGER(KIND=JPIM) :: IPSECOND,IPSHIP,IPSID,IPSTAT
      INTEGER(KIND=JPIM) :: IPYEAR,IS,ISENS,ITIMES
      INTEGER(KIND=JPIM) :: ITP,ITR,ITYPES,IX,IY
      INTEGER(KIND=JPIM) :: K,KERR,NN1,NN2
!RJ-warning KSEC0 should be assumed size array even if unused
      INTEGER(KIND=JPIM) :: KSEC0
      INTEGER(KIND=JPIM) :: KSEC1(*)
      INTEGER(KIND=JPIM) :: KSEC2(*)
      INTEGER(KIND=JPIM) :: KSEC3(*)
      INTEGER(KIND=JPIM) :: KSEC4(*)
      INTEGER(KIND=JPIM) :: KSUP(*)
      INTEGER(KIND=JPIM) :: KSEC11(*)
      INTEGER(KIND=JPIM) :: KSEC12(*)
      INTEGER(KIND=JPIM) :: KSEC31(*)
      INTEGER(KIND=JPIM) :: KSEC32(*)
      INTEGER(KIND=JPIM) :: KEL
      INTEGER(KIND=JPIM) :: KVALS
      LOGICAL :: OREQ
      LOGICAL :: OBLOCK,OCIDENT,OMETHOD,OPRODUCT,OREQ1
      LOGICAL :: OSBT,OSENSOR,OTYPE
      REAL(KIND=JPRB) :: VALUES(*)
      REAL(KIND=JPRB) :: VALUES1(*)
      REAL(KIND=JPRB) :: VALUES2(*)
      REAL(KIND=JPRB) :: RKLAT,RKLON,RYYY
!
      INTEGER :: ISBT,ISBTYPES,IRDBT,IRDBTS,IMDBT,IMDBTS,IQC,IQCS,IDN
      INTEGER :: IMT,IMETHOD,ISE,ISENSOR,IPR,IPRODUCT
      REAL(KIND=JPRB) :: FLATS
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
      COMMON /COMRQB/ CTIME,CAREA,CBLOCK,CIDN,CTYPE,CSBTYPE,CRDBT,      &
     &                CMDBT,CQC,CIDENTS(99),CMETHOD,CSENSOR,CPRODUCT
!
      COMMON /COMIRQC/ ITR,IDATES(2),ITIMES(2),IAR,FLATS(4),            &
     &                 IBL,IBLOCK(9999),ITP,ITYPES(9999),               &
     &                 ISBT,ISBTYPES(9999),IRDBT,IRDBTS(9999),          &
     &                 IMDBT,IMDBTS(9999),IQC,IQCS(9999),IDN,           &
     &                 IMT,IMETHOD(9999),ISE,ISENSOR(9999),             &
     &                 IPR,IPRODUCT(9999)
!
      CHARACTER(LEN=4) :: CTIME,CAREA,CBLOCK,CTYPE
      CHARACTER(LEN=4) :: CSBTYPE,CRDBT,CMDBT,CQC
      CHARACTER(LEN=4) :: CIDN,CMETHOD , CSENSOR, CPRODUCT
      CHARACTER(LEN=9) :: CIDENTS,CIDENT
      CHARACTER(LEN=*) :: CVALS(*)
      CHARACTER(LEN=*) :: CNAMES(*)
      CHARACTER(LEN=*) :: CUNITS(*)
      CHARACTER(LEN=14) :: cdate_first,cdate_last,cdate_current
!
!     -----------------------------------------------------------------
!
!                1. FIND TIME,LAT,LONG,IDENT,TYPE,SUBTYPE E.T.C.
!
      IF (LHOOK) CALL DR_HOOK('MESSCHCK',0,ZHOOK_HANDLE)
 100  CONTINUE
!
      NN1=0                   ! NUMBER OF SUBSETS
      NN2=0
      ksec31(3)=0
      ksec32(3)=0
!
      IPAID=0                ! AICRAFT ID
      IPSID=0                ! SATELLITE ID
      IPBUOY=0               ! BUOY/PLATFORM ID
      IPARN=0                ! AIRCRAFT REGISTRATION NUMBER
      IPSHIP=0               ! SHIP CALL SIGN
      IPBLOK=0               ! BLOCK NUMBER
      IPSTAT=0               ! STATION NUMBER
      IPYEAR=0
      IPMONTH=0
      IPDAY=0
      IPHOUR=0
      IPMINUTE=0
      IPSECOND=0
      IPLAT=0
      IPLON=0
      IMETH=0                ! Wind computational method
      ISENS=0                ! Satellite sensor indicator
      IPROD=0
!
      OREQ1=.FALSE.
!
      do i=1,36
        IF(KTDEXP(I).EQ.001006) then
           if(IPAID.eq.0) IPAID=I
        end if
        IF(KTDEXP(I).EQ.001007) then
           if(IPSID.eq.0) IPSID=I
        end if
        IF(KTDEXP(I).EQ.001005) then
           if(IPBUOY.eq.0) IPBUOY=I
        end if
        IF(KTDEXP(I).EQ.001008) then
           if(IPARN.eq.0) IPARN=I
        end if
        IF(KTDEXP(I).EQ.001011) then
           if(IPSHIP.eq.0) IPSHIP=I
        end if
        IF(KTDEXP(I).EQ.001001) then
           if(IPBLOK.eq.0)  IPBLOK=I
        end if
        IF(KTDEXP(I).EQ.001002) then
           if(IPSTAT.eq.0) IPSTAT=I
        end if
        IF(KTDEXP(I).EQ.004001) then
           if(IPYEAR.eq.0) IPYEAR=I
        end if
        IF(KTDEXP(I).EQ.004002) then
           if(IPMONTH.eq.0) IPMONTH=I
        end if
        IF(KTDEXP(I).EQ.004003) then
            if(IPDAY.eq.0) IPDAY=I
        end if
        IF(KTDEXP(I).EQ.004004) then
           if(IPHOUR.eq.0) IPHOUR=I
        end if
        IF(KTDEXP(I).EQ.004005) then
           if(IPMINUTE.eq.0) IPMINUTE=I
        end if
        IF(KTDEXP(I).EQ.004006) then
           if(IPSECOND.eq.0) IPSECOND=I
        end if
        IF(KTDEXP(I).EQ.005001) THEN
           IF(IPLAT.EQ.0) IPLAT=I
        END IF
        IF(KTDEXP(I).EQ.006001) THEN
           IF(IPLON.EQ.0) IPLON=I
        END IF
        IF(KTDEXP(I).EQ.005002) THEN
           IF(IPLAT.EQ.0) IPLAT=I
        END IF
        IF(KTDEXP(I).EQ.006002) THEN
           IF(IPLON.EQ.0) IPLON=I
        END IF
        IF(KTDEXP(I).EQ.002023) then
           if(IMETH.eq.0) IMETH=I
        end if
        IF(KTDEXP(I).EQ.002048) then
           if(ISENS.eq.0)ISENS=I
        end if
        IF(KTDEXP(I).EQ.002172) then
           if(IPROD.eq.0) IPROD=I
        END IF
      end do
!
!
!
!                    IDENT
!
      CIDENT=' '
!
!                    TYPE AND SUBTYPE
!
      IKTYPE=KEY(2)
      IKSBTYPE=KEY(3)
!
!
!                    LOWEST QUALITY CONTROL
      IKQC=KEY(46)
!
!                    RECEPTION TIME
!
      IKRDB=KEY(26)*10**6+KEY(27)*10**4+KEY(28)*10**2+KEY(29)
      IKMDB=KEY(30)*10**6+KEY(31)*10**4+KEY(32)*10**2+KEY(33)
!     ------------------------------------------------------------------
!*                   2. CHECK MATCHING
!
 200  CONTINUE
!
!
!     TYPE
!
      IF(ITP.NE.0) THEN
         OTYPE=.FALSE.
         DO 204 IX=1,ITP
         IF(KSEC1(6).EQ.ITYPES(IX)) OTYPE=.TRUE.
 204     CONTINUE
         IF(.NOT.OTYPE) THEN
           OREQ=.FALSE.
           IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
           RETURN
         ELSE
           OREQ=.TRUE.
         END IF
      END IF
!
!     SUBTYPE
!
      IF(ISBT.NE.0) THEN
         OSBT=.FALSE.
         DO 205 IX=1,ISBT
         IF(ISBTYPES(IX).EQ.KSEC1(7)) OSBT=.TRUE.
 205     CONTINUE
         IF(.NOT.OSBT) THEN
           OREQ=.FALSE.
           IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
           RETURN
         ELSE
           OREQ=.TRUE.
         END IF
      END IF
!
!     LOWEST QUALITY
!
      IF(IQC.NE.0) THEN
         IF(IQC.EQ.1) THEN
            IF(IKQC.NE.IQCS(1)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
               RETURN
            ELSE
               OREQ=.TRUE.
            END IF
         ELSE
            IF(IKQC.LT.IQCS(1).AND.IKQC.GT.IQCS(2)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
               RETURN
            ELSE
               OREQ=.TRUE.
            END IF
         END IF
      END IF
!
!     RDB TIME
!
      IF(IRDBT.NE.0) THEN
         IF(IRDBT.EQ.1) THEN
            IF(IKRDB.NE.IRDBTS(1)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
               RETURN
            ELSE
               OREQ=.TRUE.
            END IF
         ELSE
            IF(IKRDB.LT.IRDBTS(1).OR.IKRDB.GT.IRDBTS(2)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
               RETURN
            ELSE
               OREQ=.TRUE.
            END IF
         END IF
      END IF
!
!     MDB TIME
!
      IF(IMDBT.NE.0) THEN
         IF(IMDBT.EQ.1) THEN
            IF(IKMDB.NE.IMDBTS(1)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
               RETURN
            ELSE
               OREQ=.TRUE.
            END IF
         ELSE
            IF(IKMDB.LT.IMDBTS(1).OR.IKMDB.GT.IMDBTS(2)) THEN
               OREQ=.FALSE.
               IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
               RETURN
            ELSE
               OREQ=.TRUE.
            END IF
         END IF
      END IF
!
!
      DO 201 I=1,KSEC3(3)
!
!     CHECK TIME
!
      OREQ1=.false.
!
      IKEL=(I-1)*KEL
      IF(ITR.NE.0) THEN
          IY=IPYEAR+IKEL
          IM=IPMONTH+IKEL
          ID=IPDAY+IKEL
          IH=IPHOUR+IKEL
          IMM=IPMINUTE+IKEL
          IS=IPSECOND+IKEL
          write(cdate_current(1:4),'(i4.4)') NINT(VALUES(IY))
          write(cdate_current(5:6),'(i2.2)') NINT(VALUES(IM))
          write(cdate_current(7:8),'(i2.2)') NINT(VALUES(ID))
          write(cdate_current(9:10),'(i2.2)') NINT(VALUES(IH))
          write(cdate_current(11:12),'(i2.2)') NINT(VALUES(IMM))
          if(IS.eq.0) then
             cdate_current(13:14)='00'
          else
          write(cdate_current(13:14),'(i2.2)') NINT(VALUES(IS))
          end if
!
          write(cdate_first(1:8),'(i8.8)') IDATES(1)
          write(cdate_first(9:14),'(i6.6)') ITIMES(1)
!
          write(cdate_last(1:8),'(i8.8)') IDATES(2)
          write(cdate_last(9:14),'(i6.6)') ITIMES(2)
!
          IF(ITR.EQ.1) THEN
             if(cdate_current.ne.cdate_first) then
                OREQ=.FALSE.
                GO TO 2011
             else
                OREQ1=.TRUE.
             END IF
          ELSE
             if(cdate_current.lt.cdate_first.or.                        &
     &          cdate_current.gt.cdate_last) then
                   OREQ=.FALSE.
                   GO TO 2011
             else
                OREQ1=.TRUE.
             END IF
          END IF
      END IF
!
!     CHECK AREA
!
      IF(IAR.NE.0.and.IPLAT.ne.0.and.IPLON.ne.0) THEN
         ILA=IPLAT+IKEL
         ILO=IPLON+IKEL
         RKLAT=VALUES(ILA)
         RKLON=VALUES(ILO)
!
         IF(RKLAT.GT.FLATS(1).OR.RKLAT.LT.FLATS(3).OR.                  &
     &      RKLON.LT.FLATS(2).OR.RKLON.GT.FLATS(4)) THEN
            OREQ=.FALSE.
            GO TO 2011
         ELSE
             OREQ1=.TRUE.
         END IF
      END IF
!
!     CHECK BLOCK
!
      IF(IBL.NE.0.and.IPBLOK.ne.0) THEN
         IB=IPBLOK+IKEL
         IKBLOCK=NINT(VALUES(IB))
         OBLOCK=.FALSE.
         DO 202 IX=1,IBL
         IF(IKBLOCK.EQ.IBLOCK(IX)) OBLOCK=.TRUE.
 202     CONTINUE
         IF(.NOT.OBLOCK) THEN
            OREQ=.FALSE.
            GO TO 2011
         ELSE
            OREQ1=.TRUE.
         END IF
      END IF
!
!     CHECK COMPUTATIONAL METHOD
!
      IF(IMT.NE.0.AND.IMETH.NE.0) THEN
         IM=IMETH+IKEL
         IKMETHOD=NINT(VALUES(IM))
         OMETHOD=.false.
         do  ix=1,IMT
         IF(IKMETHOD.eq.IMETHOD(ix)) OMETHOD=.true.
         end do
         IF(.NOT.OMETHOD) THEN
            OREQ=.FALSE.
            GO TO 2011
         ELSE
            OREQ1=.TRUE.
         END IF
       END IF
!
!     CHECK SATELLITE SENSOR INDICATOR
!
      IF(ISE.NE.0.AND.ISENS.NE.0) THEN
         IM=ISENS+IKEL
         IKSENSOR=NINT(VALUES(IM))
         OSENSOR=.false.
         do  ix=1,ISE
         IF(IKSENSOR.eq.ISENSOR(ix)) OSENSOR=.true.
         end do
         IF(.NOT.OSENSOR) THEN
            OREQ=.FALSE.
            GO TO 2011
         ELSE
            OREQ1=.TRUE.
         END IF
       END IF

!
!     CHECK SATELLITE PRODUCT TYPE
!
      IF(IPR.NE.0.AND.IPROD.NE.0) THEN
         IM=IPROD+IKEL
         IKPRODUCT=NINT(VALUES(IM))
         OPRODUCT=.false.
         do  ix=1,IPR
         IF(IKPRODUCT.eq.IPRODUCT(ix)) OPRODUCT=.true.
         end do
         IF(.NOT.OPRODUCT) THEN
            OREQ=.FALSE.
            GO TO 2011
         ELSE
            OREQ1=.TRUE.
         END IF
       END IF


!
!     IDENT
!
      IF(IDN.NE.0) THEN
         IF(IPAID.NE.0) THEN
            II=IPAID+IKEL
            K=NINT(VALUES(II)/1000)
            IDL=NINT(VALUES(II)-K*1000)
            CIDENT(1:IDL)=CVALS(K)(1:IDL)
         END IF
         IF(IPSID.NE.0) THEN
            II=IPSID+IKEL
            WRITE(CIDENT(1:3),'(I3)',iostat=ios)                        &
     &                          NINT(VALUES(II))
            IF(IOS.NE.0) THEN
               PRINT*,'INTERNAL WRITE ERROR.'
               CALL EXIT(2)
            END IF
            IF(CIDENT(1:1).EQ.' ') THEN
                 CIDENT(1:1)=CIDENT(2:2)
                 CIDENT(2:2)=CIDENT(3:3)
                 CIDENT(3:3)=' '
            END IF
            IF(CIDENT(1:1).EQ.' ') THEN
                 CIDENT(1:1)=CIDENT(2:2)
                 CIDENT(2:2)=CIDENT(3:3)
                 CIDENT(3:3)=' '
            END IF
            IDL=3
         END IF
         IF(IPBUOY.NE.0) THEN
            II=IPBUOY+IKEL
            WRITE(CIDENT(1:9),'(I9)',IOSTAT=IOS)                        &
     &                          NINT(VALUES(II))
            IF(IOS.NE.0) THEN
               PRINT*,'INTERNAL WRITE ERROR.'
               CALL EXIT(2)
            END IF
            IDL=9
         END IF
         IF(IPARN.NE.0) THEN
            II=IPARN+IKEL
            K=NINT(VALUES(II)/1000)
            IDL=NINT(VALUES(II)-K*1000)
            CIDENT(1:IDL)=CVALS(K)(1:IDL)
         END IF
         IF(IPSHIP.NE.0) THEN
            II=IPSHIP+IKEL
            K=NINT(VALUES(II)/1000)
            IDL=NINT(VALUES(II)-K*1000)
            CIDENT(1:IDL)=CVALS(K)(1:IDL)
         END IF
         IF(IPBLOK.NE.0.AND.IPSTAT.NE.0) THEN
            IBB=IPBLOK+IKEL
            IBS=IPSTAT+IKEL
            IBLST=NINT(VALUES(IBB)*1000+VALUES(IBS))
            WRITE(CIDENT(1:5),'(I5.5)',IOSTAT=IOS) IBLST
            IF(IOS.NE.0) THEN
               PRINT*,'INTERNAL WRITE ERROR.'
               CALL EXIT(2)
            END IF
            IDL=5
         END IF
!
         OCIDENT=.FALSE.
         IF(IDL.NE.0) THEN
            DO 203 IX=1,IDN
            IF(CIDENT(1:IDL).EQ.CIDENTS(IX)(1:IDL)) OCIDENT=.TRUE.
 203        CONTINUE
         END IF
         IF(.NOT.OCIDENT) THEN
            OREQ=.FALSE.
            GO TO 2011
         ELSE
            OREQ1=.TRUE.
         END IF
      END IF
!
!     -----------------------------------------------------------------
 2011 continue

      if(OREQ) then
         if(itr.eq.0.and.                                               &
     &      iar.eq.0.and.                                               &
     &      ibl.eq.0.and.                                               &
     &      imt.eq.0.and.                                               &
     &      ise.eq.0.and.                                               &
     &      ipr.eq.0.and.                                               &
     &      idn.eq.0) OREQ1=.true.
      end if
!
      IF(OREQ1) then
!
         NN1=NN1+1
!        PRINT*,'SUBSET MATCHED ',NN1
         DO  K=1,KSUP(5)
           IKK=K+(NN1-1)*KEL
           IKC=K+(I-1)*KEL
           VALUES1(IKK)=VALUES(IKC)
         END DO
      ELSE
         NN2=NN2+1
!        PRINT*,'SUBSET not MATCHED ',NN2
         DO  K=1,ksup(5)
           IKK=K+(NN2-1)*KEL
           IKC=K+(I-1)*KEL
           VALUES2(IKK)=VALUES(IKC)
         END DO
      END IF
!
 201  CONTINUE
!
         KSEC31(3)=NN1
         KSEC31(4)=128
         IF(NN1.GT.1) KSEC31(4)=192

         KSEC32(3)=NN2
         KSEC32(4)=128
         IF(NN2.GT.1) KSEC32(4)=192
!
!              3. CREATE NEW SECTION 1 AND THE RDB KEY.
!                 -------------------------------------
 300  CONTINUE
!
      do k=1,40
        ksec11(k)=ksec1(k)
        ksec12(k)=ksec1(k)
      end do
      do k=1,46
        key1(k)=key(k)
        key2(k)=key(k)
      end do
!
      if(nn1.ne.0) then
      KSEC11(5)=128
      RYYY=1900.
      IF(NINT(VALUES1(IPYEAR)).GE.2001) RYYY=2000.
      KSEC11( 9)=NINT(VALUES1(IPYEAR)-RYYY)
      KSEC11(10)=NINT(VALUES1(IPMONTH))
      KSEC11(11)=NINT(VALUES1(IPDAY))
      KSEC11(12)=NINT(VALUES1(IPHOUR))
      KSEC11(13)=NINT(VALUES1(IPMINUTE))
!
      CALL BUCRKEY(KEL,KTDEXP,KSUP,KSEC11,KSEC31,KEY1,                  &
     &                     VALUES1,CVALS,KERR)
      end if
!
      if(nn2.ne.0) then
      KSEC12(5)=128
      RYYY=1900.
      IF(NINT(VALUES2(IPYEAR)).GE.2001) RYYY=2000.
      KSEC12( 9)=NINT(VALUES2(IPYEAR)-RYYY)
      KSEC12(10)=NINT(VALUES2(IPMONTH))
      KSEC12(11)=NINT(VALUES2(IPDAY))
      KSEC12(12)=NINT(VALUES2(IPHOUR))
      KSEC12(13)=NINT(VALUES2(IPMINUTE))
!
      CALL BUCRKEY(KEL,KTDEXP,KSUP,KSEC12,KSEC32,KEY2,                  &
     &                     VALUES2,CVALS,KERR)
      end if


      KEY1(46)=70
      KEY2(46)=70
!
!     OREQ=.false.
!     IF(OREQ1) OREQ=.true.
      IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
      RETURN

!
 401  CONTINUE
!
      PRINT*,'INTERNAL READ ERROR.'
      CALL EXIT(2)
      IF (LHOOK) CALL DR_HOOK('MESSCHCK',1,ZHOOK_HANDLE)
      ENDSUBROUTINE MESSCHCK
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
