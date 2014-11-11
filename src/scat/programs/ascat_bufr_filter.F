      PROGRAM ASCAT_BUFR_FILTER
C
C**** *ASCAT_BUFR_FILTER*
C
C
C     PURPOSE.
C     --------
C         SOME PRESCREENING FOR ASCAT
C
C
C**   INTERFACE.
C     ----------
C
C          NONE.
C
C     METHOD.
C     -------
C
C          FILTER ON CORRECT HORIZONTAL RESOLUTION,
C          UNIFORMALLY SET THE NUMBER OF LEVEL2 AMBIGUOUS WINDS
C
C
C     EXTERNALS.
C     ----------
C
C     REFERENCE.
C     ----------
C
C          IFS DOCUMENTATION
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       15/09/06
C          H. HERSBACH      *ECMWF*       15/11/06  add resolution as argument
C          H. HERSBACH      *ECMWF*       13/11/08  rewrite
C
C
C     MODIFICATIONS.
C     --------------
C
      USE BUFR_DIMS, ONLY : VALUES
      IMPLICIT NONE
C
      INTEGER       :: FIND_BUFRINDEX

      CHARACTER*256 :: CINPUT,COUTPUT
      LOGICAL       :: LINPUT,LOUTPUT
      INTEGER       :: IU_IN ,IU_OUT

C     For decoding of arguments
      INTEGER       :: IOPTVAL,GETOPT
      CHARACTER*256 :: CARG
      CHARACTER     :: OPTIONS*8,COPT
      DATA OPTIONS/'i:o:r:a:'/

      INTEGER       :: IRESOL,KRESOL,IDREPF,JDREPF,KDREPF,IREPLEN
      INTEGER       :: IMESSAGE,IREMOVE,IREPACK,IRET

C
C                                                                       
C     ------------------------------------------------------------------
C*          1. CRACK OPTIONS
C              -------------
C     DEFAULT VALUES
      IRESOL=25000     ! use low resol by default
      IDREPF=-1        ! do not repack by default
      LINPUT=.FALSE. ; LOUTPUT=.FALSE.
      
      DO
        IOPTVAL=GETOPT(OPTIONS,CARG)
        CARG=TRIM(CARG)
        COPT=CHAR(IOPTVAL)

        IF(IOPTVAL <= 0) EXIT
        IF (CARG == '' ) CYCLE
        IF (COPT == 'i') THEN; LINPUT =.TRUE. ; CINPUT =CARG ;ENDIF
        IF (COPT == 'o') THEN; LOUTPUT=.TRUE. ; COUTPUT=CARG ;ENDIF
        IF (COPT == 'r') READ(CARG,'(I8)')IRESOL
        IF (COPT == 'a') READ(CARG,'(I8)')IDREPF
      ENDDO

C     Quality control on options
      IF ((.NOT.LINPUT) .OR. (.NOT.LOUTPUT) ) THEN
            WRITE(*,*)' USAGE -- bufr_filter_ascat '
     &,               ' -i infile1 .. '
     &,               ' -o outfile '
     &,               ' -r resol_in_meters '
     &,               ' -a number_of_amb_winds_tokeep '
         STOP
      ENDIF

      WRITE(*,*)' THE FOLLOWING OPTIONS WERE SET:'
      WRITE(*,*)'-i infile : ',CINPUT
      WRITE(*,*)'-o outfile: ',COUTPUT
      WRITE(*,*)'-r resol  : ',IRESOL
      WRITE(*,*)'-a idrepf : ',IDREPF

C     ------------------------------------------------------------------
C*          2. OPEN FILES
C              ----------
C
      WRITE(*,*)'OPEN infile :',CINPUT
         IRET=0
         CALL PBOPEN(IU_IN ,CINPUT ,'R',IRET)
         IF(IRET.EQ.-1) STOP 'OPEN FAILED'
         IF(IRET.EQ.-2) STOP 'INVALID INPUT FILE NAME'
         IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'


      WRITE(*,*)'OPEN outfile:',COUTPUT
         IRET=0
         CALL PBOPEN(IU_OUT,COUTPUT,'W',IRET)
         IF(IRET.EQ.-1) STOP 'OPEN FAILED'
         IF(IRET.EQ.-2) STOP 'INVALID OUTPUT FILE NAME'
         IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
C
C     ------------------------------------------------------------------
C*          3. START DECODING
C              --------------
C
      IREPLEN=4  ! THIS IS THE NUMBER OF ENTRIES PER L2 WIND BLOCK
                 ! SPEED, DIREC, DISTANCE, LIKELYHOOD

      IMESSAGE=0 ; IREMOVE=0 ; IREPACK=0
      DO  ! loop over messages
        CALL RDBUFR(IU_IN,IRET)
          IF(IRET==1) EXIT  ! end of file, quit loop
          IMESSAGE=IMESSAGE+1

        KRESOL=NINT(VALUES(FIND_BUFRINDEX(05033)))
        IF(KRESOL/=IRESOL) THEN 
           IREMOVE=IREMOVE+1 
           CYCLE 
        ENDIF

        JDREPF=FIND_BUFRINDEX(31001)
        KDREPF=NINT(VALUES(JDREPF))

        IF(KDREPF/=IDREPF .AND. IDREPF>0) THEN
          CALL REPACK_DELAYED(IDREPF,IREPLEN,JDREPF)
          IREPACK=IREPACK+1 
        ENDIF

        CALL WRBUFR(IU_OUT,IRET)

      ENDDO

C     ------------------------------------------------------------------
C*          4. CLOSE FILES
C              -----------
C
      CALL PBCLOSE(IU_IN ,IRET)
      CALL PBCLOSE(IU_OUT,IRET)

      WRITE(*,*)'NUMBER OF MESSAGES:',IMESSAGE 
      WRITE(*,*)'NUMBER     REMOVED:',IREMOVE 
      WRITE(*,*)'NUMBER    REPACKED:',IREPACK 
C
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE RDBUFR(KUNIT,KERR)

      USE BUFR_DIMS

      IMPLICIT NONE

      INTEGER KUNIT, KERR
      INTEGER ISTATUS,NVDIM2,KTDEXL,KBUFH
C
C-----------------------------------------------------------------
C
      ISTATUS=0
      CALL PBBUFR(KUNIT,KBUFF,JBUFL*8,KBUFL,ISTATUS)

C     TREAT READING ERRORS
C
      KERR=0
      IF(ISTATUS==-2) STOP 'FILE HANDLING PROBLEM'
      IF(ISTATUS==-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
      IF(ISTATUS==-1) KERR=1        ! END OF FILE

      IF (KERR.NE.0) RETURN

C     DECODE DATA
C
      KBUFH=KBUFL/4+1
      CALL BUS012(KBUFH,KBUFF,NSUP,NSEC0,NSEC1,NSEC2,ISTATUS)
      IF(ISTATUS.NE.0)   KERR=3    ! DECODING ERROR

      NVDIM2=NSUP(6)
      NVDIM1=MIN(JPELEM,JPVALS/NVDIM2)

      ISTATUS=0
      CALL BUFREX(KBUFH,KBUFF,NSUP,NSEC0,NSEC1,NSEC2,NSEC3,NSEC4,
     &     NVDIM1,CNAMES,CUNITS,JPVALS,VALUES,CVALS,ISTATUS)

      IF (ISTATUS.NE.0)  KERR=3    ! DECODING ERROR

      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,ISTATUS)
C
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE WRBUFR(KUNIT,KERR)

      USE BUFR_DIMS, ONLY : KBUFF,JBUFL
      IMPLICIT NONE

      INTEGER KUNIT,KERR,KSIZE

      KSIZE=4*JBUFL
      CALL PBWRITE(KUNIT,KBUFF,KSIZE,KERR)
      IF (KERR.LT.0) THEN
         WRITE(*,*)'ERROR WRITING INTO TARGET FILE.'
         CALL ABORT()
      ENDIF

      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE REPACK_DELAYED(IDREPF_O,IREPLEN,KDREPF)

      USE BUFR_DIMS

      IMPLICIT NONE

      INTEGER :: IDREPF_O,IREPLEN,KDREPF
      INTEGER :: IDREPF_I,NVDIM_I,NVDIM_O,JPVAL_O,NCOPY
      INTEGER :: JSUBS,IADD,JADD,KERR
      INTEGER :: KK,K,KDATA(200),KDLEN
      REAL, ALLOCATABLE :: VAL_O(:)
            
      IDREPF_I=NINT(VALUES(KDREPF))

      NVDIM_I=KDREPF+IDREPF_I*IREPLEN
      NVDIM_O=KDREPF+IDREPF_O*IREPLEN

C     CREATE NEW ARRAY, WITH PRESET DEL.REP.FACTOR IDREPF_O
      JPVAL_O=NVDIM_O*NSEC3(3)
      ALLOCATE(VAL_O(JPVAL_O)) ; VAL_O(:)=RVIND

      NCOPY=MIN(NVDIM_I,NVDIM_O)
      DO JSUBS=1,NSEC3(3)
         IADD=(JSUBS-1)*NVDIM1
         JADD=(JSUBS-1)*NVDIM_O
         VAL_O(JADD+1:JADD+NCOPY)=VALUES(IADD+1:IADD+NCOPY)
         VAL_O(JADD+KDREPF)=IDREPF_O ! overwrite delayed repl. factor 	     
      ENDDO

C     RE-ENCODE
      KK=0
      DO  K=1,NSUP(5)
        IF(KTDEXP(K).EQ.31001.OR.KTDEXP(K).EQ.31002) THEN
           KK=KK+1
           KDATA(KK)=NINT(VAL_O(K))
        ENDIF
      ENDDO
      KDLEN=200  ; IF(KK.NE.0) KDLEN=KK

      CALL BUFREN(NSEC0,NSEC1,NSEC2,NSEC3,NSEC4,
     1            KTDLEN,KTDLST,KDLEN,KDATA,NVDIM_O,
     2            JPVAL_O,VAL_O,CVALS,JBUFL,KBUFF,KERR)

      DEALLOCATE(VAL_O)
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      FUNCTION FIND_BUFRINDEX(IDESCR)

      USE BUFR_DIMS, ONLY : NSUP,KTDEXP
      IMPLICIT NONE

      INTEGER :: FIND_BUFRINDEX,IDESCR,I

      FIND_BUFRINDEX=0
      DO I=1,NSUP(5)
         IF(KTDEXP(I) == IDESCR) FIND_BUFRINDEX=I
      ENDDO

      END
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

