      PROGRAM OSCAT_FILTER
C
C**** *OSCAT_FILTER*
C
C
C     PURPOSE.
C     --------
C         PREPROCESSING FOR OCEANSAT-2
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
C     Read oceansat data on slice level, 
C     regroup into wind-vector cells,
C     invert wind product,
C     and store into intermediate bufr file
C     which is to be processed in bufr2odb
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
C          H. HERSBACH      *ECMWF*       05/05/10
C
C
C     MODIFICATIONS.
C     --------------
C
      USE OSCAT_WIND
      USE OSCAT_BUFR
      USE DATSTAT
      IMPLICIT NONE
C
      REAL   ,PARAMETER :: RVIND=1.E38
      INTEGER,PARAMETER :: NMAXOBS=20000000 ! A safeguard to prevent infinite looping
      INTEGER           :: FIND_BUFRINDEX

      CHARACTER*256     :: CINPUT,COUTPUT,CBIAS
      INTEGER           :: IU_IN ,IU_OUT, IU_BIAS, IRET
      INTEGER           :: IORB,IROW,IWVC,JWVC,IFLAG,IPOL,IANT,JANT,IPAR
      INTEGER           :: IORB_OLD,IROW_OLD
      INTEGER           :: IOBS,NROWS,IMAXOBS
      LOGICAL           :: LASC,LDESC,LOUTER,LINNER,LFORE,LAFT,LFLUSH
      LOGICAL           :: LEND,LOK

C     STATS
      TYPE (DSTAT)      :: XDAT(NWVC,NANT,NVALS)
      TYPE(OWIND)       :: WIND(NWVC)

C     For decoding of arguments
      INTEGER           :: IOPTVAL,GETOPT
      CHARACTER*256     :: CARG
      CHARACTER         :: OPTIONS*8,COPT
      DATA OPTIONS/'i:o:n:b:'/
C
C                                                                       
C     ------------------------------------------------------------------
C*          1. CRACK OPTIONS
C              -------------
C     DEFAULT VALUES
      CINPUT="" ; COUTPUT="" ; CBIAS="" ; IMAXOBS=NMAXOBS
      
      DO
        IOPTVAL=GETOPT(OPTIONS,CARG)
        CARG=TRIM(CARG)
        COPT=CHAR(IOPTVAL)

        IF(IOPTVAL <= 0) EXIT
        IF (CARG == '' ) CYCLE
        IF (COPT == 'i') CINPUT =CARG
        IF (COPT == 'o') COUTPUT=CARG
        IF (COPT == 'b') CBIAS=CARG
        IF (COPT == 'n') READ(CARG,*)IMAXOBS
      ENDDO

C     Quality control on options
      IF ( (CINPUT=="") .OR. (COUTPUT=="") ) THEN
            WRITE(*,*)' USAGE -- oscat_filter '
     &,               ' -i infile1 .. '
     &,               ' -o outfile '
     &,               ' [-n nmaxobs, -b biasfile] '
         STOP
      ENDIF

C     ------------------------------------------------------------------
C*          2. OPEN FILES
C              ----------
C
      WRITE(*,'(2A)')'OPEN infile :',CINPUT
         IRET=0
         CALL PBOPEN(IU_IN ,CINPUT ,'R',IRET)
         IF(IRET.EQ.-1) STOP 'OPEN FAILED'
         IF(IRET.EQ.-2) STOP 'INVALID INPUT FILE NAME'
         IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'


      WRITE(*,'(2A)')'OPEN outfile:',COUTPUT
         IRET=0
         CALL PBOPEN(IU_OUT,COUTPUT,'W',IRET)
         IF(IRET.EQ.-1) STOP 'OPEN FAILED'
         IF(IRET.EQ.-2) STOP 'INVALID OUTPUT FILE NAME'
         IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'

      IF (CBIAS/="") THEN
         WRITE(*,'(2A)')'OPEN sigma0 bias file:',CBIAS
         IU_BIAS=22
         OPEN(IU_BIAS,FILE=TRIM(CBIAS),FORM='FORMATTED')
         CALL READ_SIGMA0_BIAS(IU_BIAS)
         CLOSE(IU_BIAS)
      ENDIF
C
C     ------------------------------------------------------------------
C*          3. START DECODING
C              --------------
C
      CALL INIT_OSCAT_BUFR

C   - Set periodic boundary conditions for statistics
      DO IWVC=1,NWVC ; DO IANT=1,NANT
         XDAT(IWVC,IANT,JLON)%XMOD=360.0
         XDAT(IWVC,IANT,JAZI)%XMOD=360.0
      ENDDO          ; ENDDO

      IORB_OLD=-1 ; IROW_OLD=-1 ; LFLUSH=.TRUE. ; NROWS=0
      DO IOBS=1,IMAXOBS

        CALL OSCAT_READ_BUFR(IU_IN,LEND)
          IF(LEND) EXIT

        IFLAG=NINT(BVALS(JOFLAG))
        CALL DECODE_OSCAT_FLAG(IFLAG ,LOK,
     +                         LASC  ,LDESC,
     +                         LOUTER,LINNER,
     +                         LFORE ,LAFT)

        IORB=  NINT(BVALS(JORBIT))
        IROW=1+NINT(BVALS(JALONG))
        IWVC=1+NINT(BVALS(JCROSS))

        IPOL=0
        IF(LOUTER)IPOL=1
        IF(LINNER)IPOL=2

        IANT=0
        IF(LINNER .AND. LFORE) IANT=1
        IF(LOUTER .AND. LFORE) IANT=2
        IF(LINNER .AND. LAFT ) IANT=3
        IF(LOUTER .AND. LAFT ) IANT=4

        IF(.NOT.LOK) CYCLE
C   -   Manage statistics
        IF (LFLUSH) THEN                 ! Flush if required
           DO JWVC=1,NWVC 
              DO JANT=1,NANT 
                 DO IPAR=1,NVALS
                    CALL RESET_STAT(XDAT(JWVC,JANT,IPAR),RVIND)
                 ENDDO
              ENDDO
           ENDDO
           NROWS=NROWS+1
        ENDIF
        LFLUSH=.FALSE.

        DO IPAR=1,NVALS                  ! Update
          JANT=1 ; IF(LLANT(IPAR)) JANT=IANT
          CALL UPDATE_STAT(XDAT(IWVC,JANT,IPAR),BVALS(IPAR))
        ENDDO

        IF(IORB.NE.IORB_OLD)LFLUSH=.TRUE. ; IORB_OLD=IORB
        IF(IROW.NE.IROW_OLD)LFLUSH=.TRUE. ; IROW_OLD=IROW
C   -   End statistics

C   -  Invert wind for given row and write to BUFR output file
        IF (LFLUSH) THEN
           CALL INVERT_OWIND(XDAT,WIND)
           CALL OSCAT_WRITE_BUFR(IU_OUT,XDAT,WIND)
        ENDIF

      ENDDO

      IF (IOBS>IMAXOBS) THEN
         WRITE(*,*)'Maximum loop size NMAXOBS exceeded: ',IMAXOBS
         WRITE(*,*)'Increase NMAXOBS using option [ -n NMAXOBS ]'
         CALL ABORT()
      ELSE
         WRITE(*,*)"Number of slices       : ",IOBS-1
         WRITE(*,*)"Number Rows            : ",NROWS

      ENDIF

      CALL WRITE_OSCAT_FLAG_STAT
      CALL WRITE_WINDSTAT

C     ------------------------------------------------------------------
C*          4. CLOSE FILES
C              -----------
C
      CALL PBCLOSE(IU_IN ,IRET)
      CALL PBCLOSE(IU_OUT,IRET)

C
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
