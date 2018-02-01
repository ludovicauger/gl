      PROGRAM KSCAT_FILTER
C
C**** *KSCAT_FILTER*
C
C
C     PURPOSE.
C     --------
C         PREPROCESSING FOR THE Ku-Band SCATTEROMETERS: 
C                        OCEANSAT-2 / HY-2A / RapidSCAT / ScatSAT-1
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
C     Read oceansat/RapidSCAT/HSCAT/SSCAT data on slice level, 
C     regroup into wind-vector cells,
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
CC
C     MODIFICATIONS.
C     --------------
C
C          G. DE CHIARA    *ECMWF*       19/04/11
C		Modifications due to the new L2B BUFR format. Wind inversion is not performed in-house. 
C		KNMI winds are extracted from L2B products
C
C          G. DE CHIARA    *ECMWF*        02/15
C		Update to process OSCAT/RSCAT/HSCAT data with only this program
C

      USE KSCAT_WIND
      USE OSCAT_BUFR
      USE DATSTAT_SCAT
      USE PARERSCA, ONLY : JPOOCEANSAT2,JPHHY2A,JPRISS,JPOSCATSAT1

      IMPLICIT NONE
C
      REAL   ,PARAMETER :: RVIND=1E38
      INTEGER,PARAMETER 	:: NMAXOBS=20000000 ! A safeguard to prevent infinite looping
      INTEGER, DIMENSION(4):: FIND_BUFRINDEX

      CHARACTER*256     :: CINPUT,COUTPUT,CBIAS
      INTEGER           :: IU_IN ,IU_OUT, IU_BIAS, IRET
      INTEGER           :: IORB,IROW,IWVC,JWVC,IFLAG,IPOL,IANT,JANT,IPAR
      INTEGER           :: ISAT,ISUBTP,NWVC
      INTEGER		:: NBEAM,IINFO,IOUFO,IINAF,IDISAT,IOUAF
      INTEGER           :: IORB_OLD,IROW_OLD,ISAT_OLD,IFLS,COUNT,IWVQF
      INTEGER           :: IOBS,NROWS,IMAXOBS
      INTEGER		:: IBEAM(1:4)
      LOGICAL           :: LASC,LDESC,LOUTER,LINNER,LFORE,LAFT,LFLUSH
      LOGICAL           :: LEND,LOK,LBUCK,LSPBIAS
      REAL,allocatable  :: bias(:,:)

C     STATS
      TYPE(DSTAT)      :: XDAT(MXWVC,NANT,NVALS) 
      TYPE(OWIND)      :: WIND(MXWVC)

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
      LSPBIAS=.FALSE. 
      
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
            WRITE(*,*)' USAGE -- kscat_filter '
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
         WRITE(*,'(2A)')'OPEN sigma0 bias file: ',CBIAS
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
      DO IWVC=1,MXWVC ; DO IANT=1,NANT
         XDAT(IWVC,IANT,JLON)%XMOD=360.0
         XDAT(IWVC,IANT,JAZI)%XMOD=360.0
	 XDAT(IWVC,IANT,JWIDI)%XMOD=360.0 
	 XDAT(IWVC,IANT,JALON)%XMOD=360.0
      ENDDO          ; ENDDO

      IORB_OLD=-1 ; IROW_OLD=-1 ; ISAT_OLD=-1 
      LFLUSH=.TRUE. ; NROWS=0
      
      COUNT=0
      DO IOBS=1,IMAXOBS
  
      COUNT=COUNT+1
	     
       CALL OSCAT_READ_BUFR(IU_IN,LEND,LBUCK)  
          IF(LEND) THEN 
	     WRITE(*,*) 'END OF FILE - EXIT'
	     EXIT
	  ENDIF
          IF(LBUCK) THEN 
	     WRITE(*,*) 'WRONG BUFR FORMAT - EXIT'
	     EXIT
	  ENDIF
        IINFO =NINT(BVALS(JINFO,1))
	IOUFO =NINT(BVALS(JOUFO,1))
	IINAF =NINT(BVALS(JINAF,1))
	IOUAF =NINT(BVALS(JOUAF,1))
	
	IBEAM=(/IINFO,IOUFO,IINAF,IOUAF/)
	
	ISAT= NINT(BVALS(JSATID,1))
	
c   - Define subtype and number of WVC according to the satellite id
c     Oceansat-2
        IF (ISAT == JPOOCEANSAT2) THEN     
	    ISUBTP = 135 
	    NWVC   = NOWVC
c     RapidSCAT
	ELSEIF (ISAT == JPRISS) THEN 
	    ISUBTP = 138
	    NWVC   = NRWVC
c     HY-2A Scat 
	ELSEIF (ISAT == JPHHY2A) THEN   
	    ISUBTP = 138
	    NWVC   = NHWVC
c     ScatSat-1
	ELSEIF (ISAT == JPOSCATSAT1) THEN 
	    ISUBTP = 138
	    NWVC   = NSWVC	
        ELSE 
	   WRITE(*,*)'SATID NOT RECOGNIZED: ', ISAT
           CALL ABORT()
	ENDIF 
        
	
	IORB=  NINT(BVALS(JORBIT,1))
        
! Fix for BVALS too big
        IF(BVALS(JALONG,1) >1.0E9)THEN
          BVALS(JALONG,1) = 1.0E9
        ENDIF
        IROW=  NINT(BVALS(JALONG,1))
        IWVC=  NINT(BVALS(JCROSS,1))
	
	IF (COUNT==1) THEN
	   IORB_OLD=IORB
	   IROW_OLD=IROW
           ISAT_OLD=ISAT 
	ENDIF

C   -   Manage statistics
 100   CONTINUE
        IF (LFLUSH) THEN   ! Flush if required
	   DO JWVC=1,MXWVC 
              DO JANT=1,NANT 
                 DO IPAR=1,NVALS
                    CALL RESET_STAT(XDAT(JWVC,JANT,IPAR),RVIND)
                 ENDDO
              ENDDO
           ENDDO
           NROWS=NROWS+1
        ENDIF
        LFLUSH=.FALSE.	
	
C   -   Check change of row or orbit to perform the inversion 		
		
	IF (IORB.NE.IORB_OLD) LFLUSH=.TRUE. ;  IORB_OLD=IORB  
	IF (IROW.NE.IROW_OLD) LFLUSH=.TRUE. ;  IROW_OLD=IROW  
	IF (ISAT.NE.ISAT_OLD) LFLUSH=.TRUE. ;  ISAT_OLD=ISAT

        IF ((.NOT.LSPBIAS) .OR. (ISAT.NE.ISAT_OLD)) THEN
	     LSPBIAS=.FALSE.
             if (allocated(bias)) deallocate(bias)
	     allocate(bias(nwvc,spbin))
	     bias=0.
	ENDIF
	
C   -  Apply bias corection and write to BUFR output file
        IF (LFLUSH) THEN
	  CALL KWIND_BIASCORR(XDAT,WIND,ISAT,NWVC,BIAS,LSPBIAS)
	  CALL KSCAT_WRITE_BUFR(IU_OUT,ISUBTP,NWVC,XDAT,WIND)
	  GO TO 100
        ENDIF	
       
C   -  Extract data from BUFR
      
           
       DO NBEAM=1,NANT 
        IF(BVALS(JOFLAG,NBEAM) .NE. 1.7E38 )THEN
          IFLAG =NINT(BVALS(JOFLAG,NBEAM))
        ELSE
          CYCLE
        ENDIF
        IF(BVALS(JOFLS, NBEAM) .NE. 1.7E38 )THEN
          IFLS  =NINT(BVALS(JOFLS, NBEAM))
        ELSE
          CYCLE
        ENDIF
        IF(BVALS(JWVQF, NBEAM) .NE. 1.7E38 )THEN
          IWVQF =NINT(BVALS(JWVQF, NBEAM))
        ELSE
          CYCLE
        ENDIF
        IF(BVALS(JDISAT, NBEAM) .NE. 1.7E38 )THEN
          IDISAT=BVALS(JDISAT,NBEAM)
        ELSE
          CYCLE
        ENDIF
	
	CALL DECODE_OSCAT_FLAG(IFLAG,IFLS,IWVQF,IDISAT,
     +                    LOK,LASC,LDESC,IBEAM,NBEAM)
         
	IPOL=0
        IF(NBEAM==2 .OR. NBEAM==4)IPOL=1  !outer beam
        IF(NBEAM==1 .OR. NBEAM==3)IPOL=2  !inner beam
         IF(.NOT.LOK) THEN
	   CYCLE
	 ENDIF
			
C    - Update XDAT values	
		
	DO IPAR=1,NVALS
         IF ((NVALS/=JINFO) .AND. (NVALS/=JOUFO) .AND.  	 
     &      (NVALS/=JINAF) .AND. (NVALS/=JOUAF))  THEN
     	      
              IF(.NOT.LLANT(IPAR)) THEN
	         JANT=1
	         XDAT(IWVC,JANT,IPAR)%xm=BVALS(IPAR,JANT)
	      ELSE
	         JANT=NBEAM
	           XDAT(IWVC,JANT,IPAR)%xm=BVALS(IPAR,JANT)
	      ENDIF
          ENDIF	
	ENDDO
		
	XDAT(IWVC,NBEAM,JSIG)%nd=BVALS((JINFO-1)+NBEAM,1)
	XDAT(IWVC,NBEAM,JNSOL)%nd=BVALS(JNSOL,1)
	    
	ENDDO
     
      ENDDO
              
        
      IF (IOBS>IMAXOBS) THEN
         WRITE(*,*)'Maximum loop size NMAXOBS exceeded: ',IMAXOBS
         WRITE(*,*)'Increase NMAXOBS using option [ -n NMAXOBS ]'
         CALL ABORT()
      ELSE
         WRITE(*,*)"Number of Wind Vector Cells : ",IOBS-1
         WRITE(*,*)"Number Rows                 : ",NROWS

      ENDIF

      CALL WRITE_OSCAT_FLAG_STAT
      CALL KWRITE_WINDSTAT(NWVC)

C     ------------------------------------------------------------------
C*          4. CLOSE FILES
C              -----------
C
      CALL PBCLOSE(IU_IN ,IRET)
      CALL PBCLOSE(IU_OUT,IRET)

C
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
