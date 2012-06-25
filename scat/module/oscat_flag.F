      MODULE OSCAT_FLAG
C
C**** *OSCAT_FLAG*
C
C     AUTHOR.
C     -------
C          H. HERSBACH      *ECMWF*       05/05/10
C
C     MODIFICATIONS.
C     --------------
C         G. DE CHIARA      *ECMWF*       19/04/11
C            Cheks based on the KNMI Quality flags
C 
C 
      IMPLICIT NONE

      INTEGER, PARAMETER :: NBFLAG = 15
      INTEGER            :: ISFLAG(0:NBFLAG,3)=0, COUNTLAND
      CHARACTER*60       :: AAFLAG(0:NBFLAG)

      DATA AAFLAG/
     + "-   Regardless of any flag- - - - - - - - - - - - - - - - >",
     + "01: Ascending orbit                                        ", 
     + "02: Descending orbit- - - - - - - - - - - - - - - - - - - >",
     + "03: Outer antenna beam                                     ",
     + "04: Inner antenna beam- - - - - - - - - - - - - - - - - - >",
     + "05: Sigma-0 cell forward of spacecraft                     ",
     + "06: Sigma-0 cell aft of spacecraft- - - - - - - - - - - - >",
     + "07: Sigma-0 is negative                                    ",
     + "08  Sigma-0 is positive - - - - - - - - - - - - - - - - - >",
     + "09: KNMI Ice                                               ",                ",
     + "10: KNMI Land - - - - - - - - - - - - - - - - - - - - - - >",
     + "11: Monitoring Flag                                        ",
     + "12: Monitoring Value- - - - - - - - - - - - - - - - - - - >",
     + "13: Variational QC is set                                  ",
     + "14: Wind Vector Cell Quality Flag is set - Wind not OK- - >",
     + "15: Wind Vector Cell Quality Flag is not set - Wind OK     "/
          
     
      END MODULE OSCAT_FLAG

C -------------------------------------------------------------------

      SUBROUTINE DECODE_OSCAT_FLAG(IFLAG ,IFLS, IWVQF, IDISAT,
     +				   LOK,LASC,LDESC,IBEAM,NBEAM)

      USE OSCAT_FLAG  
      IMPLICIT NONE

      LOGICAL :: LASC,LDESC,LOUTER,LINNER,LFORE,LAFT,LOK
      INTEGER :: IFLAG,IDISAT,I,IFLS,IWVQF,NBEAM,KK
      INTEGER,DIMENSION(4)	:: IBEAM
      LOGICAL :: LOCFLAG(NBFLAG)
      
      LOCFLAG(1:NBFLAG)=.FALSE. 
      LOK=.TRUE.
      COUNTLAND=0
      
                           
C   -  Pass identification
      IF (IDISAT > 270) LOCFLAG(1)=.TRUE. 
      IF (IDISAT <= 270) LOCFLAG(2)=.TRUE. 
      
C   - Antenna identification   
        	 
         IF (NBEAM==1) THEN
	 	LOCFLAG(4)=.TRUE. ; LOCFLAG(5)=.TRUE. 
	 ENDIF
	 IF (NBEAM==2) THEN
	 	LOCFLAG(3)=.TRUE. ; LOCFLAG(5)=.TRUE. 
	 ENDIF
	 IF (NBEAM==3) THEN
	 	LOCFLAG(4)=.TRUE. ; LOCFLAG(6)=.TRUE. 
	 ENDIF
	 IF (NBEAM==4) THEN 
	 	LOCFLAG(3)=.TRUE. ; LOCFLAG(6)=.TRUE. 
	 ENDIF
       	 
    
     
C   - Sigma nought sign   
                 
      IF(     BTEST(IFLAG, 11-1)) THEN 
      	LOCFLAG(7)=.TRUE. ! Sigma nought is negative
      ELSE      
        LOCFLAG(8)=.TRUE. ! Sigma nought is positive 
      ENDIF
            
  
C   - Check Wind Vector Cell Quality Flag   	    
      !WRITE(*,*) 'WVQF ', IWVQF
      
      IF(     BTEST(IWVQF, 7)) THEN 
      	LOCFLAG(9)=.TRUE. ! KNMI Ice Flag Set
      ENDIF
      
      IF(     BTEST(IWVQF, 8)) THEN 
      	LOCFLAG(10)=.TRUE. ! KNMI Land Flag Set
        !WRITE(*,*) 'KNMI LAND FLAG'
	LOK=.FALSE.
      ENDIF
     
      IF(     BTEST(IWVQF, 12)) THEN 
      	LOCFLAG(11)=.TRUE. ! KNMI Monitoring Flag
	!WRITE(*,*) 'KNMI Mon flag set'
	LOK=.FALSE.
      ENDIF
      	      
      IF(     BTEST(IWVQF, 11)) THEN 
      	LOCFLAG(12)=.TRUE. ! KNMI Monitoring Value
        !WRITE(*,*) 'KNMI Mon Value set'
	LOK=.FALSE.
      ENDIF
     
      IF(     BTEST(IWVQF, 9)) THEN 
      	LOCFLAG(13)=.TRUE. ! KNMI Monitoring Flag
	!WRITE(*,*) 'KNMI Variational QC set'
	LOK=.FALSE.
      ENDIF
           
      IF(     BTEST(IWVQF, 10)) THEN 
      	LOCFLAG(14)=.TRUE. ! Wind Vector Cell QF set
	LOK=.FALSE.; 
	!WRITE(*,*) ' WIND VECTOR NOT OK ' 
      ELSE      
        LOCFLAG(15)=.TRUE. ! Wind Vector Cell QF not set 
      ENDIF    
                	    
      
C   - Some other QC
      IF (LOCFLAG(1) .EQV. LOCFLAG(2)) THEN
      	 LOK=.FALSE. ; WRITE(*,*) ' Inconsistency 1' 
      ENDIF
            
      IF(LOCFLAG(3) .EQV. LOCFLAG(4)) THEN
      	 LOK=.FALSE. ; WRITE(*,*) ' Inconsistency 1' 
      ENDIF
      
      IF(LOCFLAG(5) .EQV. LOCFLAG(6)) THEN
      	 LOK=.FALSE. ; WRITE(*,*) ' Inconsistency 1' 
      ENDIF 
      
   
C   - Update general statistics

                   ISFLAG(0,1)=ISFLAG(0,1)+1
      IF(     LOK) ISFLAG(0,2)=ISFLAG(0,2)+1
      IF(.NOT.LOK) ISFLAG(0,3)=ISFLAG(0,3)+1

      DO I=1,NBFLAG
         IF (LOCFLAG(I)) THEN
                         ISFLAG(I,1)=ISFLAG(I,1)+1
            IF(     LOK) ISFLAG(I,2)=ISFLAG(I,2)+1
            IF(.NOT.LOK) ISFLAG(I,3)=ISFLAG(I,3)+1
         ENDIF
      ENDDO

      END
	


C -------------------------------------------------------------------

      SUBROUTINE WRITE_OSCAT_FLAG_STAT

      USE OSCAT_FLAG
      IMPLICIT NONE

      INTEGER :: I

      WRITE(*,'(86A1)')("-",I=1,86)
      WRITE(*,'(A60,A2,3A8)')"Oceansat-2 quality flag statistics",
     +                       ": ","ALL","QC OK","NOT OK"
      DO I=0,NBFLAG
         WRITE(*,'(A60,A2,3I8)')AAFLAG(I),": ",ISFLAG(I,1:3)
      ENDDO
      WRITE(*,'(86A1)')("-",I=1,86)
      END
