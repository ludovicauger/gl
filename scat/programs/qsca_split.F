      PROGRAM QSCA_SPLIT

!****qsca_split
!
!     PURPOSE:
!
!        Split a 25km QuikSCAT BUFR file into
!        NPE BUFR files; each of which can be input
!        to PRESCAT running on one PE.
!
!     USAGE:
!
!        % qsca_split -i infile [ -n npe -r iresol ]
!
!          INPUT :
!
!          -i infile
!               Input file name.  Must be a QSCAT 25km BUFR file (rainy or non-rainy).
!
!          -n npe
!               Number of files into which infile is to be split,
!               e.g., equal to the number of PE's that should run PRESCAT
!               Default is npe=1
!
!          -r iresol
!               Resolution (km) of the QSCA product that will be used in IFS.
!               Default is iresol=50
!
!          OUTPUT :
!
!          infile.1 ,...., infile.npe
!               The splitted BUFR data files.
!
!     METHOD:
!
!          Round-robin
!
!     REMARKS: 
!          - All output files will be opened simultaneously
!          - QSCA 25km data contains 1624 rows. Therefore
!            qsca_split will only work well for NPE <= 1624*(25/IRESOL)
!
!     Author.
!
!          Hans Hersbach    *ECMWF*      5 March 2002 
!
!     Modification : F. GUILLAUME METEO FRANCE  11/2009
!                    check for memory allocation
!     -----------------------------------------------------------------

      CHARACTER INFILE*80,OUTFILE*80, CNPE*5, CRESOL*5, SWITCH*2
      INTEGER,  ALLOCATABLE :: KUNIT(:)
      INTEGER   ISTATUS, IRETALLOC

!     -----------------------------------------------------------------
!
!**   1.  Process command line args

      INFILE='NOT_DEFINED'
      CNPE  ='1'
      CRESOL='50'

      NARG=COMMAND_ARGUMENT_COUNT()
      IF(MOD(NARG,2).EQ.0) THEN
        DO JARG=1,NARG,2
           CALL GETARG(JARG,SWITCH)
           IF(SWITCH .EQ. '-i') call getarg(jarg+1,infile)
           IF(SWITCH .EQ. '-n') call getarg(jarg+1,cnpe)
           IF(SWITCH .EQ. '-r') call getarg(jarg+1,cresol)
        ENDDO
      ENDIF

      IF (INFILE.EQ.'NOT_DEFINED') THEN
        WRITE(*,*) 'Usage -- qsca_split -i infile [ -n npe -r iresol ]'
        stop 'Improper command line usage.'
      ENDIF

!     -----------------------------------------------------------------
!
!**   2.  Open input and output BUFR filer

      ILEN=LEN_TRIM(INFILE)
      WRITE(*,*)' INPUT BUFR FILE: ',INFILE

      READ (CNPE  ,'(i5)') NPE   ; ALLOCATE(KUNIT(0:NPE),STAT=IRETALLOC)
      IF (IRETALLOC /= 0) STOP 'Cannot allocate memory for KUNIT'
      READ (CRESOL,'(i5)') IRES  ; ITHIN=IRES/25

      ISTATUS=0 ; CALL PBOPEN(KUNIT(0),INFILE,'r',ISTATUS)
      IF (ISTATUS.NE.0) CALL ABORT()
      DO IPE=1,NPE
         WRITE(CNPE,'(I5.5)')IPE ; JLEN=INT(LOG10(REAL(IPE)))
         WRITE(OUTFILE,'(3A)')INFILE(1:ILEN),".",CNPE(5-JLEN:5)
         WRITE(*,*)" OPEN OUTPUT BUFR FILE: ",OUTFILE

         CALL PBOPEN(KUNIT(IPE),OUTFILE,'w',ISTATUS)
         IF (ISTATUS.NE.0) CALL ABORT()
      ENDDO

!     -----------------------------------------------------------------
!
!**   3.  Process data

      CALL PROCESS_BUFR(KUNIT,NPE,ITHIN)

!     -----------------------------------------------------------------
!
!**   4.  Close input and output BUFR files

      DO IPE=0,NPE 
         ISTATUS=0 ; CALL PBCLOSE (KUNIT(IPE),ISTATUS)
      ENDDO

      END
