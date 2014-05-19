      PROGRAM DCONE_QC

!****qsca_split
!
!     PURPOSE:
!
!        Check data on instrument errors by looking at average dist2cone.
!
!     USAGE:
!
!        % dcone_qc -i infile -o outfile
!
!          INPUT :
!
!          -i infile
!            Input file name. Must be a QSCAT 50km BUFR file (rainy or non-rainy).
!
!          OUTPUT :
!
!          -o outfile
!            The DIST2CONE QC'd BUFR data files.
!
!     METHOD:
!
!          IF|any node: <DIST2CONE_normalized> > THRES --> Blacklist data file
!          If blacklisted: set bit 7 of WVC Quality Flag (21109)
!
!     Author.
!
!          H. Hersbach    ECMWF      MARCH 2002 
!
!     Modifications.
!          H. Hersbach    ECMWF      02/08/2007  threshold now depends on used rainflag
!

      IMPLICIT NONE

      INTEGER NNODE, NNOSWEET

      PARAMETER    ( NNODE=38, NNOSWEET=4)
      INTEGER      NDIST(NNODE),IMODE,IOUTR
      REAL         ADIST(NNODE),RMAX ,OMAX, THRES
      CHARACTER    INFILE*80,OUTFILE*80, SWITCH*2
      CHARACTER*40  STAT(2)
      CHARACTER*2     GS(2)
      LOGICAL      LSWEET(NNODE)
      INTEGER      KIN,KOUT,ISTATUS,NARG,JARG

      STAT(:)=(/"WHITELISTED","BLACKLISTED"/)
      GS(:)  =(/" <"," >"/)

      LSWEET(:)                        =.FALSE.
      LSWEET(NNOSWEET+1:NNODE-NNOSWEET)=.TRUE.

!     -----------------------------------------------------------------
!
!**   1.  Process command line args

      INFILE ='NOT_DEFINED'
      OUTFILE='NOT_DEFINED'

      NARG=COMMAND_ARGUMENT_COUNT()
      IF(MOD(NARG,2).EQ.0) THEN
        DO JARG=1,NARG,2
           CALL GETARG(JARG,SWITCH)
           IF(SWITCH .EQ. '-i') call getarg(jarg+1,infile)
           IF(SWITCH .EQ. '-o') call getarg(jarg+1,outfile)
        ENDDO
      ENDIF

      IF (INFILE.EQ.'NOT_DEFINED' .OR. OUTFILE.EQ.'NOT_DEFINED') THEN
        WRITE(*,*) 'Usage -- qcone_qc -i infile -o outfile'
        stop 'Improper command line usage.'
      ENDIF

      WRITE(*,*)' INPUT BUFR FILE: ',INFILE
      WRITE(*,*)" OPEN OUTPUT BUFR FILE: ",OUTFILE

!     -----------------------------------------------------------------
!
!**   2.  Scan BUFR file and decide to blacklist or whitelist the data

      ISTATUS=0 ; CALL PBOPEN(KIN,INFILE,'r',ISTATUS)
      IF (ISTATUS.NE.0) CALL ABORT()

      CALL SCAN_BUFR(KIN,KOUT,ADIST,THRES,NDIST,NNODE,0)

      ISTATUS=0 ; CALL PBCLOSE (KIN,ISTATUS) 
      IF(ISTATUS.NE.0) CALL ABORT()

      ADIST(:)=ADIST(:)/MAX(1,NDIST(:))
      WRITE(*,*)" " ;
      WRITE(*,*)"NODE-WISE AVERAGED NORMALIZED DISTANCES:"
      WRITE(*,'(10F7.3)')ADIST(:)
      WRITE(*,'(10I7  )')NDIST(:)

      RMAX=MAXVAL(ADIST,MASK=     LSWEET)
      OMAX=MAXVAL(ADIST,MASK=.NOT.LSWEET)
      IMODE=1; IF(RMAX.GE.THRES) IMODE=2 ! REJECT DATA WHEN IMODE=2
      IOUTR=1; IF(OMAX.GE.THRES) IOUTR=2

      WRITE(*,*)" " ;
      WRITE(*,'(A)')" *******************************************" ;

      WRITE(*,'(A,F6.3,A,F6.3,2A)')
     &         "  INSIDE SWEET ZONE, MAX DIST:",RMAX,
     &         GS(IMODE),THRES," --> DATA IS ",STAT(IMODE)

      WRITE(*,'(A,F6.3,A,F6.3)')
     &         " OUTSIDE SWEET ZONE, MAX DIST:",OMAX,
     &         GS(IOUTR),THRES

      WRITE(*,'(A)')" *******************************************" ;
      WRITE(*,*)" " ;

!     -----------------------------------------------------------------
!
!**   3.  Write data

      ISTATUS=0 ; CALL PBOPEN(KIN , INFILE,'r',ISTATUS)
      ISTATUS=0 ; CALL PBOPEN(KOUT,OUTFILE,'w',ISTATUS)
      IF (ISTATUS.NE.0) CALL ABORT()

      CALL SCAN_BUFR(KIN,KOUT,ADIST,THRES,NDIST,NNODE,IMODE)

      ISTATUS=0 ; CALL PBCLOSE (KOUT,ISTATUS)
      IF (ISTATUS.NE.0) CALL ABORT()

      END
