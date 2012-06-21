      SUBROUTINE GRIBORG(fname,arrout,iop)

      IMPLICIT NONE
C
C**** GRDEMO - Program to demonstrate use of GRIBEX routine.
C
C     Purpose.
C     --------
C
C     Demonstrates the use of GRIBEX to unpack GRIB-coded data.
C
C**   Interface.
C     ----------
C
C     File of GRIB-coded data in an unblocked file "sstgb".
C
C     Method.
C     -------
C
C     Reads a GRIB message from a file, decodes it, and prints sections
C     0, 1, 2, 3 and 4 of the GRIB message.
C
C     Externals.
C     ----------
C
C     GRIBEX
C     GRPRS0
C     GRPRS1
C     GRPRS2
C     GRPRS3
C     GRPRS4
C     PBOPEN
C     PBGRIB
C     PBCLOSE
C
C     Reference.
C     ----------
C
C     WMO Manual on Codes for GRIB definition.
C     WMO Publication No. 9, Volume B, for grid catalogue numbers.
C
C     ECMWF Meteorological Bulletin M1.9/4 - Accessing GRIB and BUFR data
C     (for a description of the subroutines PBOPEN, PBGRIB and PBCLOSE.)
C
C     Comments.
C     ---------
C
C     GRIBEX provides a number of other encoding and decoding options.
C
C
C     -----------------------------------------------------------------
C
C     Arrays are dimensioned to accommodate T213/N160 data volumes.
C
      real      arrout(*)  
      character*10 fname
      integer i
      INTEGER JPACK, JPBYTES
      PARAMETER (JPACK=900000)
      PARAMETER (JPBYTES=4)
C                        `---> The number of bytes in an INTEGER
C
C     Integer arguments for GRIBEX call
      INTEGER KSEC0, KSEC1, KSEC2, KSEC3, KSEC4
      DIMENSION KSEC0(2)
      DIMENSION KSEC1(1024)
      DIMENSION KSEC2(1024)
      DIMENSION KSEC3(2)
      DIMENSION KSEC4(512)
C
C     Floating point arguments for GRIBEX call
      REAL PSEC2, PSEC3, PSEC4
      DIMENSION PSEC2(512)
      DIMENSION PSEC3(2)
C
      DIMENSION PSEC4(JPACK*5)
C
C     Array for the GRIB product
      INTEGER KGRIB
      DIMENSION KGRIB(JPACK)
C
      INTEGER FILE, JCOUNT, NUMERR, KLENG, LENOUT,KUNIT
      INTEGER KLENP, KRET, KWORD, LOOP
      CHARACTER *3 IOP
C
C     Open the data file
C
      if(iop(1:2).eq.'no')then
      CALL PBOPEN(KUNIT, fname, 'r', KRET)
      IF( KRET.NE.0 ) THEN
        WRITE (*, *) 'GRDEMO: Return code from PBOPEN = ',KRET
        CALL PBCLOSE(KUNIT, KRET)
        STOP 'Fault in PBOPEN'
      ENDIF
      ENDIF
C
C     Loop through GRIB products in the file.
C
      NUMERR = 0
      JCOUNT = 0
C
   50 CONTINUE
C
C       Increment count of products.
C
        JCOUNT = JCOUNT + 1
C
C       Read the GRIB-coded field into KGRIB.
C
        KLENG = JPACK*JPBYTES
        CALL PBGRIB(KUNIT, KGRIB, KLENG, LENOUT, KRET )
        IF( KRET.LT.0 ) THEN
          IF( KRET.EQ.-1 ) THEN
            WRITE  (*, *) 'GRDEMO: End of file.'
            WRITE(*,*) 'GRDEMO: Number of products =',(JCOUNT-1)
            CALL PBCLOSE(KUNIT, KRET)
            WRITE (*,*) 'GRDEMO: Number of decoding errors = ',NUMERR
            STOP 'EOF'
          ELSE
            WRITE (*, *) 'GRDEMO: Return code from PBGRIB = ',KRET
            WRITE (*, *) 'GRDEMO: after ', JCOUNT,' products.'
!           CALL PBCLOSE(KUNIT, KRET)
            STOP 'Fault in PBGRIB'
          ENDIF
        ENDIF
        WRITE (*, *) 'GRDEMO: Return length from PBGRIB = ',LENOUT
C
C       Decode (unpack) entire GRIB message.
C
        KLENG = (LENOUT+JPBYTES-1)/JPBYTES
        KLENP = JPACK*5
        KRET = 1
        CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,
     X              PSEC4,KLENP,KGRIB,KLENG,KWORD,'D',KRET)
C
C       Check return code.
C
        WRITE (*,*) 'GRDEMO: GRIBEX return code = ',KRET
        IF( KRET.EQ.-6 ) WRITE (*,*) 'GRDEMO: Pseudo-grib data found.'
        IF( KRET.GT.0 ) THEN
          NUMERR = NUMERR + 1
          GO TO 50
        ENDIF
C
C       Print section 0 , 1 , 2 and 3 (if present) and 4.
C       Section 1 is the product definition section.
C       Section 2 is the grid definition section.
C       Section 3 is the bitmap section.
C       Section 4 is the data section.
C
C       CALL GRPRS0(KSEC0)
C       CALL GRPRS1(KSEC0,KSEC1)
C
C       IF( (KSEC1(5).EQ.0).OR.(KSEC1(5).EQ.64) ) THEN
C         WRITE (*,*) 'GRDEMO: No section 2 in GRIB message.'
C       ELSE
C         CALL GRPRS2(KSEC0,KSEC2,PSEC2)
C       ENDIF
C
C       IF( (KSEC1(5).EQ.0).OR.(KSEC1(5).EQ.128) ) THEN
C         WRITE (*,*) 'GRDEMO: No section 3 in GRIB message.'
C       ELSE
C         CALL GRPRS3(KSEC0,KSEC3,PSEC3)
C       ENDIF
C
C       CALL GRPRS4(KSEC0,KSEC4,PSEC4)
C
C       Print out the data values
        do i=1,KSEC4(1)
         arrout(i)=psec4(i)
        enddo

      RETURN    
      END
