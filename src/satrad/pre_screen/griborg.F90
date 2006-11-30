SUBROUTINE GRIBORG(fname,arrout,iop)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

      IMPLICIT NONE
!
!**** GRDEMO - Program to demonstrate use of GRIBEX routine.
!
!     Purpose.
!     --------
!
!     Demonstrates the use of GRIBEX to unpack GRIB-coded data.
!
!**   Interface.
!     ----------
!
!     File of GRIB-coded data in an unblocked file "sstgb".
!
!     Method.
!     -------
!
!     Reads a GRIB message from a file, decodes it, and prints sections
!     0, 1, 2, 3 and 4 of the GRIB message.
!
!     Externals.
!     ----------
!
!     GRIBEX
!     GRPRS0
!     GRPRS1
!     GRPRS2
!     GRPRS3
!     GRPRS4
!     PBOPEN
!     PBGRIB
!     PBCLOSE
!
!     Reference.
!     ----------
!
!     WMO Manual on Codes for GRIB definition.
!     WMO Publication No. 9, Volume B, for grid catalogue numbers.
!
!     ECMWF Meteorological Bulletin M1.9/4 - Accessing GRIB and BUFR data
!     (for a description of the subroutines PBOPEN, PBGRIB and PBCLOSE.)
!
!     Comments.
!     ---------
!
!     GRIBEX provides a number of other encoding and decoding options.
!
!
!     -----------------------------------------------------------------
!
!     Arrays are dimensioned to accommodate T213/N160 data volumes.
!

      REAL(KIND=JPRB)      arrout(*)  
      character*10 fname
      INTEGER(KIND=JPIM) i
      INTEGER(KIND=JPIM) JPACK, JPBYTES
      PARAMETER (JPACK=900000)
      PARAMETER (JPBYTES=4)
!                        `---> The number of bytes in an INTEGER_M
!
!     INTEGER_M arguments for GRIBEX call
      INTEGER(KIND=JPIM) KSEC0, KSEC1, KSEC2, KSEC3, KSEC4
      DIMENSION KSEC0(2)
      DIMENSION KSEC1(1024)
      DIMENSION KSEC2(1024)
      DIMENSION KSEC3(2)
      DIMENSION KSEC4(512)
!
!     Floating point arguments for GRIBEX call
      REAL(KIND=JPRB) PSEC2, PSEC3, PSEC4
      DIMENSION PSEC2(512)
      DIMENSION PSEC3(2)
!
      DIMENSION PSEC4(JPACK*5)
!
!     Array for the GRIB product
      INTEGER(KIND=JPIM) KGRIB
      DIMENSION KGRIB(JPACK)
!
      INTEGER(KIND=JPIM) FILE, JCOUNT, NUMERR, KLENG, LENOUT,KUNIT
      INTEGER(KIND=JPIM) KLENP, KRET, KWORD, LOOP
      CHARACTER *3 IOP
!
!     Open the data file
!
      if(iop(1:2).eq.'no')then
      CALL PBOPEN(KUNIT, fname, 'r', KRET)
      IF( KRET.NE.0 ) THEN
        WRITE (*, *) 'GRDEMO: Return code from PBOPEN = ',KRET
        CALL PBCLOSE(KUNIT, KRET)
        STOP 'Fault in PBOPEN'
      ENDIF
      ENDIF
!
!     Loop through GRIB products in the file.
!
      NUMERR = 0
      JCOUNT = 0
!
   50 CONTINUE
!
!       Increment count of products.
!
        JCOUNT = JCOUNT + 1
!
!       Read the GRIB-coded field into KGRIB.
!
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
!
!       Decode (unpack) entire GRIB message.
!
        KLENG = (LENOUT+JPBYTES-1)/JPBYTES
        KLENP = JPACK*5
        KRET = 1
        CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,&
                   PSEC4,KLENP,KGRIB,KLENG,KWORD,'D',KRET)
!
!       Check return code.
!
        WRITE (*,*) 'GRDEMO: GRIBEX return code = ',KRET
        IF( KRET.EQ.-6 ) WRITE (*,*) 'GRDEMO: Pseudo-grib data found.'
        IF( KRET.GT.0 ) THEN
          NUMERR = NUMERR + 1
          GO TO 50
        ENDIF
!
!       Print section 0 , 1 , 2 and 3 (if present) and 4.
!       Section 1 is the product definition section.
!       Section 2 is the grid definition section.
!       Section 3 is the bitmap section.
!       Section 4 is the data section.
!
!       CALL GRPRS0(KSEC0)
!       CALL GRPRS1(KSEC0,KSEC1)
!
!       IF( (KSEC1(5).EQ.0).OR.(KSEC1(5).EQ.64) ) THEN
!         WRITE (*,*) 'GRDEMO: No section 2 in GRIB message.'
!       ELSE
!         CALL GRPRS2(KSEC0,KSEC2,PSEC2)
!       ENDIF
!
!       IF( (KSEC1(5).EQ.0).OR.(KSEC1(5).EQ.128) ) THEN
!         WRITE (*,*) 'GRDEMO: No section 3 in GRIB message.'
!       ELSE
!         CALL GRPRS3(KSEC0,KSEC3,PSEC3)
!       ENDIF
!
!       CALL GRPRS4(KSEC0,KSEC4,PSEC4)
!
!       Print out the data values
        do i=1,KSEC4(1)
         arrout(i)=psec4(i)
        enddo

RETURN    
END SUBROUTINE GRIBORG
