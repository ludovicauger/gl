MODULE sections
!
!     Reference.
!     ----------
!
!     WMO Manual on Codes for GRIB definition.
!     WMO Publication No. 9, Volume B, for grid catalogue numbers.
!
!     Comments.
!     ---------
!
!     GRIBEX provides a number of packing/unpacking options.
!     See documentation for details.
!
!     -----------------------------------------------------------------
 
!     Arrays are dimensioned to accommodate T213/N160 data volumes.
!     JPBYTE is number of bytes per REAL
!

      INTEGER, PARAMETER :: JPACK  = 2000000
      INTEGER, PARAMETER :: JPBYTE = 4

!
!     Array for integer parameters from section 0 of GRIB message.
!
      INTEGER, PARAMETER :: KSEC0 = 2
      INTEGER :: ISEC0 (KSEC0)
      INTEGER :: OISEC0 (KSEC0)
!
!     Array for integer parameters from section 1 of GRIB message.
!
      INTEGER, PARAMETER :: KSEC1 = 1024
      INTEGER :: ISEC1(KSEC1)
      INTEGER :: OISEC1(KSEC1)
!
!     Array for integer parameters from section 2 of GRIB message.
! 
      INTEGER, PARAMETER :: KSEC2 = 1024
      INTEGER :: ISEC2(KSEC2)
      INTEGER :: OISEC2(KSEC2)
!
!     Array for integer parameters from section 3 of GRIB message.
!
      INTEGER, PARAMETER :: KSEC3 = 2
      INTEGER :: ISEC3(KSEC3)
      INTEGER :: OISEC3(KSEC3)
!
!     Array for integer parameters from section 4 of GRIB message.
!
      INTEGER, PARAMETER :: KSEC4 = 512
      INTEGER :: ISEC4(KSEC4)
      INTEGER :: OISEC4(KSEC4)
!
!     Array for real parameters from section 2 of GRIB message.
!
      INTEGER, PARAMETER :: RSEC2 = 512
      REAL :: ZSEC2 (RSEC2)
      REAL :: OZSEC2 (RSEC2)
!
!     Array for real parameters from section 3 of GRIB message.
!
      INTEGER, PARAMETER :: RSEC3 = 2
      REAL :: ZSEC3 (RSEC3)
      REAL :: OZSEC3 (RSEC3)
!
!     Array for real parameters from section 4 of GRIB message.
!     This is the binary data section and the array to hold
!     the unpacked data may need to be 4 times as long as that
!     for the packed data.
!

 CONTAINS

 !
 ! -----------------------------------------------------------------
 !

 SUBROUTINE gribinfo(zsec4)

  IMPLICIT NONE

  REAL :: zsec4(*)

  !
  !     Print section 0 , 1 , 2 and 3 (if present) and 4.
  !     Section 1 is the product definition section.
  !     Section 2 is the grid definition section.
  !     Section 3 is the bit-map section.
  !     Section 4 is the data section.
  !

  CALL GRPRS0 (ISEC0)
  CALL GRPRS1 (ISEC0, ISEC1)
  
  IF (ISEC1 (5) .EQ. 0 .OR. ISEC1 (5) .EQ. 64) THEN
     WRITE (*,*) ' GRDEMO : No section 2 in GRIB message.'
  ELSE
     CALL GRPRS2 (ISEC0, ISEC2, ZSEC2)
  ENDIF
  
  IF (ISEC1 (5) .EQ. 0 .OR. ISEC1 (5) .EQ. 128) THEN
     WRITE (*,*) ' GRDEMO : No section 3 in GRIB message.'
  ELSE
     CALL GRPRS3 (ISEC0, ISEC3, ZSEC3)
  ENDIF
  
  CALL GRPRS4 (ISEC0, ISEC4, ZSEC4)

   RETURN
  
 END SUBROUTINE gribinfo

 !
 ! -----------------------------------------------------------------
 !

 SUBROUTINE printksec

   IMPLICIT NONE

   INTEGER :: i 

   WRITE(6,*)'isec0'
   DO i=1,ksec0
      WRITE(6,*)i,isec0(i)
   ENDDO

   WRITE(6,*)'isec1'
   DO i=1,ksec1
      WRITE(6,*)i,isec1(i)
   ENDDO

   WRITE(6,*)'isec2'
   DO i=1,ksec2
      WRITE(6,*)i,isec2(i)
   ENDDO

   WRITE(6,*)'isec4'
   DO i=1,ksec4
      WRITE(6,*)i,isec4(i)
   ENDDO

   RETURN
  
 END SUBROUTINE printksec

 !
 ! -----------------------------------------------------------------
 !

END MODULE sections

