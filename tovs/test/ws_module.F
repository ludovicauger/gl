      MODULE YOMLUN

      IMPLICIT NONE

      INTEGER, PARAMETER :: NULOUT = 0

      END MODULE YOMLUN

c=======================================================================

      MODULE DISTIO

      IMPLICIT NONE

      PRIVATE

      PUBLIC :: MRFSFILE

      CONTAINS

c=======================================================================
c---- Public routines ----
c=======================================================================

      SUBROUTINE MRFSFILE(filename1,filename2)

      character(len=*) :: filename1, filename2

      filename2 = filename1

      RETURN

      END SUBROUTINE MRFSFILE

      END MODULE DISTIO

c=======================================================================

