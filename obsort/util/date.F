      SUBROUTINE DATE(PDATE)
      implicit none
      REAL PDATE
c     
c**   Notes: This is coded in Fortran-90
c
! === END OF INTERFACE BLOCK ===
      character*8 CL_DATE
      character*8 CL_mmddyy

      call DATE_AND_TIME(DATE=CL_DATE)

      CL_mmddyy = 
     $     CL_DATE(5:6)//'/'//CL_DATE(7:8)//'/'//CL_DATE(3:4)

c--   read(CL_mmddyy,'(a8)') PDATE
      PDATE = transfer(CL_mmddyy, PDATE)

      END SUBROUTINE DATE




