      SUBROUTINE CLOCK(PTIME)
      implicit none
      REAL PTIME
c     
c**   Notes: This is coded in Fortran-90
c
! === END OF INTERFACE BLOCK ===
      character*10 CL_TIME
      character*8  CL_hhmmss

      call DATE_AND_TIME(TIME=CL_TIME)

      CL_hhmmss = 
     $     CL_TIME(1:2)//':'//CL_TIME(3:4)//':'//CL_TIME(5:6)

c--   read(CL_hhmmss,'(a8)') PTIME
      PTIME = transfer(CL_hhmmss, PTIME)

      END SUBROUTINE CLOCK




