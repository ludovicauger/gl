#if defined(NONCRAYF) || defined(T3D)
      SUBROUTINE CLOCK(PTIME)
      implicit none
      REAL(8) PTIME

!**   Notes: This is coded in Fortran-90

! === END OF INTERFACE BLOCK ===
      character*10 CL_TIME
      character*8  CL_hhmmss

      call DATE_AND_TIME(TIME=CL_TIME)

      CL_hhmmss = 
     &     CL_TIME(1:2)//':'//CL_TIME(3:4)//':'//CL_TIME(5:6)

      read(CL_hhmmss,'(a8)') PTIME
      END SUBROUTINE CLOCK
#else
      SUBROUTINE dummy_CLOCK_for_CRAY_PVP()
      print *,"dummy_CLOCK_for_CRAY_PVP: You shouldn't call this"
      STOP
      END SUBROUTINE dummy_CLOCK_for_CRAY_PVP
#endif


