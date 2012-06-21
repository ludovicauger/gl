#if defined(NONCRAYF) || defined(T3D)
      SUBROUTINE DATE(PDATE)
      implicit none
      REAL(8) PDATE

!**   Notes: This is coded in Fortran-90

! === END OF INTERFACE BLOCK ===
      character*8 CL_DATE
      character*8 CL_mmddyy

      call DATE_AND_TIME(DATE=CL_DATE)

      CL_mmddyy = 
     &     CL_DATE(5:6)//'/'//CL_DATE(7:8)//'/'//CL_DATE(3:4)

      read(CL_mmddyy,'(a8)') PDATE
      END SUBROUTINE DATE
#else
      SUBROUTINE dummy_DATE_for_CRAY_PVP()
      print *,"dummy_DATE_for_CRAY_PVP: You shouldn't call this"
      STOP
      END SUBROUTINE dummy_DATE_for_CRAY_PVP
#endif


