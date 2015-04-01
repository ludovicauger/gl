cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     Hans Hersbach, ECMWF March 2010
c
      module datstat_scat
      implicit none

      type dstat
        integer   :: nd
        real*8    :: dm,ds
        real      :: xm,xs,xms(2),xmod=-1.0
      end type dstat

      end module datstat_scat
