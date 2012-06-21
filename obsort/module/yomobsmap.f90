      MODULE yomobsmap
      implicit none

      character(len=4), parameter :: magic_omap = 'OMAP'

      integer, parameter :: hdrlen = 10
      integer header(hdrlen)

      logical bypass_vproc_checking

      END MODULE yomobsmap
