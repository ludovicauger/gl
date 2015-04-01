      subroutine update_stat(d,x)

C     AUTHOR.
C     -------
C          H. HERSBACH      *ECMWF*       
C
C     MODIFICATIONS.
C     --------------
C         G. DE CHIARA      *ECMWF*   Feb 2015
C            Extracted from DATSTAT_SCAT.F file C 

      use datstat_scat
      implicit none

      type (dstat) :: d
      real         :: x
      real*8       :: y,nil,hmod

c   - New data point w.r.t. old average
      y=hmod(x-d%dm,d%xmod,0.5) 

c   - Update stats w.r.t. new average
      d%nd= d%nd+   1
      d%dm= d%dm+   y/d%nd 
      d%ds=(d%ds+ y*y/d%nd)*(d%nd-1.0)/d%nd

c   - Post process
      nil=0.0
      d%xm    =hmod(d%dm,d%xmod,0.0)
      d%xs    =sqrt(max(nil,d%ds))
      d%xms(1)=d%xm
      d%xms(2)=d%xs

      end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      function hmod(x,xmod,xf)
      implicit none
      real*8 :: hmod,x,xm
      real   :: xmod,xf

      xm=xmod
      hmod=x ; if(xm>0.0) hmod=mod(x+ (10.+xf)*xm,xm)-xf*xm
      end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
