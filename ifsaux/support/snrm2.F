      real function snrm2(kn,pa,kincr)
      integer kn, kincr
      real pa((kn-1)*kincr+1)
      integer jn
      real zsum

      if (kincr.le.0) call abor1(' snrm2 : kincr .le. 0')
      zsum=0.

      do jn=1,kn
        zsum=zsum+pa((jn-1)*kincr+1)**2
      enddo

      snrm2=sqrt(zsum)
      
      end
