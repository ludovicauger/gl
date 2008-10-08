C     ###### spl f77
      subroutine spliE(nd,ndeg,m,iE)

      parameter (ndimma=4)

      dimension nmonv(ndimma)
      dimension iE(nd,m)

      do 10 id=1,nd
         nmonv(id)=1
         iE(id,1)=0
10    continue

      nmon=1
      nmon0=1

      do 500 id=1,ndeg
        do 100 iv=1,nd
          nmonc=0
          do 50 ip=nmonv(iv),nmon0
            nmon=nmon+1
            nmonc=nmonc+1
            do 40 im=1,nd
               if(im.eq.iv)then
                 iE(im,nmon)=iE(im,ip)+1
               else
                 iE(im,nmon)=iE(im,ip)
               endif
40          continue
50        continue
          nmonv(iv)=nmon-nmonc+1
100     continue
        nmon0=nmon
500   continue

      return
      end
      end
