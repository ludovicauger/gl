C     ###### spl f77
      subroutine spl0Rs1(nd,nord,m,n,p0,p1,n1,Rs,xp,W)

      implicit real*8 (a-h,o-z)

      dimension Rs(*)
      dimension xp(*)
      dimension W(*)

c Evaluation de la fonction
      ip0=int(log(p0))
      ip1=int(log(p1))
      npi=n1/(ip1-ip0)
      npok=npi*(ip1-ip0)

      do 20 ip=ip0,ip1-1
         do 10 ipp=1,npi
            dp=1./(npi-1)
            p=exp(ip + (ipp-1)*dp)
            inp=(ip-ip0)*npi+ipp
            xp(inp)=p
            call spl0Rs(m,n,p,Rs(inp),W)
10       continue
20    continue

      do 30 ip=inp+1,n1
          xp(ip)=p
          Rs(ip)=Rs(inp)
30    continue
      
      return
      end
