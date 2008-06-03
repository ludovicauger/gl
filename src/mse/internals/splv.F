C     ###### spl f77
      subroutine splV(m,n,b,w,p,Vm)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      data imprim/0/

      tr=0.
      Vm=0.
      nm=n-m
      do 1 inm=1,nm
         d=b(inm)+n*p
         tr=tr+1./d
         Vm=Vm + w(inm)**2 / d**2
1     continue
      Vm=n*Vm/tr**2

      if(imprim.eq.1)then
         write(6,1000)p,Vm
      endif

1000  format(' *** splV  *** : p = ',g15.5,' Vm = ',g15.5)

      return
      end
