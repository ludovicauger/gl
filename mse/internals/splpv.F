C     ###### spl f77
      subroutine splpV(m,n,b,w,p0,p,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      data eps/1.e-100/
      data epsr/1.e-2/
      data nmax/20/
      data imprim/0/

* Calcul de Vm'(0) . Si Vm'(0) > 0 alors popt = 0.
      call spldV(m,n,b,w,0.,dVm)
      if(dVm.gt.0.)then
         irep=0
         p=0.
         return
      endif

* Recherche du point de depart p0 de l'iteration de Newton
      nm=n-m
      iflag=0
100   continue
      if(p0.eq.0.)then
         iflag=1
         p0=b(1)/n
         niter=0
200      continue
         niter=niter+1
         if(imprim.eq.1) write(6,900)p0
         call spld2V(m,n,b,w,p0,d2Vm)
         if(d2Vm.gt.0.)goto 250
         p0=p0*10.
         if(niter.lt.nmax)goto 200
            irep=-1
            p0=0.
            p=0.
            write(6,1000)
            return
       endif

250   continue
         niter=0
         p1=p0

300   continue
         niter=niter+1
         p0=p1
         call spldV(m,n,b,w,p0,dVm)
         call spld2V(m,n,b,w,p0,d2Vm)

         if(imprim.eq.1) write(6,906)niter,p0,dVm,d2Vm

         if(abs(d2Vm).lt.eps)then
            p0=0.
            if(iflag.eq.0)goto 100
            irep=-2
            p=p0
            write(6,2000)
            return
         endif

         p1=p0 - dVm/d2Vm

         if(imprim.eq.1) write(6,905)p1
         
         if(abs(p1-p0)/p0.lt.epsr)then
            if(p1.lt.0.)then
               p0=0.
               if(iflag.eq.0)goto 100
               irep=-3
               p=0.
               write(6,3000)p1
            else
               if(d2Vm.ge.0.)then
                  irep=0
                  p=p1
                  p0=p1
               else
                  p0=0.
                  if(iflag.eq.0)goto 100
                  irep=-4
                  p=0.
                  write(6,4000)p1
               endif
            endif
            return
         else
            if(niter.eq.nmax)then
               p0=0.
               if(iflag.eq.0)goto 100
               irep=-5
               p=p1
               write(6,5000)p1
               return
            else
               goto 300
            endif
            
         endif

 900  format(' *** splpv *** : p0 = ',g15.5)
 905  format(' *** splpv *** : p1 = ',g15.5)
 906  format(' *** splpv *** : niter = ',i3,' p = ',g15.5,' dVm = ',
     $ g15.5,' d2Vm = ',g15.5)
1000  format(' *** splpv *** : pas de minimum : d2Vm < 0 partout ')
2000  format(' *** splpv *** : passage par d2Vm = 0')
3000  format(' *** splpv *** : solution negative ',/,
     $       '              : p = ',g15.5)
4000  format(' *** splpv *** : maximum de Vm ',/,
     $       '              : p = ',g15.5)
5000  format(' *** splpv *** : nombre maximal d iterations atteint ',/,
     $       '              : valeur de p atteinte : ',g15.5)

      end
