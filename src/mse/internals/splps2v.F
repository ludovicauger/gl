C     ###### spl f77
      subroutine splps2v(m,n,b,w,s2,p0,p,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      eps=1.e-2
      nmax=2000

c Calcul de la valeur du s2 de Wahba pour p=infini
      call spls2vi(m,n,w,rinf)
      if(rinf.le.s2)then
         irep=-6
         p0=0.
         write(6,1000)rinf
         p=(b(n-m)**2)/b(1)
         return
      endif

      p1=0.
      niter=0

c Iterations de Newton
300   continue
      niter=niter+1
      p0=p1
      call spls2v(m,n,b,w,p0,rs)
      call splds2v(m,n,b,w,p0,drs)

      p1=p0+(s2-rs)/drs

      if(abs(p1-p0)/p0.lt.eps)then
          if(p1.ge.0.)then
             irep=0
             p=p1
             p0=p1
          else
             irep=-3
             p=0.
             p0=0.
             write(6,2000)p
          endif
          return
      else
          if(niter.eq.nmax)then
             irep=-5
             p=p1
             p0=0.
             write(6,3000)p1
             return
          else
             goto 300
          endif
      endif

1000  format(' *** splps2v *** : s2 > valeur de la fonction ',/,
     $       '                      pour p infini = ',g15.5)
2000  format(' *** splps2v *** : solution negative ',/,
     $       '               : p = ',g15.5)
3000  format(' *** splps2v *** : nombre maximal d iterations atteint ',/,
     $       '               : valeur de p atteinte : ',g15.5)

      end
