C     ###### spl f77
      subroutine sp0vpQ(m,n,p,W)

      implicit real*8 (a-h,o-z)

      common/splirn/imprn

      dimension W(7*n*n)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+n**2
      m9=m8+n**2
      call splvpQ(m,n,p,W(m2:m3-1),W(m3:m4-1),W(m4:m5-1)
     $ ,W(m5:m6-1),W(m7:m8-1),W(m8:m9-1))

c Calcul du coefficient de normalisation
      m9=m8+n**2
      m10=m9+n
      call splbvm(m,n,W(m5),W(m6),p,W(m10))
      if(imprn.eq.1)then
         print *,' *** sp0vpq *** : rn = ',W(m10)
      endif

      return
      end
