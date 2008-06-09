C     ###### spl f77
      subroutine spl0U(nd,nord,m,n,x,G,W,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension W(7*n*n)

      external splK

      data imprim/0/

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm**2
      m7=m6+nm
      m8=m7+nm

c Calcul de DB et U
      call splU(nd,nord,m,n,x,G,W(m2:m3-1),W(m3:m4-1),W(m4:m5-1)
     $     ,W(m5:m6-1),W(m6:m7-1),W(m7:m8-1)
     $     ,splK)

c Transfert de U en W(m4)
      call mse_scopy(nm**2,W(m5),1,W(m4),1)

c Transfert de DB en W(m5)
      call mse_scopy(nm,W(m6),1,W(m5),1)

      return
      end
