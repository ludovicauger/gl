C     ###### spl f77
      subroutine splds2v(m,n,b,w,p,ds2v)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      ds2a=0.
      ds2b=0.
      do 10 inm=1,nm
         di=b(inm)+n*p
         di=1./di
         di2=di**2
         di3=di**3
         wi2=w(inm)**2
         ds2a=ds2a + di
         do 05 jnm=1,nm
            dj=b(jnm)+n*p
            dj=1./dj
            dj2=dj**2
            ds2b=ds2b + wi2*(di2*dj +n*p*(-2*di3*dj + di2*dj2))
05       continue	
10    continue
	
      ds2v=(n/(ds2a**2))*ds2b

      return
      end
