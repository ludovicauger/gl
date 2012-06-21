C     ###### spl f77
      subroutine spldrs(m,n,b,w,p,drs)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      drs=0.
      do 1 inm=1,nm
         d=b(inm)+n*p
         drs=drs + w(inm)**2 * b(inm)/(d**3)
1     continue
      drs=2.*n*p*drs

      return
      end
