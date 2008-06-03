C     ###### spl f77
      subroutine splw(m,n,z,R,U,w,Rz)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimw/impw

      dimension z(n)
      dimension R(n,n-m)
      dimension U(n-m,n-m)
      dimension Rz(n-m)
      dimension w(n-m)

      nm=n-m

c Calcul de R'*Z
      call mtxm(R,nm,z,n,Rz,1)
      if(imprim.eq.1) write(6,*) ' *** splw *** : fin de mtxm '

c Calcul de U'R'Z
      call mtxm(U,nm,Rz,nm,w,1)
      if(imprim.eq.1) write(6,*) ' *** splw *** : fin de mtxm '
      
      if(impw.eq.1)then
         call impmat(w,nm,1,1,nm,1,1,' w ')
      endif

      return
      end
