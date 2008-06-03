C     ###### spl f77
      subroutine spl1Rs1(n,nord,m,p0,p1,n1,Rs,xp,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension Rs(*)
      dimension xp(*)
      dimension iW(*)
      dimension W(*)

c Appel de spl0Rs1
      call spl0Rs1(nd,nord,m,n,p0,p1,n1,Rs,xp,W)

      return
      end
