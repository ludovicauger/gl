C     ###### spl f77
      subroutine spl2Vm1(n,nord,m,p0,p1,n1,Vm,xp,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension Vm(*)
      dimension xp(*)
      dimension iW(*)
      dimension W(*)

c Appel de spl0Rs1
      call spl0Vm1(nd,nord,m,n,p0,p1,n1,Vm,xp,W)

      return
      end
