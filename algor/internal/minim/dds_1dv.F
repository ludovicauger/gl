      subroutine dds_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,nm,depl,  &
     &                aux,jmin,jmax,                                    &
     &                precos,diag,alpha,ybar,sbar)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!----
!
!     This subroutine has the same role as dd (computation of the
!     product H.g). It supposes however that the (y,s) pairs are not
!     stored in core memory, but on a devise chosen by the user.
!     The access to this devise is performed via the subroutine ystbl.
!
!----
      implicit none
!
!         arguments
!
      logical sscale
      integer n,nm,jmin,jmax
      REAL(KIND=8) :: depl(n),precos,diag(n),alpha(nm),                 &
     &     ybar(n),sbar(n),                                             &
     &     aux(n)
      external prosca,ctonb_1dv,ctcab_1dv
!
!         variables locales
!
      integer jfin,i,j,jp
      REAL(KIND=8) :: r
      REAL(KIND=8) :: ps
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DDS_1DV',0,ZHOOK_HANDLE)
      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do 100 j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl_1dv (.false.,ybar,sbar,n,jp)
          call prosca  (n,depl,sbar,ps)
          r=ps
          alpha(jp)=r
          do 20 i=1,n
              depl(i)=depl(i)-r*ybar(i)
20        continue
100   continue
!
!         preconditionnement
!
      if (sscale) then
          do 150 i=1,n
              depl(i)=depl(i)*precos
  150     continue
      else
          call ctonb_1dv (n,depl,aux)
          do 151 i=1,n
              aux(i)=aux(i)*diag(i)
  151     continue
          call ctcab_1dv (n,aux,depl)
      endif
!
!         remontee
!
      do 200 j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl_1dv (.false.,ybar,sbar,n,jp)
          call prosca (n,depl,ybar(1),ps)
          r=alpha(jp)-ps
          do 120 i=1,n
              depl(i)=depl(i)+r*sbar(i)
120       continue
200   continue
      IF (LHOOK) CALL DR_HOOK('DDS_1DV',1,ZHOOK_HANDLE)
      endsubroutine dds_1dv
!
!-----------------------------------------------------------------------
!
