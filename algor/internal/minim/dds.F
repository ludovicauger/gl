      subroutine dds (prosca,ctonb,ctcab,n,sscale,nm,depl,aux,jmin,jmax,&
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
      use control_vectors
      implicit none
!
!         arguments
!
      logical sscale
      integer n,nm,jmin,jmax
      REAL(KIND=8) :: precos,alpha(nm)
      type (control_vector) :: depl,diag,aux
      type (control_vector) :: ybar,sbar
      external prosca,ctonb,ctcab
!
!         variables locales
!
      integer jfin,i,j,jp
      REAL(KIND=8) :: r,ps

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DDS',0,ZHOOK_HANDLE)
      call ctonb (n,depl,aux)

      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          stop 'ystbl:dead code'
!         call ystbl (.false.,ybar,sbar,n,jp)
          ps = DOT_PRODUCT (aux,sbar)
          r=ps
          alpha(jp)=r
          aux%data = aux%data - r * ybar%data
      enddo
!
!         preconditionnement
!
      if (sscale) then
          aux%data = aux%data * precos
      else
          aux%data = aux%data * diag%data
      endif
!
!         remontee
!
      do j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          stop 'ystbl:dead code'
!         call ystbl (.false.,ybar,sbar,n,jp)
          ps = DOT_PRODUCT (aux,ybar)
          r=alpha(jp)-ps
          aux%data = aux%data + r * sbar%data
      enddo

      call ctcab (n,aux,depl)
      IF (LHOOK) CALL DR_HOOK('DDS',1,ZHOOK_HANDLE)
      endsubroutine dds
!
!-----------------------------------------------------------------------
!
