      subroutine dds (prosca,ctonb,ctcab,n,sscale,nm,depl,aux,jmin,jmax,
     &                precos,diag,alpha,ybar,sbar)
c----
c
c     This subroutine has the same role as dd (computation of the
c     product H.g). It supposes however that the (y,s) pairs are not
c     stored in core memory, but on a devise chosen by the user.
c     The access to this devise is performed via the subroutine ystbl.
c
c----
      use yom_distributed_vectors
      implicit none
c
c         arguments
c
      logical sscale
      integer n,nm,jmin,jmax        
      real precos,alpha(nm)
      type (distributed_vector) :: depl,diag,aux
      type (distributed_vector) :: ybar,sbar
      external prosca,ctonb,ctcab
c
c         variables locales
c
      integer jfin,i,j,jp
      real r,ps

      call ctonb (n,depl,aux)

      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
c
c         phase de descente
c
      do j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl (.false.,ybar,sbar,n,jp)
          ps = DOT_PRODUCT (aux,sbar)
          r=ps
          alpha(jp)=r
          aux%local(:) = aux%local(:)-r*ybar%local(:)
      enddo
c
c         preconditionnement
c
      if (sscale) then
          aux%local(:) = aux%local(:)*precos
      else
          aux%local(:) = aux%local(:)*diag%local(:)
      endif
c
c         remontee
c
      do j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl (.false.,ybar,sbar,n,jp)
          ps = DOT_PRODUCT (aux,ybar)
          r=alpha(jp)-ps
          aux%local(:) = aux%local(:)+r*sbar%local(:)
      enddo

      call ctcab (n,aux,depl)

      return
      end
c
c-----------------------------------------------------------------------
c

