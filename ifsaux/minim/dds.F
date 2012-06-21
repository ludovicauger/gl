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

c
      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
c
c         phase de descente
c
      do j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl (.false.,ybar,sbar,n,jp)
          call prosca (n,depl,sbar,ps)
          r=ps
          alpha(jp)=r
          depl%local(:) = depl%local(:)-r*ybar%local(:)
      enddo
c
c         preconditionnement
c
      if (sscale) then
          depl%local(:) = depl%local(:)*precos
      else
          call ctonb (n,depl,aux)
          aux%local(:) = aux%local(:)*diag%local(:)
          call ctcab (n,aux,depl)
      endif
c
c         remontee
c
      do j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystbl (.false.,ybar,sbar,n,jp)
          call prosca (n,depl,ybar,ps)
          r=alpha(jp)-ps
          depl%local(:) = depl%local(:)+r*sbar%local(:)
      enddo
      return
      end
c
c-----------------------------------------------------------------------
c

