      subroutine dd (prosca,ctonb,ctcab,n,sscale,nm,depl,aux,jmin,jmax, &
     &               precos,diag,alpha,ybar,sbar)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!----
!
!     calcule le produit H.g ou
!         . H est une matrice construite par la formule de bfgs inverse
!           a nm memoires a partir de la matrice diagonale diag
!           dans un espace hilbertien dont le produit scalaire
!           est donne par prosca
!           (cf. J. Nocedal, Math. of Comp. 35/151 (1980) 773-782)
!         . g est un vecteur de dimension n (en general le gradient)
!
!     la matrice diag apparait donc comme un preconditionneur diagonal
!
!     depl = g (en entree), = H g (en sortie)
!
!     la matrice H est memorisee par les vecteurs des tableaux
!     ybar, sbar et les pointeurs jmin, jmax
!
!     alpha(nm) est une zone de travail
!
!     izs(1),rzs(1),dzs(1) sont des zones de travail pour prosca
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
      type (control_vector),dimension(nm) :: ybar,sbar
      external prosca,ctonb,ctcab
!
!         variables locales
!
      integer jfin,i,j,jp
      REAL(KIND=8) :: r,ps

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DD',0,ZHOOK_HANDLE)
      call ctonb (n,depl,aux)

      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          ps = DOT_PRODUCT (aux,sbar(jp))
          r=ps
          alpha(jp)=r
          aux%data = aux%data -r * ybar(jp)%data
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
          ps = DOT_PRODUCT (aux,ybar(jp))
          r=alpha(jp)-ps
          aux%data = aux%data + r * sbar(jp)%data
      enddo

      call ctcab (n,aux,depl)
      IF (LHOOK) CALL DR_HOOK('DD',1,ZHOOK_HANDLE)
      endsubroutine dd
!
!-----------------------------------------------------------------------
!
