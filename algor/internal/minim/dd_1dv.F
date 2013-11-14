      subroutine dd_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,nm,depl,   &
     &               aux,jmin,jmax,                                     &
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

      implicit none
!
!         arguments
!
      logical sscale
      integer n,nm,jmin,jmax
      REAL(KIND=8) :: depl(n),precos,diag(n),alpha(nm),                 &
     &     ybar(n,n),sbar(n,n),                                         &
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
      IF (LHOOK) CALL DR_HOOK('DD_1DV',0,ZHOOK_HANDLE)
      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do 100 j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call prosca (n,depl,sbar(1,jp),ps)
          r=ps
          alpha(jp)=r
          do 20 i=1,n
              depl(i)=depl(i)-r*ybar(i,jp)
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
          call prosca (n,depl,ybar(1,jp),ps)
          r=alpha(jp)-ps
          do 120 i=1,n
              depl(i)=depl(i)+r*sbar(i,jp)
120       continue
200   continue
      IF (LHOOK) CALL DR_HOOK('DD_1DV',1,ZHOOK_HANDLE)
      endsubroutine dd_1dv
!
!-----------------------------------------------------------------------
!
