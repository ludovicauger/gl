      subroutine dd_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,nm,depl,   &
     &               aux,jmin,jmax,                                     &
     &               precos,diag,alpha,ybar,sbar)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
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
      LOGICAL :: sscale
      INTEGER(KIND=JPIM) :: n
      INTEGER(KIND=JPIM) :: nm
      INTEGER(KIND=JPIM) :: jmin
      INTEGER(KIND=JPIM) :: jmax
      REAL(KIND=JPRB) :: depl(n)
      REAL(KIND=JPRB) :: precos
      REAL(KIND=JPRB) :: diag(n)
      REAL(KIND=JPRB) :: alpha(nm)
      REAL(KIND=JPRB) :: ybar(n,n)
      REAL(KIND=JPRB) :: sbar(n,n)
      REAL(KIND=JPRB) :: aux(n)
      EXTERNAL :: prosca,ctonb_1dv,ctcab_1dv
!
!         variables locales
!
      INTEGER(KIND=JPIM) :: jfin,i,j,jp
      REAL(KIND=JPRB) :: r
      REAL(KIND=JPRB) :: ps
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
