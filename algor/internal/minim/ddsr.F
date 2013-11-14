      subroutine ddsr (proscar,ctonbr,ctcabr,n,sscale,nm,depl,aux,jmin, &
     &                 jmax,precos,diag,alpha,ybar,sbar)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!----
!
!     This subroutine has the same role as ddr (computation of the
!     product H.g). It supposes however that the (y,s) pairs are not
!     stored in core memory, but on a devise chosen by the user.
!     The access to this devise is performed via the subroutine ystbl.
!
!----
!
!         arguments
!
      IMPLICIT NONE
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
      REAL(KIND=JPRB) :: ybar(n)
      REAL(KIND=JPRB) :: sbar(n)
      REAL(KIND=JPRB) :: aux(n)
      EXTERNAL :: proscar,ctonbr,ctcabr
!
!         variables locales
!
      INTEGER(KIND=JPIM) :: jfin,i,j,jp
      REAL(KIND=JPRB) :: r
      REAL(KIND=JPRB) :: ps
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DDSR',0,ZHOOK_HANDLE)
      jfin=jmax
      if (jfin.lt.jmin) jfin=jmax+nm
!
!         phase de descente
!
      do 100 j=jfin,jmin,-1
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystblr (.false.,ybar,sbar,n,jp)
          call proscar (n,depl,sbar,ps)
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
          call ctonbr (n,depl,aux)
          do 151 i=1,n
              aux(i)=aux(i)*diag(i)
  151     continue
          call ctcabr (n,aux,depl)
      endif
!
!         remontee
!
      do 200 j=jmin,jfin
          jp=j
          if (jp.gt.nm) jp=jp-nm
          call ystblr (.false.,ybar,sbar,n,jp)
          call proscar (n,depl,ybar(1),ps)
          r=alpha(jp)-ps
          do 120 i=1,n
              depl(i)=depl(i)+r*sbar(i)
120       continue
200   continue
      IF (LHOOK) CALL DR_HOOK('DDSR',1,ZHOOK_HANDLE)
      endsubroutine ddsr
!
!-----------------------------------------------------------------------
!
