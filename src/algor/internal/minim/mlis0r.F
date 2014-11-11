      subroutine mlis0r (n,simulr,proscar,xn,fn,fpn,t,tmin,tmax,d,g,    &
     &                   amd,amf,imp,io,logic,nap,napmax,x,niter)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
! ----
!
!     mlis0 + minuscules + commentaires
!     + version amelioree (XII 88): interpolation cubique systematique
!       et anti-overflows
!     + declaration variables (II/89, JCG).
!     + barr is also progressively decreased (12/93, CL & JChG).
!       barmul is set to 5.
!
!     ----------------------------------------------------------------
!
!        en sortie logic =
!
!        0          descente serieuse
!        1          descente bloquee
!        4          nap > napmax
!        5          retour a l'utilisateur
!        6          fonction et gradient pas d'accord
!        < 0        contrainte implicite active
!
! ----
!
! --- arguments
!
      IMPLICIT NONE
!
      EXTERNAL :: simulr,proscar
      INTEGER(KIND=JPIM) :: n
      INTEGER(KIND=JPIM) :: imp
      INTEGER(KIND=JPIM) :: io
      INTEGER(KIND=JPIM) :: logic
      INTEGER(KIND=JPIM) :: nap
      INTEGER(KIND=JPIM) :: napmax
      INTEGER(KIND=JPIM) :: NITER
      REAL(KIND=JPRB) :: xn(n)
      REAL(KIND=JPRB) :: fn
      REAL(KIND=JPRB) :: fpn
      REAL(KIND=JPRB) :: t
      REAL(KIND=JPRB) :: tmin
      REAL(KIND=JPRB) :: tmax
      REAL(KIND=JPRB) :: d(n)
      REAL(KIND=JPRB) :: g(n)
      REAL(KIND=JPRB) :: amd
      REAL(KIND=JPRB) :: amf
      REAL(KIND=JPRB) :: x(n)
!
! --- variables locales
!
      INTEGER(KIND=JPIM) :: i,indic,indica,indicd
      REAL(KIND=JPRB) :: tesf,tesd,tg,fg,fpg,td,ta
      REAL(KIND=JPRB) :: fa,fpa,d2,f,fp,ffn,fd,fpd
      REAL(KIND=JPRB) :: z,test,barmin,barmul,barmax,barr
      REAL(KIND=JPRB) :: gauche,droite,taa
      REAL(KIND=JPRB) :: ps
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
 1000 format (/4x,9h mlis0   ,4x,4hfpn=,e10.3,4h d2=,e9.2,              &
     & 7h  tmin=,e9.2,6h tmax=,e9.2)
 1001 format (/4x,7h mlis0r,3x,"stop on tmin",8x,                       &
     &   "step",11x,"functions",5x,"derivatives")
 1002 format (4x,7h mlis0r,37x,e10.3,2e11.3)
 1003 format (4x,7h mlis0r,e14.3,2e11.3)
 1004 format (4x,7h mlis0r,37x,e10.3,7h indic=,i3)
 1005 format (4x,7h mlis0r,14x,2e18.8,e11.3)
 1006 format (4x,7h mlis0r,14x,e18.8,12h      indic=,i3)
 1007 format (/4x,7h mlis0r,10x,"tmin forced to tmax")
 1008 format (/4x,7h mlis0r,10x,"inconsistent call")
      IF (LHOOK) CALL DR_HOOK('MLIS0R',0,ZHOOK_HANDLE)
      if (n.gt.0 .and. fpn.lt.0. .and. t.gt.0.                          &
     & .and. tmax.gt.0.0_JPRB .and. amf.gt.0.0_JPRB                     &
     & .and. amd.gt.amf .and. amd.lt.1.0_JPRB) go to 5
      logic=6
      go to 999
    5 tesf=amf*fpn
      tesd=amd*fpn
      barmin=0.01_JPRB
      barmul=5.0_JPRB
      barmax=0.3_JPRB
      barr=barmin
      td=0.0_JPRB
      tg=0.0_JPRB
      fg=fn
      fpg=fpn
      ta=0.0_JPRB
      fa=fn
      fpa=fpn
      call proscar (n,d,d,ps)
      d2=ps
!
!               elimination d'un t initial ridiculement petit
!
      if (t.gt.tmin) go to 20
      t=tmin
      if (t.le.tmax) go to 20
      if (imp.gt.0) write (io,1007)
      tmin=tmax
   20 if (fn+t*fpn.lt.fn+0.9_JPRB*t*fpn) go to 30
      t=2.*t
      go to 20
   30 indica=1
      logic=0
      if (t.gt.tmax) then
          t=tmax
          logic=1
      endif
      if (imp.ge.4) write (io,1000) fpn,d2,tmin,tmax
!
!     --- nouveau x
!
      do 50 i=1,n
          x(i)=xn(i)+t*d(i)
   50 continue
!
! --- boucle
!
  100 nap=nap+1
      if(nap.gt.napmax) then
          logic=4
          fn=fg
          do 120 i=1,n
              xn(i)=xn(i)+tg*d(i)
  120     continue
          go to 999
      endif
      indic=4
!
!     --- appel simulateur
!
      call simulr(indic,n,x,f,g,niter)
      if(indic.eq.0) then
!
!         --- arret demande par l'utilisateur
!
          logic=5
          fn=f
          do 170 i=1,n
              xn(i)=x(i)
  170     continue
          go to 999
      endif
      if(indic.lt.0) then
!
!         --- les calculs n'ont pas pu etre effectues par le simulateur
!
          td=t
          indicd=indic
          logic=0
          if (imp.ge.4) write (io,1004) t,indic
          t=tg+0.1_JPRB*(td-tg)
          go to 905
      endif
!
!     --- les tests elementaires sont faits, on y va
!
      call proscar (n,d,g,ps)
      fp=ps
!
!     --- premier test de Wolfe
!
      ffn=f-fn
      if(ffn.gt.t*tesf) then
          td=t
          fd=f
          fpd=fp
          indicd=indic
          logic=0
          if(imp.ge.4) write (io,1002) t,ffn,fp
          go to 500
      endif
!
!     --- test 1 ok, donc deuxieme test de Wolfe
!
      if(imp.ge.4) write (io,1003) t,ffn,fp
      if(fp.gt.tesd) then
          logic=0
          go to 320
      endif
      if (logic.eq.0) go to 350
!
!     --- test 2 ok, donc pas serieux, on sort
!
  320 fn=f
      do 330 i=1,n
          xn(i)=x(i)
  330 continue
      go to 999
!
!
!
  350 tg=t
      fg=f
      fpg=fp
      if(td.ne.0.0_JPRB) go to 500
!
!              extrapolation
!
      taa=t
      gauche=(1.0_JPRB+barmin)*t
      droite=10.0_JPRB*t
      call ecuber (t,f,fp,ta,fa,fpa,gauche,droite)
      ta=taa
      if(t.lt.tmax) go to 900
      logic=1
      t=tmax
      go to 900
!
!              interpolation
!
  500 if(indica.le.0) then
          ta=t
          t=0.9_JPRB*tg+0.1_JPRB*td
          go to 900
      endif
      test=barr*(td-tg)
      gauche=tg+test
      droite=td-test
      taa=t
      call ecuber (t,f,fp,ta,fa,fpa,gauche,droite)
      ta=taa
      if (t.gt.gauche .and. t.lt.droite) then
          barr=max(barmin,barr/barmul)
!         barr=barmin
        else
          barr=min(barmul*barr,barmax)
      endif
!
! --- fin de boucle
!     - t peut etre bloque sur tmax
!       (venant de l'extrapolation avec logic=1)
!
  900 fa=f
      fpa=fp
  905 indica=indic
!
! --- faut-il continuer ?
!
      if (td.eq.0.0_JPRB) go to 950
      if (td-tg.lt.tmin) go to 920
!
!     --- limite de precision machine (arret de secours) ?
!
      do 910 i=1,n
          z=xn(i)+t*d(i)
          if (z.ne.xn(i).and.z.ne.x(i)) go to 950
  910 continue
!
! --- arret sur dxmin ou de secours
!
  920 logic=6
!
!     si indicd<0, derniers calculs non faits par simul
!
      if (indicd.lt.0) logic=indicd
!
!     si tg=0, xn = xn_depart,
!     sinon on prend xn=x_gauche qui fait decroitre f
!
      if (tg.eq.0.0_JPRB) go to 940
      fn=fg
      do 930 i=1,n
  930 xn(i)=xn(i)+tg*d(i)
  940 if (imp.le.0) go to 999
      write (io,1001)
      write (io,1005) tg,fg,fpg
      if (logic.eq.6) write (io,1005) td,fd,fpd
      if (logic.eq.7) write (io,1006) td,indicd
      go to 999
!
!               recopiage de x et boucle
!
  950 do 960 i=1,n
  960 x(i)=xn(i)+t*d(i)
      go to 100
  999 continue
      IF (LHOOK) CALL DR_HOOK('MLIS0R',1,ZHOOK_HANDLE)
      return
      endsubroutine mlis0r
!
!-----------------------------------------------------------------------
!
