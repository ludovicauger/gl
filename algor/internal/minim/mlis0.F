      subroutine mlis0 (n,simul,prosca,xn,fn,fpn,t,tmin,tmax,d,g,       &
     &                  amd,amf,imp,io,logic,nap,napmax,x,niter,ztemp)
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
      use control_vectors
      implicit none
!
! --- arguments
!
      EXTERNAL :: simul,prosca
      INTEGER(KIND=JPIM) :: n
      INTEGER(KIND=JPIM) :: imp
      INTEGER(KIND=JPIM) :: io
      INTEGER(KIND=JPIM) :: logic
      INTEGER(KIND=JPIM) :: nap
      INTEGER(KIND=JPIM) :: napmax
      INTEGER(KIND=JPIM) :: niter
      REAL(KIND=JPRB) :: fn
      REAL(KIND=JPRB) :: fpn
      REAL(KIND=JPRB) :: t
      REAL(KIND=JPRB) :: tmin
      REAL(KIND=JPRB) :: tmax
      REAL(KIND=JPRB) :: amd
      REAL(KIND=JPRB) :: amf
      type (control_vector) :: xn
      type (control_vector) :: d
      type (control_vector) :: g
      type (control_vector) :: x
!
! --- variables locales
!
      INTEGER(KIND=JPIM) :: i,indic,indica,indicd
      REAL(KIND=JPRB) :: tesf,tesd,tg,fg,fpg,td,ta
      REAL(KIND=JPRB) :: fa,fpa,d2,f,fp,ffn,fd,fpd
      REAL(KIND=JPRB) :: z,test,barmin,barmul,barmax,barr
      REAL(KIND=JPRB) :: gauche,droite,taa,ps,zmaxp
      type (control_vector) :: ztemp

!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('MLIS0',0,ZHOOK_HANDLE)
      if (.not.(n.gt.0 .and. fpn.lt.0.0_JPRB .and. t.gt.0.0_JPRB        &
     & .and. tmax.gt.0.0_JPRB .and. amf.gt.0.0_JPRB                     &
     & .and. amd.gt.amf .and. amd.lt.1.0_JPRB)) then
        logic=6
        goto 999
      endif

      tesf=amf*fpn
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
      call prosca (n,d,d,ps)
      d2=ps
!
!               elimination d'un t initial ridiculement petit
!
      if(t.le.tmin) then
        t=tmin
        if(t.gt.tmax) then
          if (imp.gt.0) write (io,1007)
          tmin=tmax
        endif
      endif

      do
        if (fn+t*fpn.lt.fn+0.9_JPRB*t*fpn) exit
        t=2.0_JPRB*t
      enddo

      indica=1
      logic=0
      if (t.gt.tmax) then
          t=tmax
          logic=1
      endif
      if (imp.ge.4) write (io,1000) fpn,d2,tmin,tmax
!
!     --- nouveau x
!
      x%data = xn%data + t * d%data
!
! --- boucle
!
      boucle:do
      nap=nap+1
      if(nap.gt.napmax) then
          logic=4
          fn=fg
          xn%data = xn%data + tg * d%data
          exit
      endif
      indic=4
!
!     --- appel simulateur
!
      call simul(indic,n,x,f,g,niter)
      if(indic.eq.0) then
!
!         --- arret demande par l'utilisateur
!
          logic=5
          fn=f
          xn = x
         exit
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
      call prosca (n,d,g,ps)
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
  320 continue
      fn=f
      xn =x
      exit
!
!
!
  350 continue
      tg=t
      fg=f
      fpg=fp
      if(td.eq.0.) then
!
!              extrapolation
!
        taa=t
        gauche=(1.0_JPRB+barmin)*t
        droite=10.0_JPRB*t
        call ecube (t,f,fp,ta,fa,fpa,gauche,droite)
        ta=taa
        if(t.ge.tmax) then
          logic=1
          t=tmax
        endif
        go to 900
      endif
!
!              interpolation
!
 500  continue
      if(indica.le.0) then
          ta=t
          t=0.9_JPRB*tg+0.1_JPRB*td
      else
        test=barr*(td-tg)
        gauche=tg+test
        droite=td-test
        taa=t
        call ecube (t,f,fp,ta,fa,fpa,gauche,droite)
        ta=taa
        if (t.gt.gauche .and. t.lt.droite) then
          barr=max(barmin,barr/barmul)
!         barr=barmin
        else
          barr=min(barmul*barr,barmax)
        endif
      endif
!
! --- fin de boucle
!     - t peut etre bloque sur tmax
!       (venant de l'extrapolation avec logic=1)
!
  900 continue
      fa=f
      fpa=fp
  905 continue
      indica=indic
!
! --- faut-il continuer ?
!
      if (td.ne.0.0_JPRB) then
      if (td-tg.ge.tmin) then
!
!     --- limite de precision machine (arret de secours) ?
!
      ztemp=0.0_JPRB
!OCL NOALIAS
      do i=1,d%nsizel
          z=xn%data(i)+t*d%data(i)
          ztemp%data(i)=max(abs(z-xn%data(i)),abs(z-x%data(i)))
      enddo
      zmaxp=maxval(ztemp)

      if(zmaxp.ne.0.) go to 950
!
! --- arret sur dxmin ou de secours
!
      endif
      logic=6
!
!     si indicd<0, derniers calculs non faits par simul
!
      if (indicd.lt.0) logic=indicd
!
!     si tg=0, xn = xn_depart,
!     sinon on prend xn=x_gauche qui fait decroitre f
!
      if (tg.ne.0.0_JPRB) then
      fn=fg
      xn%data = xn%data + tg * d%data

      endif
      if (imp.le.0) exit
      write (io,1001)
      write (io,1005) tg,fg,fpg
      if (logic.eq.6) write (io,1005) td,fd,fpd
      if (logic.eq.7) write (io,1006) td,indicd
      exit
!
!               recopiage de x et boucle
!
      endif
  950 continue
      x%data = xn%data + t * d%data

      enddo boucle

  999 continue
      IF (LHOOK) CALL DR_HOOK('MLIS0',1,ZHOOK_HANDLE)
      return

 1000 format (/4x," mlis0   ",4x,"fpn=",e10.3," d2=",e9.2,              &
     & "  tmin=",e9.2," tmax=",e9.2)
 1001 format (/4x," mlis0",3x,"stop on tmin",8x,                        &
     &   "step",11x,"functions",5x,"derivatives")
 1002 format (4x," mlis0",37x,e10.3,2e11.3)
 1003 format (4x," mlis0",e14.3,2e11.3)
 1004 format (4x," mlis0",37x,e10.3," indic=",i3)
 1005 format (4x," mlis0",14x,2e18.8,e11.3)
 1006 format (4x," mlis0",14x,e18.8,"      indic=",i3)
 1007 format (/4x," mlis0",10x,"tmin forced to tmax")
 1008 format (/4x," mlis0",10x,"inconsistent call")

      endsubroutine mlis0
!
!-----------------------------------------------------------------------
!
