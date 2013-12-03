      subroutine m1qn3a_1dv (ksat, n1d_x, n1d_y, n1d_z, n_max,          &
     &                       knumb, kstglo,                             &
     &                       p1d_x_fg           ,                       &
     &                       p1d_x_xt           ,                       &
     &                       p1d_b_evec         ,                       &
     &                       p1d_b_eval         ,                       &
     &                       p1d_x_sigb         ,                       &
     &                       p1d_y              ,                       &
     &                       p1d_r_inv          ,                       &
     &                       xj_o               ,                       &
     &                       xj_b               ,                       &
     &                   prosca, ctonb_1dv, ctcab_1dv ,                 &
     &                   n,x,f,g,dxmin,df1,                             &
     &                   epsg,impres,io,mode,niter,nsim,inmemo,m,jmin,  &
     &                   jmax,d,gg,diag,aux,alpha,ybar,sbar, ifail)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!----
!
!     Code d'optimisation proprement dit.
!
!----
!
!     Modifications
!
!                                Modified for 1Dvar rain assimilation
!     A. Geer      4-Apr-2006    Change failure codes (ifail)
!
!     C. O'Dell   15-Jan-2007    Pass through ksat for multiple sensors extension
!
!----
!
!         arguments
!23456789012345678901234567890123456789012345678901234567890123456789012

      implicit none

      INTEGER(KIND=JPIM) :: ksat
      INTEGER(KIND=JPIM) :: n1d_x
      INTEGER(KIND=JPIM) :: n1d_y
      INTEGER(KIND=JPIM) :: n1d_z
      INTEGER(KIND=JPIM) :: n_max
      INTEGER(KIND=JPIM) :: knumb
      INTEGER(KIND=JPIM) :: kstglo
      REAL(KIND=JPRB) :: p1d_b_evec (n1d_x,n1d_x)
      REAL(KIND=JPRB) :: p1d_x_fg   (n1d_x)
      REAL(KIND=JPRB) :: p1d_b_eval (n1d_x)
      REAL(KIND=JPRB) :: p1d_x_sigb (n1d_x)
      REAL(KIND=JPRB) :: p1d_x_xt   (n1d_z)
      REAL(KIND=JPRB) :: p1d_y      (n1d_y)
      REAL(KIND=JPRB) :: p1d_r_inv  (n1d_y,n1d_y)
      REAL(KIND=JPRB) :: xj_o (0:n_max)
      REAL(KIND=JPRB) :: xj_b (0:n_max)


      LOGICAL :: inmemo
      INTEGER(KIND=JPIM) :: n
      INTEGER(KIND=JPIM) :: impres
      INTEGER(KIND=JPIM) :: io
      INTEGER(KIND=JPIM) :: mode
      INTEGER(KIND=JPIM) :: niter
      INTEGER(KIND=JPIM) :: nsim
      INTEGER(KIND=JPIM) :: m
      INTEGER(KIND=JPIM) :: jmin
      INTEGER(KIND=JPIM) :: jmax
      INTEGER(KIND=JPIM) :: ifail
      REAL(KIND=JPRB) :: x(n)
      REAL(KIND=JPRB) :: f
      REAL(KIND=JPRB) :: g(n)
      REAL(KIND=JPRB) :: dxmin
      REAL(KIND=JPRB) :: df1
      REAL(KIND=JPRB) :: epsg
      REAL(KIND=JPRB) :: d(n)
      REAL(KIND=JPRB) :: gg(n)
      REAL(KIND=JPRB) :: diag(n)
      REAL(KIND=JPRB) :: aux(n)
      REAL(KIND=JPRB) :: alpha(m)
      REAL(KIND=JPRB) :: ybar(n,n)
      REAL(KIND=JPRB) :: sbar(n,n)
      EXTERNAL :: prosca,ctonb_1dv,ctcab_1dv
!
!         variables locales
!
      LOGICAL :: sscale,cold,warm
      INTEGER(KIND=JPIM) :: i,itmax,moderl,isim,jcour,indic,iprint
      REAL(KIND=JPRB) :: r1,t,tmin,tmax,gnorm,eps1,ff,preco,precos
      REAL(KIND=JPRB) :: ys,den,dk,dk1
      REAL(KIND=JPRB) :: ps,ps2,hp0
!
!         parametres
!
      REAL(KIND=JPRB),PARAMETER :: rm1=0.0001_JPRB
      REAL(KIND=JPRB),PARAMETER :: rm2=0.9_JPRB
      REAL(KIND=JPRB),PARAMETER :: pi=3.1415927_JPRB
      REAL(KIND=JPRB) :: rmin
!
!---- initialisation
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('M1QN3A_1DV',0,ZHOOK_HANDLE)
      rmin=1.0e-20_JPRB
!
      sscale=.true.
      if (mod(mode,2).eq.0) sscale=.false.
!
      warm=.false.
      if (mode/2.eq.1) warm=.true.
      cold=.not.warm
!
      itmax=niter
      niter=0
      isim=1
      eps1=1.0_JPRB
!
      call prosca (n,g,g,ps)
      gnorm=ps
      gnorm=sqrt(gnorm)
      if (impres.ge.1) write (io,900) f,gnorm
  900 format (5x,"f         = ",e15.8                                   &
     &       /5x,"norm of g = ",e15.8)
      if (gnorm.lt.rmin) then
          mode=2
          if (impres.ge.1) write (io,901)
          goto 1000
      endif
  901 format (/" >>> m1qn3a: initial gradient is too small")
!
!     --- initialisation pour dd
!
      if (cold) then
          jmin=1
          jmax=0
      endif
      jcour=1
      if (inmemo) jcour=jmax
!
!     --- mise a l'echelle de la premiere direction de descente
!
      if (cold) then
!
!         --- use Fletcher's scaling and initialize diag to 1.
!
          precos=2.0_JPRB*df1/gnorm**2
          do 10 i=1,n
              d(i)=-g(i)*precos
              diag(i)=1.
   10     continue
          if (impres.ge.5) write(io,902) precos
  902     format (/" m1qn3a: descent direction -g: precon = ",e10.3)

      else
!
!         --- use the matrix stored in [diag and] the (y,s) pairs
!
          if (sscale) then
              call prosca (n,ybar(1,jcour),ybar(1,jcour),ps)
              precos=1.0_JPRB/ps
          endif
          do 11 i=1,n
              d(i)=-g(i)
  11      continue
          if (inmemo) then
              call dd_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,m,d,     &
     &                     aux,jmin,jmax,precos,diag,alpha,ybar,sbar)
          else
              call dds_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,m,d,    &
     &                     aux,jmin,jmax,precos,diag,alpha,ybar,sbar)
          endif
      endif
!
      if (impres.eq.3) then
          write(io,903)
          write(io,904)
      endif
      if (impres.eq.4) write(io,903)
  903 format (/1x,79("-"))
  904 format (1x)
!
!     --- initialisation pour mlis0
!
      tmax=1.0e+20_JPRB
      call prosca (n,d,g,hp0)
      if (hp0.ge.0.0_JPRB) then
          mode=7
          if (impres.ge.1) write (io,905) niter,hp0
          goto 1000
      endif
  905 format (/" >>> m1qn3 (iteration ",i2,"): "                        &
     &        /5x," the search direction d is not a ",                  &
     &         "descent direction: (g,d) = ",d12.5)
!
!     --- compute the angle (-g,d)
!
      if (warm.and.impres.ge.5) then
          call prosca (n,g,g,ps)
          ps=sqrt(ps)
          call prosca (n,d,d,ps2)
          ps2=sqrt(ps2)
          ps=hp0/ps/ps2
          ps=min(-ps,1.0_JPRB)
          ps=acos(ps)
          r1=ps
          r1=r1*180.0_JPRB/pi
          write (io,906) r1
      endif
  906 format (/" m1qn3: descent direction d: ",                         &
     &        "angle(-g,d) = ",f5.1," degrees")
!
!---- Debut de l'iteration. on cherche x(k+1) de la forme x(k) + t*d,
!     avec t > 0. On connait d.
!
!         Debut de la boucle: etiquette 100,
!         Sortie de la boucle: goto 1000.
!
100   niter=niter+1
      if (impres.lt.0) then
          if (mod(niter,-impres).eq.0) then
              indic=1
              call onedvar_simul (ksat, n1d_x, n1d_y, n1d_z, n_max,     &
     &                            knumb, kstglo,                        &
     &                            x                  ,                  &
     &                            p1d_x_fg           ,                  &
     &                            p1d_x_xt           ,                  &
     &                            p1d_b_evec         ,                  &
     &                            p1d_b_eval         ,                  &
     &                            p1d_x_sigb         ,                  &
     &                            p1d_y              ,                  &
     &                            p1d_r_inv          ,                  &
     &                            niter              ,                  &
     &                            xj_o               ,                  &
     &                            xj_b               ,                  &
     &                            g                  ,                  &
     &                            ifail)
              if (ifail /= 0)  THEN
                IF (LHOOK) CALL DR_HOOK('M1QN3A_1DV',1,ZHOOK_HANDLE)
                RETURN
              ENDIF

              f=xj_b(niter)+xj_o(niter)
              goto 100
          endif
      endif
      if (impres.ge.5) write(io,903)
      if (impres.ge.4) write(io,904)
      if (impres.ge.3) write (io,910) niter,isim,f,hp0
  910 format (" m1qn3: iter ",i3,", simul ",i3,                         &
     &        ", f=",e15.8,", h'(0)=",d12.5)
      do 101 i=1,n
          gg(i)=g(i)
101   continue
      ff=f
!
!     --- recherche lineaire et nouveau point x(k+1)
!
      if (impres.ge.5) write (io,911)
  911 format (/" m1qn3: line search")
!
!         --- calcul de tmin
!
      tmin=0.
      do 200 i=1,n
          tmin=max(tmin,abs(d(i)))
200   continue
      tmin=dxmin/tmin
      t=1.0_JPRB
      r1=hp0
!
      call mlis0_1dv (ksat, n1d_x, n1d_y, n1d_z, n_max,                 &
     &                knumb, kstglo,                                    &
     &                p1d_x_fg           ,                              &
     &                p1d_x_xt           ,                              &
     &                p1d_b_evec         ,                              &
     &                p1d_b_eval         ,                              &
     &                p1d_x_sigb         ,                              &
     &                p1d_y              ,                              &
     &                p1d_r_inv          ,                              &
     &                xj_o               ,                              &
     &                xj_b               ,                              &
     &                prosca             ,                              &
     &                n,x,f,r1,t,tmin,tmax,d,g,rm2,rm1,                 &
     &                impres,io,moderl,isim,nsim,aux,niter,             &
     &                ifail)
      if (ifail /= 0)  THEN
        IF (LHOOK) CALL DR_HOOK('M1QN3A_1DV',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
!
!         --- mlis0 renvoie les nouvelles valeurs de x, f et g
!
      if (moderl.ne.0) then
          if (moderl.lt.0) then
!
!             --- calcul impossible
!                 t, g: ou les calculs sont impossibles
!                 x, f: ceux du t_gauche (donc f <= ff)
!
              mode=moderl
          elseif (moderl.eq.1) then
!
!             --- descente bloquee sur tmax
!                 [sortie rare (!!) d'apres le code de mlis0]
!
              mode=3
              if (impres.ge.1) write(io,912) niter
  912         format (/" >>> m1qn3 (iteration ",i3,                     &
     &                "): line search blocked on tmax: ",               &
     &                "decrease the scaling")
          elseif (moderl.eq.4) then
!
!             --- nsim atteint
!                 x, f: ceux du t_gauche (donc f <= ff)
!
              mode=5
          elseif (moderl.eq.5) then
!
!             --- arret demande par l'utilisateur (indic = 0)
!                 x, f: ceux en sortie du simulateur
!
              mode=0
          elseif (moderl.eq.6) then
!
!             --- arret sur dxmin ou appel incoherent
!                 x, f: ceux du t_gauche (donc f <= ff)
!
              mode=6
          endif
          goto 1000
      endif
!
! NOTE: stopping tests are now done after having updated the matrix, so
! that update information can be stored in case of a later warm restart
!
!     --- mise a jour de la matrice
!
      if (m.gt.0) then
!
!         --- mise a jour des pointeurs
!
          jmax=jmax+1
          if (jmax.gt.m) jmax=jmax-m
          if ((cold.and.niter.gt.m).or.(warm.and.jmin.eq.jmax)) then
              jmin=jmin+1
              if (jmin.gt.m) jmin=jmin-m
          endif
          if (inmemo) jcour=jmax
!
!         --- y, s et (y,s)
!
          do 400 i=1,n
              sbar(i,jcour)=t*d(i)
              ybar(i,jcour)=g(i)-gg(i)
400       continue
          if (impres.ge.5) then
              call prosca (n,sbar(1,jcour),sbar(1,jcour),ps)
              dk1=sqrt(ps)
              if (niter.gt.1) write (io,930) dk1/dk
  930         format (/" m1qn3: convergence rate, s(k)/s(k-1) = ",      &
     &                e12.5)
              dk=dk1
          endif
          call prosca (n,ybar(1,jcour),sbar(1,jcour),ps)
          ys=ps
          if (ys.le.0.0_JPRB) then
              mode=7
              if (impres.ge.1) write (io,931) niter,ys
  931         format (/" >>> m1qn3 (iteration ",i2,                     &
     &                "): the scalar product (y,s) = ",e12.5            &
     &                /27x,"is not positive")
              goto 1000
          endif
!
!         --- ybar et sbar
!
          r1=sqrt(1.0_JPRB/ys)
          do 410 i=1,n
              sbar(i,jcour)=r1*sbar(i,jcour)
              ybar(i,jcour)=r1*ybar(i,jcour)
  410     continue
          if (.not.inmemo) call ystbl_1dv (.true.,ybar,sbar,n,jmax)
!
!         --- compute the scalar or diagonal preconditioner
!
          if (impres.ge.5) write(io,932)
  932     format (/" m1qn3: matrix update:")
!
!             --- Here is the Oren-Spedicato factor, for scalar scaling
!
          if (sscale) then
              call prosca (n,ybar(1,jcour),ybar(1,jcour),ps)
              precos=1.0_JPRB/ps
!
              if (impres.ge.5) write (io,933) precos
  933         format (5x,"Oren-Spedicato factor = ",e10.3)
!
!             --- Scale the diagonal to Rayleigh's ellipsoid.
!                 Initially (niter.eq.1) and for a cold start, this is
!                 equivalent to an Oren-Spedicato scaling of the
!                 identity matrix.
!
          else
              call ctonb_1dv (n,ybar(1,jcour),aux)
              ps=0.0_JPRB
              do 420 i=1,n
                  ps=ps+diag(i)*aux(i)*aux(i)
  420         continue
              r1=1.0_JPRB/ps
              if (impres.ge.5) then
                  write (io,934) r1
  934             format(5x,"fitting the ellipsoid: factor = ",e10.3)
              endif
              do 421 i=1,n
                  diag(i)=diag(i)*r1
  421         continue
!
!             --- update the diagonal
!                 (gg is used as an auxiliary vector)
!
              call ctonb_1dv (n,sbar(1,jcour),gg)
              ps=0.0_JPRB
              do 430 i=1,n
                  ps=ps+gg(i)*gg(i)/diag(i)
  430         continue
              den=ps
              IPRINT=0
              do 431 i=1,n
                  diag(i)=1.0_JPRB/                                     &
     &               (1.0_JPRB/diag(i)+aux(i)**2-(gg(i)/diag(i))**2/den)
                  if (diag(i).le.0.0_JPRB) then
!EA                      if (impres.ge.5) write (io,935) i,diag(i),rmin
                      diag(i)=rmin
                      IPRINT=I
                  endif
  431         continue
              IF(IPRINT.NE.0) THEN
                if (impres.ge.5) write (io,935) IPRINT,diag(IPRINT),rmin
              ENDIF
  935         format (/" >>> m1qn3-WARNING: diagonal element ",i8,      &
     &                 " is negative (",e10.3,"), reset to ",e10.3)
!
              if (impres.ge.5) then
                  ps=0.0_JPRB
                  do 440 i=1,n
                      ps=ps+diag(i)
  440             continue
                  ps=ps/n
                  preco=ps
!
                  ps2=0.0_JPRB
                  do 441 i=1,n
                      ps2=ps2+(diag(i)-ps)**2
  441             continue
                  ps2=sqrt(ps2/n)
                  write (io,936) preco,REAL(ps2,KIND=JPRB)
  936             format (5x,"updated diagonal: average value = ",e10.3,&
     &                   ", sqrt(variance) = ",e10.3)
              endif
          endif
      endif
!
!     --- tests d'arret
!
      call prosca(n,g,g,ps)
      eps1=ps
      eps1=sqrt(eps1)/gnorm
!
      if (impres.ge.5) write (io,940) eps1
  940 format (/" m1qn3: stopping criterion on g: ",e12.5)
      if (eps1.lt.epsg) then
          mode=1
          goto 1000
      endif
      if (niter.eq.itmax) then
          mode=4
          if (impres.ge.1) write (io,941) niter
  941     format (/" >>> m1qn3 (iteration ",i3,                         &
     &            "): maximal number of iterations")
          goto 1000
      endif
      if (isim.gt.nsim) then
          mode=5
          if (impres.ge.1) write (io,942) niter,isim
  942     format (/" >>> m1qn3 (iteration ",i3,"): ",i6,                &
     &            " simulations (maximal number reached)")
          goto 1000
      endif
!
!     --- calcul de la nouvelle direction de descente d = - H.g
!
      if (m.eq.0) then
          preco=2.0_JPRB*(ff-f)/(eps1*gnorm)**2
          do 500 i=1,n
              d(i)=-g(i)*preco
  500     continue
      else
          do 510 i=1,n
              d(i)=-g(i)
  510     continue
          if (inmemo) then
              call dd_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,m,d,     &
     &                 aux,jmin,jmax,precos,diag,alpha,ybar,sbar)
          else
              call dds_1dv (prosca,ctonb_1dv,ctcab_1dv,n,sscale,m,d,    &
     &                 aux,jmin,jmax,precos,diag,alpha,ybar,sbar)
          endif
      endif
!
!         --- test: la direction d est-elle de descente ?
!             hp0 sera utilise par mlis0
!
      call prosca (n,d,g,hp0)
      if (hp0.ge.0.0_JPRB) then
          mode=7
          if (impres.ge.1) write (io,905) niter,hp0
          goto 1000
      endif
      if (impres.ge.5) then
          call prosca (n,g,g,ps)
          ps=sqrt(ps)
          call prosca (n,d,d,ps2)
          ps2=sqrt(ps2)
          ps=hp0/ps/ps2
          ps=min(-ps,1.0_JPRB)
          ps=acos(ps)
          r1=ps
          r1=r1*180.0_JPRB/pi
          write (io,906) r1
      endif
!
!---- on poursuit les iterations
!
      goto 100
!
!---- retour
!
 1000 continue
      nsim=isim
      epsg=eps1
      IF (LHOOK) CALL DR_HOOK('M1QN3A_1DV',1,ZHOOK_HANDLE)
      end subroutine m1qn3a_1dv
!
!-----------------------------------------------------------------------
!
