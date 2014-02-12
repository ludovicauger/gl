      subroutine m1qn3a (simul,prosca,ctonb,ctcab,n,x,f,g,dxmin,df1,    &
     &                   epsg,impres,io,mode,niter,nsim,inmemo,m,jmin,  &
     &                   jmax,d,gg,diag,aux,alpha,ybar,sbar)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!----
!
!     Code d'optimisation proprement dit.
!
!----
      use control_vectors
      implicit none
!
!         arguments
!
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
      INTEGER(KIND=JPIM) :: iprint
      REAL(KIND=JPRB) :: f
      REAL(KIND=JPRB) :: dxmin
      REAL(KIND=JPRB) :: df1
      REAL(KIND=JPRB) :: epsg
      REAL(KIND=JPRB) :: alpha(m)
      EXTERNAL :: simul,prosca,ctonb,ctcab
      type (control_vector) :: x
      type (control_vector) :: g
      type (control_vector) :: d
      type (control_vector) :: gg
      type (control_vector) :: diag
      type (control_vector) :: aux
      type (control_vector),dimension(m) :: ybar
      type (control_vector),dimension(m) :: sbar
!
!         variables locales
!
      LOGICAL :: sscale,cold,warm
      INTEGER(KIND=JPIM) :: i,itmax,moderl,isim,jcour,indic
      REAL(KIND=JPRB) :: r1,t,tmin,tmax,gnorm,eps1,ff
      REAL(KIND=JPRB) :: preco,precos,ys,den,dk,dk1
      REAL(KIND=JPRB) :: ps,ps2,hp0
      type (control_vector) :: ztemp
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
      IF (LHOOK) CALL DR_HOOK('M1QN3A',0,ZHOOK_HANDLE)
      call allocate_ctlvec(ztemp,x)
      rmin=1.e-20_JPRB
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

      gnorm=sqrt(ps)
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
          d%data  = -g%data * precos
          diag = 1.0_JPRB
!
          if (impres.ge.5) write(io,902) precos
  902     format (/" m1qn3a: descent direction -g: precon = ",e10.3)
      else
!
!         --- use the matrix stored in [diag and] the (y,s) pairs
!
          if (sscale) then
              ps = DOT_PRODUCT (ybar(jcour),ybar(jcour))
              precos=1.0_JPRB/ps
          endif
          d%data = -g%data
          if (inmemo) then
              call dd (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax,   &
     &                 precos,diag,alpha,ybar,sbar)
          else
              call dds (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax,  &
     &                  precos,diag,alpha,ybar(1),sbar(1))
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
      tmax=1.e+20_JPRB
      call prosca (n,d,g,hp0)
      if (hp0.ge.0.0) then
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
          ps=min(-ps,1.0)
          ps=acos(ps)
          r1=ps
          r1=r1*180.0_JPRB/pi
          write (io,906) r1
      endif
  906 format (/" m1qn3: descent direction d: ",                         &
     &        "angle(-g,d) = ",f5.1," degrees")

!---- Initialize run-time predictor

      call predict_runtime (0,itmax,eps1,epsg)
!
!---- Debut de l'iteration. on cherche x(k+1) de la forme x(k) + t*d,
!     avec t > 0. On connait d.
!
!         Debut de la boucle: etiquette 100,
!         Sortie de la boucle: goto 1000.
!

      iter_loop:do

      niter=niter+1
      if (impres.lt.0) then
          if (mod(niter,-impres).eq.0) then
              indic=1
              call simul (indic,n,x,f,g,niter)
              cycle
          endif
      endif
      if (impres.ge.5) write(io,903)
      if (impres.ge.4) write(io,904)
      if (impres.ge.3) write (io,910) niter,isim,f,hp0
  910 format (" m1qn3: iter ",i3,", simul ",i3,                         &
     &        ", f=",e15.8,", h'(0)=",d12.5)

      gg = g
      ff=f
!
!     --- recherche lineaire et nouveau point x(k+1)
!
      if (impres.ge.5) write (io,911)
  911 format (/" m1qn3: line search")
!
!         --- calcul de tmin
!
      ztemp%data=abs(d%data)
      tmin=maxval(ztemp)
      tmin=dxmin/tmin
      t=1.
      r1=hp0
!
      call mlis0 (n,simul,prosca,x,f,r1,t,tmin,tmax,d,g,rm2,rm1,        &
     &           impres,io,moderl,isim,nsim,aux,niter,ztemp)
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
          exit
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
          ztemp%data = t * d%data
          call ctonb (n,ztemp,sbar(jcour))

          ztemp%data = g%data - gg%data
          call ctonb (n,ztemp,ybar(jcour))

          if (impres.ge.5) then
              ps = DOT_PRODUCT (sbar(jcour),sbar(jcour))
              dk1=sqrt(ps)
              if (niter.gt.1) write (io,930) dk1/dk
  930         format (/" m1qn3: convergence rate, s(k)/s(k-1) = ",      &
     &                e12.5)
              dk=dk1
          endif
          ps = DOT_PRODUCT (ybar(jcour),sbar(jcour))
          ys=ps
          if (ys.le.0.0_JPRB) then
              mode=7
              if (impres.ge.1) write (io,931) niter,ys
  931         format (/" >>> m1qn3 (iteration ",i2,                     &
     &                "): the scalar product (y,s) = ",e12.5            &
     &                /27x,"is not positive")
              exit
          endif
!
!         --- ybar et sbar
!
          r1=sqrt(1.0_JPRB/ys)
          sbar(jcour)%data = r1 * sbar(jcour)%data
          ybar(jcour)%data = r1 * ybar(jcour)%data
          if (.not.inmemo) stop 'ystbl:dead code'
!         if (.not.inmemo) call ystbl (.true.,ybar,sbar,n,jmax)
!
!         --- compute the scalar or diagonal preconditioner
!
          if (impres.ge.5) write(io,932)
  932     format (/" m1qn3: matrix update:")
!
!             --- Here is the Oren-Spedicato factor, for scalar scaling
!
          if (sscale) then
              ps = DOT_PRODUCT (ybar(jcour),ybar(jcour))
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
              aux = ybar(jcour)
              ps=0.0_JPRB
              ztemp%data = aux%data ** 2
              ps = dot_product(diag,ztemp)
              r1=1.0_JPRB/ps
              if (impres.ge.5) then
                  write (io,934) r1
  934             format(5x,"fitting the ellipsoid: factor = ",e10.3)
              endif
              diag%data = diag%data * r1
!
!             --- update the diagonal
!                 (gg is used as an auxiliary vector)
!
              gg = sbar(jcour)
              ps=0.0_JPRB
              ztemp%data = gg%data / diag%data
              ps = dot_product(gg,ztemp)
              den=ps
              IPRINT=0

!OCL NOALIAS
              do i=1,diag%nsizel
                  diag%data(i)=1./                                      &
     &            (1./diag%data(i)+aux%data(i)**2                       &
     &           -(gg%data(i)/diag%data(i))**2/den)
                  if (diag%data(i).le.0.0_JPRB) then
                      diag%data(i)=rmin
                      IPRINT=I
                  endif
              enddo
              IF(IPRINT.NE.0) THEN
                if (impres.ge.5) write (io,935) IPRINT,                 &
     &           diag%data(IPRINT),rmin
              ENDIF

  935         format (/" >>> m1qn3-WARNING: diagonal element ",i8,      &
     &                 " is negative (",e10.3,"), reset to ",e10.3)
!
              if (impres.ge.5) then
                  ps = sum(diag)
                  ps=ps/n
                  preco=ps
!
                  ztemp%data=(diag%data-ps)**2
                  ps2=sum(ztemp)
                  ps2=sqrt(ps2/n)
                  write (io,936) preco,ps2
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
          exit
      endif
      if (niter.eq.itmax) then
          mode=4
          if (impres.ge.1) write (io,941) niter
  941     format (/" >>> m1qn3 (iteration ",i3,                         &
     &            "): maximal number of iterations")
          exit
      endif
      if (isim.gt.nsim) then
          mode=5
          if (impres.ge.1) write (io,942) niter,isim
  942     format (/" >>> m1qn3 (iteration ",i3,"): ",i6,                &
     &            " simulations (maximal number reached)")
          exit
      endif
!
!     --- calcul de la nouvelle direction de descente d = - H.g
!
      if (m.eq.0) then
          preco=2.0_JPRB*(ff-f)/(eps1*gnorm)**2
          d%data = -g%data * preco
      else
          d%data = -g%data
          if (inmemo) then
              call dd (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax,   &
     &                 precos,diag,alpha,ybar,sbar)
          else
              call dds (prosca,ctonb,ctcab,n,sscale,m,d,aux,jmin,jmax,  &
     &                  precos,diag,alpha,ybar(1),sbar(1))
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
          exit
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

!---- Predict remaining runtime

      call predict_runtime (niter,itmax,eps1,epsg)
!
!
!---- on poursuit les iterations
!
      enddo iter_loop
!
!---- retour
!
 1000 continue
      nsim=isim
      epsg=eps1
      call deallocate_ctlvec(ztemp)
      IF (LHOOK) CALL DR_HOOK('M1QN3A',1,ZHOOK_HANDLE)
      endsubroutine m1qn3a
!
!-----------------------------------------------------------------------
!
