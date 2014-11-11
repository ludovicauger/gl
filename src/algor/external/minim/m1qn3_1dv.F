      subroutine m1qn3_1dv (ksat, n1d_x, n1d_y, n1d_z, n_max,           &
     &                      knumb, kstglo,                              &
     &                      p1d_x_fg           ,                        &
     &                      p1d_x_xt           ,                        &
     &                      p1d_b_evec         ,                        &
     &                      p1d_b_eval         ,                        &
     &                      p1d_x_sigb         ,                        &
     &                      p1d_y              ,                        &
     &                      p1d_r_inv          ,                        &
     &                      xj_o               ,                        &
     &                      xj_b               ,                        &
     &                      prosca,ctonb_1dv,ctcab_1dv ,                &
     &                      n,x,f,g,dxmin,df1  ,                        &
     &                      epsg,impres,io,mode,niter,nsim,iz,rz,nrz,   &
     &                      ifail)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!----
!
!     M1QN3, Version 2.0b, December 1993
!     Jean Charles Gilbert, Claude Lemarechal, INRIA.
!
!     M1qn3 has two running modes: the SID (Scalar Initial Scaling) mode
!     and the DIS (Diagonal Initial Scaling) mode. Both do not require
!     the same amount of storage, the same subroutines, ...
!     In the description below, items that differ in the DIS mode with
!     respect to the SIS mode are given in brakets.
!
!     Use the following subroutines:
!         M1QN3A
!         DD, DDS
!         MLIS0 + ECUBE (Dec 88)
!         MUPDTS, YSTBL.
!
!     The following routines are proposed to the user in case the
!     Euclidean scalar product is used:
!         EUCLID, CTONBE, CTCABE.
!
!     La sous-routine M1QN3 est une interface entre le programme
!     appelant et la sous-routine M1QN3A, le minimiseur proprement dit.
!
!     Le module PROSCA est sense realiser le produit scalaire de deux
!     vecteurs de Rn; le module CTONB est sense realiser le changement
!     de coordonnees correspondant au changement de bases: base
!     euclidienne -> base orthonormale (pour le produit scalaire
!     PROSCA); le module CTBAB fait la transformation inverse: base
!     orthonormale -> base euclidienne.
!
!     Iz is an integer working zone for M1QN3A, its dimension is 5.
!     It is formed of 5 scalars that are set by the optimizer:
!         - the dimension of the problem,
!         - a identifier of the scaling mode,
!         - the number of updates,
!         - two pointers.
!
!     Rz est la zone de travail pour M1QN3A, de dimension nrz.
!     Elle est subdivisee en
!         3 [ou 4] vecteurs de dimension n: d,gg,[diag,]aux
!         m scalaires: alpha
!         m vecteurs de dimension n: ybar
!         m vecteurs de dimension n: sbar
!
!     m est alors le plus grand entier tel que
!         m*(2*n+1)+3*n .le. nrz [m*(2*n+1)+4*n .le. nrz)]
!     soit m := (nrz-3*n) / (2*n+1) [m := (nrz-4*n) / (2*n+1)].
!     Il faut avoir m >= 1, donc nrz >= 5n+1 [nrz >= 6n+1].
!
!     A chaque iteration la metrique est formee a partir d'un multiple
!     de l'identite [d'une matrice diagonale] D qui est mise a jour m
!     fois par la formule de BFGS en utilisant les m couples {y,s} les
!     plus recents.
!
!
!     Modifications
!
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
      REAL(KIND=JPRB) :: dj_n       (n_max)
      REAL(KIND=JPRB) :: dj         (n1d_x)

      INTEGER(KIND=JPIM) :: n
      INTEGER(KIND=JPIM) :: impres
      INTEGER(KIND=JPIM) :: io
      INTEGER(KIND=JPIM) :: mode
      INTEGER(KIND=JPIM) :: niter
      INTEGER(KIND=JPIM) :: nsim
      INTEGER(KIND=JPIM) :: iz(5)
      INTEGER(KIND=JPIM) :: nrz
      INTEGER(KIND=JPIM) :: ifail
      REAL(KIND=JPRB) :: x(n)
      REAL(KIND=JPRB) :: f
      REAL(KIND=JPRB) :: g(n)
      REAL(KIND=JPRB) :: dxmin
      REAL(KIND=JPRB) :: df1
      REAL(KIND=JPRB) :: epsg
      REAL(KIND=JPRB) :: rz(nrz)
      EXTERNAL :: prosca,ctonb_1dv,ctcab_1dv
!
!         variables locales
!
      LOGICAL :: inmemo,sscale
      INTEGER(KIND=JPIM) :: ntravu,id,igg,idiag,iaux,ialpha
      INTEGER(KIND=JPIM) :: iybar,isbar,m,mmemo
      REAL(KIND=JPRB) :: r1,r2
      REAL(KIND=JPRB) :: ps
!
!---- impressions initiales et controle des arguments
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',0,ZHOOK_HANDLE)
      if (impres.ge.1)                                                  &
     &    write (io,900) n,dxmin,df1,epsg,niter,nsim,impres
900   format (/" M1QN3 (Version 2.0b, December 1993): entry point"/     &
     &    5x,"dimension of the problem (n):",i9/                        &
     &    5x,"absolute precision on x (dxmin):",e9.2/                   &
     &    5x,"expected decrease for f (df1):",e9.2/                     &
     &    5x,"relative precision on g (epsg):",e9.2/                    &
     &    5x,"maximal number of iterations (niter):",i6/                &
     &    5x,"maximal number of simulations (nsim):",i6/                &
     &    5x,"printing level (impres):",i4)
      if (n.le.0.or.niter.le.0.or.nsim.le.0.or.dxmin.le.0.0_JPRB        &
     &    .or.epsg.le.0.0_JPRB                                          &
     &    .or.epsg.gt.1.0_JPRB .or.mode.lt.0.or.mode.gt.3) then
          mode=2
          if (impres.ge.1) write (io,901)
901       format (/" >>> m1qn3: inconsistent call")
          IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
          return
      endif
!
!---- what method
!
      if (mod(mode,2).eq.0) then
          if (impres.ge.1) write (io,920)
  920     format (/" m1qn3: Diagonal Initial Scaling mode")
          sscale=.false.
      else
          if (impres.ge.1) write (io,921)
  921     format (/" m1qn3: Scalar Initial Scaling mode")
          sscale=.true.
      endif
!
      if ((nrz.lt.5*n+1).or.((.not.sscale).and.(nrz.lt.6*n+1))) then
          mode=2
          if (impres.ge.1) write (io,902)
902       format (/" >>> m1qn3: not enough memory allocated")
          IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
          return
      endif
!
!---- Compute m
!
      call mupdts_1dv (sscale,inmemo,n,m,nrz)
!
!     --- Check the value of m (if (y,s) pairs in core, m will be >= 1)
!
      if (m.lt.1) then
          mode=2
          if (impres.ge.1) write (io,9020)
 9020     format (/" >>> m1qn3: m is set too small in mupdts")
          IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
          return
      endif
!
!     --- mmemo = number of (y,s) pairs in core memory
!
      mmemo=1
      if (inmemo) mmemo=m
!
      ntravu=2*(2+mmemo)*n+m
      if (sscale) ntravu=ntravu-n
      if (impres.ge.1) write (io,903) nrz,ntravu,m
903   format (/5x,"allocated memory (nrz) :",i9/                        &
     &         5x,"used memory :           ",i9/                        &
     &         5x,"number of updates :     ",i9)
      if (nrz.lt.ntravu) then
          mode=2
          if (impres.ge.1) write (io,902)
          IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
          return
      endif
!
      if (impres.ge.1) then
          if (inmemo) then
              write (io,907)
          else
              write (io,908)
          endif
      endif
907   format (5x,"(y,s) pairs are stored in core memory")
908   format (5x,"(y,s) pairs are stored by the user")
!
!---- cold start or warm restart ?
!     check iz: iz(1)=n, iz(2)=(0 if DIS, 1 if SIS),
!               iz(3)=m, iz(4)=jmin, iz(5)=jmax
!
      if (mode/2.eq.0) then
          if (impres.ge.1) write (io,922)
      else
          iaux=0
          if (sscale) iaux=1
          if (iz(1).ne.n.or.iz(2).ne.iaux.or.iz(3).ne.m.or.iz(4).lt.1   &
     &        .or.iz(5).lt.1.or.iz(4).gt.iz(3).or.iz(5).gt.iz(3)) then
              mode=2
              if (impres.ge.1) write (io,923)
              IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
              return
          endif
          if (impres.ge.1) write (io,924)
      endif
  922 format (/" m1qn3: cold start"/)
  923 format (/" >>> m1qn3: inconsistent iz for a warm restart")
  924 format (/" m1qn3: warm restart"/)
      iz(1)=n
      iz(2)=0
      if (sscale) iz(2)=1
      iz(3)=m
!
!---- split the working zone rz
!
      idiag=1
      iybar=idiag+n
      if (sscale) iybar=1
      isbar=iybar+n*mmemo
      id=isbar+n*mmemo
      igg=id+n
      iaux=igg+n
      ialpha=iaux+n
!
!---- call the optimization code
!
      call m1qn3a_1dv (ksat, n1d_x, n1d_y, n1d_z, n_max,                &
     &                 knumb, kstglo,                                   &
     &                 p1d_x_fg           ,                             &
     &                 p1d_x_xt           ,                             &
     &                 p1d_b_evec         ,                             &
     &                 p1d_b_eval         ,                             &
     &                 p1d_x_sigb         ,                             &
     &                 p1d_y              ,                             &
     &                 p1d_r_inv          ,                             &
     &                 xj_o               ,                             &
     &                 xj_b               ,                             &
     &             prosca,ctonb_1dv,ctcab_1dv ,                         &
     &             n,x,f,g,dxmin,df1,epsg,                              &
     &             impres,io,mode,niter,nsim,inmemo,iz(3),iz(4),iz(5),  &
     &             rz(id),rz(igg),rz(idiag),rz(iaux),rz(ialpha),        &
     &             rz(iybar),rz(isbar),ifail)
      if (ifail /= 0)  THEN
        IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
!
!---- impressions finales
!
      if (impres.ge.1) write (io,905) mode,niter,nsim,epsg
905   format (/,1x,79("-")/                                             &
     &        /" m1qn3: output mode is ",i2                             &
     &        /5x,"number of iterations: ",i4                           &
     &        /5x,"number of simulations: ",i6                          &
     &        /5x,"realized relative precision on g: ",e9.2)
      call prosca (n,x,x,ps)
      r1=ps
      r1=sqrt(r1)
      call prosca (n,g,g,ps)
      r2=ps
      r2=sqrt(r2)
      if (impres.ge.1) write (io,906) r1,f,r2
906   format (5x,"norm of x = ",e15.8                                   &
     &       /5x,"f         = ",e15.8                                   &
     &       /5x,"norm of g = ",e15.8)
      IF (LHOOK) CALL DR_HOOK('M1QN3_1DV',1,ZHOOK_HANDLE)
      endsubroutine m1qn3_1dv
!
!-----------------------------------------------------------------------
!
