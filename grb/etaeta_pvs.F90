! -*- f90 -*-
#ifdef ALADIN
SUBROUTINE etaeta_pvs(nx,ny,nsca, &
     &                delx,dely, &
     &                nzin,afin,bfin,fisin,psin,tin,uin,vin,qin,scain, &
     &                nz,  af,  bf,  fis,  ps,  t,  u,  v,  q,  sca, &
     &                lprint,iprint,jprint,lunprn,dowind)

USE glkind,     ONLY : jpim,jprb
USE konstants,  ONLY : RAIR,EPSILO,PI,TLAPSE,GRAVIT
USE glspectral, ONLY : dimx,dimy,truncx,truncy,nspec,insmax,ndim0g,gps,spg
USE namelist_control, ONLY : ldemand_all_levels
USE interpol,   ONLY : missing_data


IMPLICIT NONE

INTEGER(KIND=jpim), intent(in) :: nx,ny,nsca
INTEGER(KIND=jpim), intent(in) :: nzin
REAL(KIND=jprb), intent(in) :: delx, dely, &
     &              afin(nzin),bfin(nzin), &
     &              fisin(nx,ny), &
     &               psin(nx,ny)
REAL(KIND=jprb), intent(inout) :: tin(nx,ny,nzin), &
     &                uin(nx,ny,nzin), &
     &                vin(nx,ny,nzin), &
     &                qin(nx,ny,nzin), &
     &              scain(nx,ny,nzin,nsca)
INTEGER(KIND=jpim), intent(in) :: nz
REAL(KIND=jprb), intent(in) :: af(nz),bf(nz),fis(nx,ny)
REAL(KIND=jprb), intent(out) :: ps(nx,ny), &
     &                t(nx,ny,nz), &
     &                u(nx,ny,nz), &
     &                v(nx,ny,nz), &
     &                q(nx,ny,nz), &
     &              sca(nx,ny,nz,nsca)
LOGICAL, intent(in) :: lprint,dowind
INTEGER(KIND=jpim), intent(in) :: iprint,jprint,lunprn
!
!-----------------------------------------------------------------------
!*  Local variables and work space
!
INTEGER(KIND=jpim) :: i,j,k,km,kp,jsca,ixhin,ixfin,jm,isp,jn,ktop,nvint, &
     &  icnt1,icnt2,icnt3,icnt_rate

LOGICAL :: lbelow
!
! Automatic arrays, mostly OpenMP private
REAL(KIND=jprb) :: ahin(nzin+1), bhin(nzin+1), ah(nz+1), bh(nz+1), &
     &  zphin(nzin+1), zlnphin(nzin+1), zfihin(nzin+1), zpfin(nzin), zlnpfin(nzin), &
     &  ziwvin(nzin+1), ziscain(nzin+1,nsca), ziudpin(nzin+1), zivdpin(nzin+1), &
     &  zph(nz+1), zlnph(nz+1), zfih(nz+1), zpf(nz), zlnpf(nz), ziwv(nz+1), zisca(nz+1,nsca), &
     &  ziudp(nz+1), zivdp(nz+1), zdak(nz), zdbk(nz), zwi(nz), zisca0(nsca)

! Help arrays for gridpoint/spectral transforms
REAL(KIND=jprb) :: zudpsum(nx,ny), zvdpsum(nx,ny), fgu(dimx,dimy), fgv(dimx,dimy), &
     fsu(nspec), fsv(nspec)

! In case of missing levels
REAL(KIND=jprb) :: etaf(nzin)
LOGICAL :: level_missing(nzin)
!
! Scalars
REAL(KIND=jprb) :: ztv,zwlpf,zwlph,zdfi,zdp,zqsat,zrh,zdq,zn,zm, &
     &  zexwn,zeywn,zlapi,ztx,zfix,zwisum,ziwv0,ziudp0,zivdp0, &
     &  fsl0,fsl1,fsl2,fsl3
!
! Parameters
REAL(KIND=jprb), parameter :: ZERO = 0.0_jprb
REAL(KIND=jprb), parameter :: ONE  = 1.0_jprb
REAL(KIND=jprb), parameter :: TWO  = 2.0_jprb
REAL(KIND=jprb), parameter :: HALF = ONE / TWO
REAL(KIND=jprb), parameter :: EPSM1I = ONE/EPSILO - ONE
REAL(KIND=jprb), parameter :: PSREF = 101325.0_jprb
REAL(KIND=jprb)            :: DTDFI
!
! Saturation vapour pressure tables and functions
!
#include "ESCOM.inc"
#include "ESAT.inc"
!
! OpenMP
!$ INTEGER(kind=jpim) :: omp_get_num_threads, omp_get_thread_num

!
!***********************************************************************
!* Greeting and initialization
!
!$omp parallel
!$ if ( omp_get_thread_num() == 0 ) then
!$    write(*,*) 'OpenMP threads in ETAETA:', omp_get_num_threads()
!$ endif
!$omp end parallel
!
call system_clock(icnt1, icnt_rate)
! Scaling of spectral derivatives
zexwn = TWO*PI/(dimx*delx)
zeywn = TWO*PI/(dimy*dely)
!
DTDFI = -TLAPSE/GRAVIT
!!write(lunprn,*)'Lapse rate: ', DTDFI
!
!* Find A:s and B:s of large scale eta half levels
ahin(nzin+1) = ZERO
bhin(nzin+1) = ONE
do k=nzin,2,-1
   ahin(k)=2._jprb*afin(k) - ahin(k+1)
   if(afin(k).lt.afin(k-1))then
      if(ahin(k).gt.afin(k-1).or.ahin(k).lt.afin(k)) &
           &            ahin(k)=HALF*(afin(k-1)+afin(k))
   else
      if(ahin(k).lt.afin(k-1).or.ahin(k).gt.afin(k)) &
           &            ahin(k)=HALF*(afin(k-1)+afin(k))
   endif
   bhin(k)=2._jprb*bfin(k) - bhin(k+1)
   if(bfin(k).lt.bfin(k-1))then
      if(bhin(k).gt.bfin(k-1).or.bhin(k).lt.bfin(k)) &
           &            bhin(k)=HALF*(bfin(k-1)+bfin(k))
   else
      if(bhin(k).lt.bfin(k-1).or.bhin(k).gt.bfin(k)) &
           &            bhin(k)=HALF*(bfin(k-1)+bfin(k))
   endif
enddo
ahin(1) = ZERO
bhin(1) = ZERO
!
!* Find A:s and B:s of small scale eta half levels
ah(nz+1) = ZERO
bh(nz+1) = ONE
do k=nz,1,-1
   ah(k) = max(TWO*af(k) - ah(k+1), ZERO)
   bh(k) = max(TWO*bf(k) - bh(k+1), ZERO)
enddo
!
!-----------------------------------------------------------------------
!* Ignore levels that are (almost) pure pressure levels
!
zwisum = ZERO
ktop = 1
do k=1,nz
   zdak(k) = ah(k+1) - ah(k)
   zdbk(k) = bh(k+1) - bh(k)
   zwi(k) = bf(k)*(zdak(k) + zdbk(k)*PSREF)
   if (bf(k) < 0.01_jprb) then
      ktop = k+1
      cycle
   endif
   zwisum = zwisum + zwi(k)
enddo
if (lprint) write(lunprn,*) 'ktop:',ktop
!
!-----------------------------------------------------------------------
!
if ( lprint ) THEN
   WRITE(lunprn,*)' AHIN=',(ahin(k),k=1,nzin+1)
   WRITE(lunprn,*)' BHIN=',(bhin(k),k=1,nzin+1)
   WRITE(lunprn,*)' AH=  ',(ah(k),  k=1,nz+1)
   WRITE(lunprn,*)' BH=  ',(bh(k),  k=1,nz+1)
   WRITE(lunprn,*)' FISIN=',fisin(iprint,jprint)
   WRITE(lunprn,*)' PSIN=',psin(iprint,jprint)
   WRITE(lunprn,*)' UIN=',(uin(iprint,jprint,k),k=1,nzin)
   WRITE(lunprn,*)' VIN=',(vin(iprint,jprint,k),k=1,nzin)
   WRITE(lunprn,*)' TIN=',(tin(iprint,jprint,k),k=1,nzin)
   WRITE(lunprn,*)' QIN=',(qin(iprint,jprint,k),k=1,nzin)
   do jsca=1,nsca
     WRITE(lunprn,*)jsca,' SCAIN=',(scain(iprint,jprint,k,jsca),k=1,nzin)
   enddo
endif
!
!* Step 0. Fill missing data if ldemand_all_levels=F
!
if ( .not. ldemand_all_levels ) then
   nvint = 0
   do k=1,nzin
      etaf(k) = afin(k)/PSREF + bfin(k)
      level_missing(k) = COUNT(ABS(tin(:,:,k)-missing_data)<1.e-3) > 0
   enddo
   if (level_missing(nzin)) then
      write(lunprn,*) 'Fatal error: cannot handle missing data in lowest level, abort!'
      call abort
   endif
   do k=nzin-1,2,-1
      if (level_missing(k)) then
         do j=k+1,nzin
            if (.not.level_missing(j)) then
               kp=j
               exit
            endif
         enddo
         km = kp
         do j=k-1,1,-1
            if (.not.level_missing(j)) then
               km=j
               exit
            endif
         enddo
         if (km == kp) then
            zdp = ONE
         else
            zdp = (etaf(k)-etaf(km))/(etaf(kp)-etaf(km))
         endif
         if (lprint) write(lunprn,*) &
              'Interpolate level ',k, ' using ', km, ' and ', kp, ', p-weight:',zdp
!$omp parallel do private(i,j,jsca)
         do j=1,ny
            do i=1,nx
               tin(i,j,k) = zdp*tin(i,j,kp) + (ONE-zdp)*tin(i,j,km)
               uin(i,j,k) = zdp*uin(i,j,kp) + (ONE-zdp)*uin(i,j,km)
               vin(i,j,k) = zdp*vin(i,j,kp) + (ONE-zdp)*vin(i,j,km)
               qin(i,j,k) = zdp*qin(i,j,kp) + (ONE-zdp)*qin(i,j,km)
               do jsca=1,nsca
                  scain(i,j,k,jsca) = zdp*scain(i,j,kp,jsca) + (ONE-zdp)*scain(i,j,km,jsca)
               enddo
            enddo
         enddo
!$omp end parallel do
         nvint = nvint + 1
      endif
   enddo
   if (nvint > 0) write(lunprn,'(a,i3,a,i3,a)') &
        ' NOTE: ',nvint, ' missing input levels interpolated from ', nzin-nvint,' existing levels.'
endif
!
!-----------------------------------------------------------------------------------
!* Step 1. Interpolate prognostic variables in the vertical, wherever possible try
!          to preserve the host model values (e.g. where own model surface is within
!          the host model air). Extrapolate only if own orography below that of host.
! Try to preserve integrated quantities (geopotential, integrated water vapour, momentum).
!
!$omp parallel do private(i,j,k,jsca,zphin,zlnphin,zfihin,ziudpin,zivdpin,ziwvin,ziscain) &
!$omp& private(zfix,zpfin,zlnpfin,ztv,zdfi,zdp,ziudp0,zivdp0,ziwv0,zisca0,ztx) &
!$omp& private(ixhin,ixfin,zph,zlnph,zfih,ziudp,zivdp,ziwv,zisca,zpf,zlnpf,zwlph,zwlpf) &
!$omp& private(zqsat,zrh,zdq,lbelow)
do j=1,ny
   do i=1,nx
      ! host model
      zphin(nzin+1) = ahin(nzin+1) + bhin(nzin+1)*psin(i,j)
      zlnphin(nzin+1) = log( zphin(nzin+1) )
      zfihin(nzin+1) = fisin(i,j)
      ziudpin(nzin+1) = ZERO
      zivdpin(nzin+1) = ZERO
      ziwvin(nzin+1) = ZERO
      do jsca=1,nsca
         ziscain(nzin+1,jsca) = ZERO
      enddo
      zfix = TWO*fisin(i,j) - fis(i,j)
      do k=nzin,1,-1
         zpfin(k) = afin(k) + bfin(k)*psin(i,j)
         zlnpfin(k) = log( zpfin(k) )
         zphin(k) = ahin(k) + bhin(k)*psin(i,j)
         zlnphin(k) = log( max(0.1_jprb*afin(1),zphin(k)) )
         ztv = tin(i,j,k)*(ONE + EPSM1I*qin(i,j,k))
         zdfi = RAIR*ztv*(zlnphin(k+1) - zlnphin(k))
         zdp = zphin(k+1) - zphin(k)
         zfihin(k) = zfihin(k+1) + zdfi
         ziudpin(k) = ziudpin(k+1) + uin(i,j,k)*zdp
         zivdpin(k) = zivdpin(k+1) + vin(i,j,k)*zdp
         ziwvin(k) = ziwvin(k+1) + qin(i,j,k)*zdfi
         do jsca=1,nsca
            ziscain(k,jsca) = ziscain(k+1,jsca) + scain(i,j,k,jsca)*zdfi
         enddo
         if ( fis(i,j) < zfihin(k) .and. fis(i,j) >= zfihin(k+1) ) then
            ! Own orography above host model orography, interpolate
            ps(i,j) = zphin(k)*exp( (zfihin(k)-fis(i,j))/(RAIR*ztv) )
            zdfi = fis(i,j) - zfihin(k+1)
            zdp = zphin(k+1) - ps(i,j)
            ziudp0 = ziudpin(k+1) + uin(i,j,k)*zdp
            zivdp0 = zivdpin(k+1) + vin(i,j,k)*zdp
            ziwv0 = ziwvin(k+1) + qin(i,j,k)*zdfi
            do jsca=1,nsca
               zisca0(jsca) = ziscain(k+1,jsca) + scain(i,j,k,jsca)*zdfi
            enddo
         elseif ( zfix < zfihin(k) .and. zfix >= zfihin(k+1) ) then
            ! Own orography below host model orography, extrapolate
            zdfi = fis(i,j) - fisin(i,j)
            ztx = tin(i,j,nzin) + DTDFI*zdfi
            ztv = HALF*(ztx + tin(i,j,nzin))*(ONE + EPSM1I*qin(i,j,nzin))
            ps(i,j) = psin(i,j)*exp( -zdfi/(RAIR*ztv) )
            zdp = psin(i,j) - ps(i,j)
            ziudp0 = uin(i,j,nzin)*zdp
            zivdp0 = vin(i,j,nzin)*zdp
            ! Extrapolate relative humidity ~constantly
            zqsat = EPSILO*esatw(tin(i,j,nzin))/psin(i,j)
            zrh = qin(i,j,nzin)/zqsat
            zdq = zrh*(EPSILO*desdtw(tin(i,j,nzin))*DTDFI*zdfi + zqsat*zdp)/psin(i,j)
            ziwv0 = (qin(i,j,nzin)+HALF*zdq)*zdfi
            do jsca=1,nsca
               zisca0(jsca) = scain(i,j,nzin,jsca)*zdfi
            enddo
         endif
      enddo
      zudpsum(i,j) = ziudpin(1)
      zvdpsum(i,j) = zivdpin(1)
      ! own model
      ixhin = nzin + 1
      zph(nz+1) = ah(nz+1) + bh(nz+1)*ps(i,j)
      zlnph(nz+1) = log( zph(nz+1) )
      zfih(nz+1) = fis(i,j)
      ziudp(nz+1) = ziudp0
      zivdp(nz+1) = zivdp0
      ziwv(nz+1) = ziwv0
      do jsca=1,nsca
         zisca(nz+1,jsca) = zisca0(jsca)
      enddo
      lbelow = .false.
      ! the uppermost level needs special treatment, so only loop up to level 2
      do k=nz,2,-1
         zpf(k) = af(k) + bf(k)*ps(i,j)
         zlnpf(k) = log( zpf(k) )
         zph(k) = ah(k) + bh(k)*ps(i,j)
         zlnph(k) = log( zph(k) )
         zdp = zph(k+1) - zph(k)
         ! make zphin(ixhin) < zph(k) <= zphin(ixhin-1)
         do while ( ixhin > 1 .and. zph(k) < zphin(ixhin-1) )
            ixhin = ixhin - 1
         enddo
         ! find interpolation weights for this level
         zwlph = (zlnph(k) - zlnphin(ixhin-1))/(zlnphin(ixhin) - zlnphin(ixhin-1))
         if (zph(k) < psin(i,j)) then
            ! interpolate half level geopotential (linearly in log(p)), and compute delta(fih)
            zfih(k) = zwlph*zfihin(ixhin) + (ONE-zwlph)*zfihin(ixhin-1)
            zdfi = zfih(k) - zfih(k+1)
            ! derive q and scalars from vertically integrated quantities, for mass conservation
            ziwv(k) = zwlph*ziwvin(ixhin) + (ONE-zwlph)*ziwvin(ixhin-1)
            if (lbelow) then
               ! just passed psin, must be careful with previous iwv here
               zfix = zfih(k) - fisin(i,j)
               if (zfix > GRAVIT) then
                  q(i,j,k) = ziwv(k) / zfix
               else
                  q(i,j,k) = qin(i,j,nzin)
               endif
            else
               q(i,j,k) = (ziwv(k) - ziwv(k+1))/zdfi
            endif
            do jsca=1,nsca
               zisca(k,jsca) = zwlph*ziscain(ixhin,jsca) + (ONE-zwlph)*ziscain(ixhin-1,jsca)
               sca(i,j,k,jsca) = (zisca(k,jsca) - zisca(k+1,jsca))/zdfi
            enddo
            ! Derive T from delta(fih) and q
            T(i,j,k) = zdfi/(RAIR*(ONE+EPSM1I*q(i,j,k))*(zlnph(k+1)-zlnph(k)))
            ! Compute winds
            ziudp(k) = zwlph*ziudpin(ixhin) + (ONE-zwlph)*ziudpin(ixhin-1)
            u(i,j,k) = (ziudp(k) - ziudp(k+1))/zdp
            zivdp(k) = zwlph*zivdpin(ixhin) + (ONE-zwlph)*zivdpin(ixhin-1)
            v(i,j,k) = (zivdp(k) - zivdp(k+1))/zdp
            lbelow = .false.
         else
            ! extrapolate scalars constantly
            do jsca=1,nsca
               sca(i,j,k,jsca) = scain(i,j,nzin,jsca)
            enddo
            ! T follows the standard lapse rate
            T(i,j,k) = Tin(i,j,nzin) + DTDFI*(zfih(k+1)-fisin(i,j))
            ztv = T(i,j,k)*(ONE+EPSM1I*qin(i,j,nzin))
            zdfi = RAIR*ztv*(zlnph(k+1) - zlnph(k))
            zfih(k) = zfih(k+1) + zdfi
            ! q follows linear profile, to extrapolate RH ~constantly
            q(i,j,k) = qin(i,j,nzin) + &
                 & zdq*(HALF*(zfih(k)+zfih(k+1))-fisin(i,j))/(fis(i,j)-fisin(i,j))
            ! winds
            u(i,j,k) = uin(i,j,nzin)
            v(i,j,k) = vin(i,j,nzin)
            ! integrated quantities must also be filled
            ziwv(k) = ziwv(k+1) + q(i,j,k)*zdfi
            do jsca=1,nsca
               zisca(k,jsca) = zisca(k+1,jsca) + sca(i,j,k,jsca)*zdfi
            enddo
            ziudp(k) = ziudp(k+1) + u(i,j,k)*zdp
            zivdp(k) = zivdp(k+1) + v(i,j,k)*zdp
            lbelow = .true.
         endif
      enddo
      ! For the top level the integrated quantities are questionable,
      ! as the top half level pressure/geopotential is a bit vague
      ! Here we use lnp interpolated full level quantities instead
      zpf(1) = af(1) + bf(1)*ps(i,j)
      zlnpf(1) = log( zpf(1) )
      ixfin = nzin
      ! make zpfin(ixfin) < zpf(1) <= zpfin(ixfin-1)
      do while ( ixfin > 2 .and. zpf(1) < zpfin(ixfin-1) )
         ixfin = ixfin - 1
      enddo
      zwlpf = (zlnpf(1) - zlnpfin(ixfin-1))/(zlnpfin(ixfin) - zlnpfin(ixfin-1))
      T(i,j,1) = zwlpf*Tin(i,j,ixfin) + (ONE-zwlpf)*Tin(i,j,ixfin-1)
      q(i,j,1) = zwlpf*qin(i,j,ixfin) + (ONE-zwlpf)*qin(i,j,ixfin-1)
      do jsca=1,nsca
         sca(i,j,1,jsca) = zwlpf*scain(i,j,ixfin,jsca) + (ONE-zwlpf)*scain(i,j,ixfin-1,jsca)
      enddo
      u(i,j,1) = zwlpf*uin(i,j,ixfin) + (ONE-zwlpf)*uin(i,j,ixfin-1)
      v(i,j,1) = zwlpf*vin(i,j,ixfin) + (ONE-zwlpf)*vin(i,j,ixfin-1)
      ! complete the help arrays for wind correction
      zdp = zph(2)
      zudpsum(i,j) = zudpsum(i,j) - (ziudp(2) + u(i,j,1)*zdp - ziudp0)
      zvdpsum(i,j) = zvdpsum(i,j) - (zivdp(2) + v(i,j,1)*zdp - zivdp0)
   enddo
enddo
!$omp end parallel do
if( lprint ) THEN
   write(lunprn,*) 'zexwn,zeywn:',zexwn,zeywn
   write(lunprn,*) 'dimx,dimy,truncx,truncy:',dimx,dimy,truncx,truncy
   WRITE(lunprn,*)' FIS=',fis(iprint,jprint)
   WRITE(lunprn,*)' PS=',ps(iprint,jprint)
   WRITE(lunprn,*)' U=',(u(iprint,jprint,k),k=1,nz)
   WRITE(lunprn,*)' V=',(v(iprint,jprint,k),k=1,nz)
   WRITE(lunprn,*)' T=',(t(iprint,jprint,k),k=1,nz)
   WRITE(lunprn,*)' Q=',(q(iprint,jprint,k),k=1,nz)
   do jsca=1,nsca
     WRITE(lunprn,*)jsca,' SCA=',(sca(iprint,jprint,k,jsca),k=1,nz)
   enddo
endif
call system_clock(icnt2)
write(lunprn,*)'Vertical interpolation/integration took:',(icnt2-icnt1)/real(icnt_rate),' seconds'
!
!* Step 2. Wind adjustment, by solving Poisson problem for the wind increments
!          In this version all derivatives are computed in spectral space
!
fsu(1:nspec) = ZERO
fsv(1:nspec) = ZERO
fgu(1:dimx,1:dimy) = ZERO   ! also extension zone
fgv(1:dimx,1:dimy) = ZERO
!!Smoothing, apparently not necessary
!!call smooth_field(nx,ny,1,1._jprb,zudpsum)
!!call smooth_field(nx,ny,1,1._jprb,zvdpsum)
! Start preparing right hand side
!$omp parallel do private(i,j)
 do j=2,ny-1
   do i=2,nx-1
      fgu(i,j) = zudpsum(i,j)/zwisum
      fgv(i,j) = zvdpsum(i,j)/zwisum
   enddo
 enddo
!$omp end parallel do
! Transform to spectral space and solve the equations there
call gps(fsu,nspec,fgu,dimx,dimy)
call gps(fsv,nspec,fgv,dimx,dimy)
!$omp parallel do private(jn,jm,isp,zn,zm,zlapi,fsl0,fsl1,fsl2,fsl3)
do jn=0,truncy
   zn = real(jn,jprb)*zeywn
   do jm=0,insmax(jn)
      isp = ndim0g(jm) + 4*jn
      zm = real(jm,jprb)*zexwn
      if (jm==0 .and. jn==0) then
         ! Do nothing, this should preserve the mean difference in wind*dp sums
         !!write(lunprn,*)'fsu0,fsv0:',fsu(isp),fsv(isp)
      else
         ! Finish RHS divergence and invert Laplacian in one go
         zlapi = - ONE/(zm*zm + zn*zn)
         fsl0 = (-zm*fsu(isp+2) - zn*fsv(isp+1))*zlapi
         fsl1 = (-zm*fsu(isp+3) + zn*fsv(isp)  )*zlapi
         fsl2 = ( zm*fsu(isp)   - zn*fsv(isp+3))*zlapi
         fsl3 = ( zm*fsu(isp+1) + zn*fsv(isp+2))*zlapi
         ! Compute sum of wind*dp increments by differentiation
         ! of Lagrange multiplier field
         fsu(isp)   = -zm*fsl2  ! sum(u*dp) = d(lambda)/dx
         fsu(isp+1) = -zm*fsl3
         fsu(isp+2) =  zm*fsl0
         fsu(isp+3) =  zm*fsl1
         fsv(isp)   = -zn*fsl1  ! sum(v*dp) = d(lambda)/dy
         fsv(isp+1) =  zn*fsl0
         fsv(isp+2) = -zn*fsl3
         fsv(isp+3) =  zn*fsl2
      endif
   enddo
 enddo
!$omp end parallel do
! Back to gridpoint space
call spg(fsu,nspec,fgu,dimx,dimy)
call spg(fsv,nspec,fgv,dimx,dimy)
! Finally add the wind increments (distributed over layers)
!$omp parallel do private(i,j,k,zdp)
 do j=2,ny-1
   do i=2,nx-1
      do k=ktop,nz
         zdp = zdak(k) + zdbk(k)*ps(i,j)
         u(i,j,k) = u(i,j,k) + zwi(k)*fgu(i,j)/zdp
         v(i,j,k) = v(i,j,k) + zwi(k)*fgv(i,j)/zdp
      enddo
   enddo
 enddo
!$omp end parallel do
if( lprint ) THEN
   WRITE(lunprn,*)' Ucorr=',(u(iprint,jprint,k),k=1,nz)
   WRITE(lunprn,*)' Vcorr=',(v(iprint,jprint,k),k=1,nz)
endif
call system_clock(icnt3)
write(lunprn,*)'Wind correction took:',(icnt3-icnt2)/real(icnt_rate),' seconds'

END SUBROUTINE ETAETA_PVS
#endif
