      SUBROUTINE emiscld 
     &( nlon, nmxtchu, iend, nlev, 
     &  ksat, ichpf, 
     &  ichid, ipfid, 
     &  pt, pclfr, pqlwp, pqiwp, pradpre, 
     &  psurf, ilsm, pangle, 
     &  pcldemis )

!
! Computes cloud emissivity in each one of the
! channels specified and for each one of
! the profiles in input. Compatible with RTTOV-5
! Authors : F. Chevallier and P. Bauer (2000/03)
!

      implicit none

#include "cparam.h"
#include "tovchn.h"
#include "msufrq.h"

! Arguments
!
! Inputs
!
      integer :: nlon           ! length of atmospheric profile vectors
      integer :: nmxtchu        ! length of channel vectors
      integer :: iend           ! number of atmospheric profiles
      integer :: nlev           ! number of vertical levels
      integer :: ksat           ! satellite index (see RTTVI)
      integer :: ichpf          ! number of output radiances 
                                !    (= channels used * profiles)
      integer, dimension(nmxtchu*nlon)   :: ichid   ! channel indices 
      integer, dimension(nmxtchu*nlon)   :: ipfid   ! profile indices
      real, dimension(nlev,nlon) :: pt      ! temperature profile
      real, dimension(nlev,nlon) :: pclfr   ! cloud cover profile
      real, dimension(nlev,nlon) :: pqlwp   ! liquid cloud content profile
      real, dimension(nlev,nlon) :: pqiwp   ! ice cloud content profile
      real, dimension(nlev)      :: pradpre ! vertical pressures (hPa) (1 == TOA)
      real, dimension(nlon)      :: psurf   ! surface pressure (hPa)
      integer, dimension(nlon)   :: ilsm    ! land-sea mask (1 == sea)
      real, dimension(nlon)      :: pangle  ! satellite nadir angle (deg)
!
! Outputs
!
      real, dimension(nlev,nlon*nmxtchu) :: pcldemis ! cloud emissivity
!
! Local variables
!
      integer, parameter            :: nvalebcu = 20
      integer                       :: jc, jk, jl, jo, ido, idp, idq
      integer, dimension(ichpf)     :: ind
      real, parameter               :: rtt=273.16, rg=9.80665
      real, parameter               :: rgp = 8.314510, rm = .0289644
      real, parameter               :: repsc=1.e-12
      real, parameter               :: rtice=rtt-23.
      real, dimension(nlev)         :: zdp, zpap
      real, dimension(nlev+1)       :: zpaph
      real, dimension(nlon)         :: zradlp, zradip
      real, dimension(nlon,nlev)    :: zdzst
      real, dimension(nlon)         :: zflwp, zfiwp, zlwc, ziwc
      real, dimension(nlon)         :: zmsalu, zview , zpaps
      real, dimension(nvalebcu)     :: zebcuom, zebcual, zebcuga
      real                          :: zomega, zfreq, zpi
      real                          :: zlwgkg, ziwgkg, ztempc
      real                          :: zmsaiu, zdom, zmin, zmultl
      real                          :: zdz, zodw, zodi, zhelp, zbeta
      real                          :: zeps_r, zeps_i
      logical, dimension(ichpf)     :: lir, lmw

!
! Ice cloud coefficients
! from Ebert and Curry, 1992, JGR, 97:D4, 3831-3836
!
      zebcuom = (/2439.02, 2000.00, 1639.34, 1428.57, 1234.57, 1098.90, 
     &    1000.00,  900.90,  819.67,  709.22,  621.12,  549.45, 
     &     500.00,  400.00,  322.58,  270.27,  200.00,  133.33, 
     &     100.0,   59.88 /)

      zebcual = (/.0048 , .0054 , .0005 , .0013 , .0030 , .0038 , 
     &    .0043 , .0003 ,-.0013 ,-.0020 , .0000 , .0028 , 
     &    .0044 , .0077 , .0074 , .0043 ,-.0004 , .0072 , 
     &    .0110 , .0099 /)

      zebcuga = (/0.690 , 0.626 , 1.279 , 1.193 , 1.021 , 0.949 , 
     &    0.911 , 1.290 , 1.452 , 1.558 , 1.388 , 1.099 , 
     &    0.920 , 0.366 , 0.603 , 1.014 , 1.604 , 0.926 , 
     &    0.340 , 0.001 /)

!
! associates wave number to spectral range
! nb : in the following loop, zfreq = 0 for Meteosat (see EUMCF.F)
!
      do jc=1,ichpf
        ido = ichid(jc)
        zomega = wvnum(ido,ksat)
        zfreq  = freq(ido,ksat)
        lir(jc) = .false.
        lmw(jc) = .false.
        if ( zfreq > 0 .and. zfreq <= 200. ) then
          lmw(jc) = .true.
        elseif ( zomega < 2860. ) then
          lir(jc) = .true.
! nearest Ebert and Curry's coefficient
          zmin = 1.e+06
          do jo = 1, nvalebcu
            zdom = abs( zomega - zebcuom(jo) )
            if (zdom < zmin) then
              ind(jc) = jo
              zmin = zdom
            endif
          enddo
        endif
      enddo
!
! zenith angle 
!
      zpi = acos(-1.)
      do jl=1,iend
        zview(jl) = 1. / cos( pangle(jl) /180. * zpi )
      enddo
!
! pressure layering (Pa)
!
      zpap(:) = pradpre(:) * 100.
      zpaps(1:iend) = psurf(1:iend) * 100.
      zpaph(1) = 1.e-2
      do jk=2,nlev
        zpaph(jk) = (zpap(jk-1) + zpap(jk)) * 0.5
      end do
      zpaph(nlev+1) = zpap(nlev) 
      zpap(nlev) = (zpaph(nlev+1) + zpaph(nlev)) * 0.5
      do jk=1,nlev
        zdp(jk) = zpaph(jk+1)-zpaph(jk)
        zdzst(:,jk) = -1. *rgp /rg /rm *log( zpaph(jk) / zpaph(jk+1) ) 
      end do

      do jk = 1 , nlev
        do jl = 1,iend
! Correction to account for real surface pressure
          if ( zpaps(jl) < zpap(jk) ) pclfr(jk,jl)=0.
          if ( zpaps(jl) < zpaph(jk+1) .and. zpaps(jl) > zpaph(jk)) then
            zdp(jk) = zpaps(jl) - zpaph(jk)
            zdzst(jl,jk) = 
     &         -1. *rgp /rg /rm *log( zpaph(jk) / zpaps(jl) ) 
          endif
!
          pclfr(jk,jl)=max(repsc,min(pclfr(jk,jl),1.-repsc))
          zlwgkg=max(pqlwp(jk,jl)*1000.,0.)
          ziwgkg=max(pqiwp(jk,jl)*1000.,0.)
          if (pclfr(jk,jl).gt.(2.*repsc)) then
            zlwgkg=zlwgkg/pclfr(jk,jl)
            ziwgkg=ziwgkg/pclfr(jk,jl)
          else
            zlwgkg=0.
            ziwgkg=0.
          endif
! Liquid and ice water paths (g.m-2)
          zflwp(jl) = zlwgkg*zdp(jk) / rg
          zfiwp(jl) = ziwgkg*zdp(jk) / rg
! Liquid and ice water contents (kg.m-3)
          zlwc(jl) = (zlwgkg/1000.) * (zpap(jk) * rm) / (rgp *pt(jk,jl))
          ziwc(jl) = (ziwgkg/1000.) * (zpap(jk) * rm) / (rgp *pt(jk,jl))
!
          zradip(jl) = 1.
          zradlp(jl) = 1.
          zmultl = 0.
          zmsalu(jl) = 0.
          if (zflwp(jl)+zfiwp(jl).ne.0.) then
!
! Liquid particle radius (micro-meters)
!
            if (real(ilsm(jl)) < 0.5) then
              zradlp(jl)=10.
            else
              zradlp(jl)=13.
            endif
!
! Ice particle radius (micro-meters)
! from Ou and Liou, 1995, Atmos. Res., 35, 127-138.
!
            if (pt(jk,jl).lt.rtice) then
              ztempc=pt(jk,jl)-rtt
            else
              ztempc=rtice-rtt
            endif
            zradip(jl)=326.3+ 
     &        ztempc*(12.42 + ztempc*(0.197 + ztempc*0.0012))
            zradip(jl)=max(zradip(jl),30.)
            zradip(jl)=min(zradip(jl),60.)
!
! Water cloud emissivity 
! from Smith and Shi, 1992, JAS, 49, 823-844
!
            zmultl = 1.2-0.006*zradlp(jl)
            zmsalu(jl)= 0.130*zmultl
!
          endif
        enddo
!
        do jc = 1,ichpf
          ido = ichid(jc)
          idp = ipfid(jc)
          idq = ind(jc)
          if (lmw(jc)) then
            zdz = zdzst(idp,jk) * pt(jk,idp)
            zfreq  = freq(ido,ksat)
! Water
! l_permw : Liebe et al. (1989) 
! r_permw : Ray (1972) 
            call l_permw (zfreq, pt(jk,idp), zeps_r, zeps_i)
            zhelp = zeps_i / ( (zeps_r + 2.0)**2 + zeps_i**2 )
            zbeta = 0.18851441 * zfreq * zlwc(idp) * zhelp
            zodw = zbeta * zview(idp) * zdz
! Ice
! h_permi: Hufford (1991) model for ice
! m_permi: h_permi + modifications by Mishima et al. (1983)
!                                 and Maetzler and Wegmueller (1987)
            call h_permi (zfreq, pt(jk,idp), zeps_r, zeps_i)
            zhelp = zeps_i / ( (zeps_r + 2.0)**2 + zeps_i**2 )
            zbeta = 0.18851441 * zfreq * ziwc(idp) * zhelp
            zodi = zbeta * zview(idp) * zdz
!
            pcldemis(jk,jc) = 1. - exp( - zodw - zodi )
!
          elseif (lir(jc)) then
!
! Ice cloud emissivity 
! from Ebert and Curry, 1992, JGR, 97:D4, 3831-3836
!
            zmsaiu = zview(idp) * 
     &       (zebcual(idq)+zebcuga(idq)/zradip(idp))
!
! Cloud layer emissivity
!
            pcldemis(jk,jc) = 1. - exp( 
     &        -zmsalu(idp)*zflwp(idp) -zmsaiu*zfiwp(idp) )
!
          else
            pcldemis(jk,jc) = 0.
          endif
        enddo
!
      enddo

      return
      END SUBROUTINE emiscld
