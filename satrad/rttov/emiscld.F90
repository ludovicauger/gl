SUBROUTINE EMISCLD  & 
 ( knchpf, knpf, klev, ksat, kchan, kprof, ilsm, pangle,  &
   pt, pclfr, pqlwp, pqiwp, pap, paph, pcldemis )
USE PARKIND1  ,ONLY : JPIM     ,JPRB

!
! Description:
! To compute cloud emissivity in the micro-wave (0-200 GHz)
!                         and in the infrared   (50-2860 cm-1)
!                                               spectral ranges
!
! Method:
! See references in the comments
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
! 1         03/2000     Original code (F. Chevallier and P. Bauer) 
! 2         03/2001     Fortran 90    (F. Chevallier)
!           02/2004     protect from exp overflows (J.M. Piriou)
!

 USE CPARAM, ONLY : pi,&                    ! Pi constant
                    gravity                 ! m/s^2
 USE TOVCHN, ONLY : wvnum                   ! Wavenumber in cm**-1
 USE MSUFRQ, ONLY : freq                    ! Channel frequencies in ghz

 IMPLICIT NONE

!
! Subroutine arguments
!
 INTEGER(KIND=JPIM), INTENT(in) :: knchpf         ! number of output radiances
 INTEGER(KIND=JPIM), INTENT(in) :: knpf           ! number of profiles
 INTEGER(KIND=JPIM), INTENT(in) :: klev           ! number of vertical levels
 INTEGER(KIND=JPIM), INTENT(in) :: ksat           ! satellite index (see RTTVI)
 INTEGER(KIND=JPIM), INTENT(in), DIMENSION(knpf)   :: ilsm    ! land-sea mask (1 == sea)
 INTEGER(KIND=JPIM), INTENT(in), DIMENSION(knchpf) :: kchan   ! channel indices 
 INTEGER(KIND=JPIM), INTENT(in), DIMENSION(knchpf) :: kprof   ! profile indices
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf)      :: pangle  ! satellite zenith angle (deg)
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev) :: pt      ! temperature profile
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev) :: pclfr   ! cloud cover profile
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev) :: pqlwp   ! liquid cloud content profile
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev) :: pqiwp   ! ice cloud content profile
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev) :: pap     ! level pressures (hPa) 
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev+1) :: paph  ! half-level pressures (hPa) 
                                                   !  1 == top-of-the-atmos.
!
 REAL(KIND=JPRB), INTENT(out), DIMENSION(knchpf,klev) :: pcldemis ! cloud emissivity
!
! Local parameters:
!
 INTEGER(KIND=JPIM), PARAMETER            :: nvalebcu = 20
 REAL(KIND=JPRB), PARAMETER               :: rtt=273.16
 REAL(KIND=JPRB), PARAMETER               :: rgp = 8.314510, rm = .0289644
 REAL(KIND=JPRB), PARAMETER               :: repsc=1.e-12
 REAL(KIND=JPRB), PARAMETER               :: rtice=rtt-23.
!
! Local scalars:
!
 INTEGER(KIND=JPIM)                       :: jc, jk, jl, jo, ido, idp, idq
 REAL(KIND=JPRB)                          :: zomega, zfreq
 REAL(KIND=JPRB)                          :: zlwgkg, ziwgkg, ztempc, zdp, p1, p2
 REAL(KIND=JPRB)                          :: zmsaiu, zdom, zmin, zmultl
 REAL(KIND=JPRB)                          :: zdz, zodw, zodi, zhelp, zbeta
 REAL(KIND=JPRB)                          :: fac1, fac2, fac3, fac4, fac5, fac6
 REAL(KIND=JPRB)                          :: eps0, eps1, eps2, fp, fs, theta
 REAL(KIND=JPRB)                          :: a, b, tk
 REAL(KIND=JPRB)                          :: zeps_r, zeps_i
!
! Local arrays:
!
 INTEGER(KIND=JPIM), DIMENSION(knchpf)     :: ind
 REAL(KIND=JPRB), DIMENSION(knpf)         :: zradlp, zradip
 REAL(KIND=JPRB), DIMENSION(knpf,klev)    :: zdzst
 REAL(KIND=JPRB), DIMENSION(knpf)         :: zflwp, zfiwp, zlwc, ziwc
 REAL(KIND=JPRB), DIMENSION(knpf)         :: zmsalu, zview 
 REAL(KIND=JPRB), DIMENSION(nvalebcu)     :: zebcuom, zebcual, zebcuga
 LOGICAL, DIMENSION(knchpf)     :: lir, lmw

!
! Ice cloud coefficients
! from Ebert and Curry, 1992, J. Geophys. Res., 97:D4, 3831-3836
!
 zebcuom = (/ 2439.02, 2000.00, 1639.34, 1428.57, 1234.57, 1098.90, &
              1000.00,  900.90,  819.67,  709.22,  621.12,  549.45, &
               500.00,  400.00,  322.58,  270.27,  200.00,  133.33, &
               100.00,   59.88 /)

 zebcual = (/.0048 , .0054 , .0005 , .0013 , .0030 , .0038 , & 
             .0043 , .0003 ,-.0013 ,-.0020 , .0000 , .0028 , &
             .0044 , .0077 , .0074 , .0043 ,-.0004 , .0072 , &
             .0110 , .0099 /)

 zebcuga = (/0.690 , 0.626 , 1.279 , 1.193 , 1.021 , 0.949 , &
             0.911 , 1.290 , 1.452 , 1.558 , 1.388 , 1.099 , &
             0.920 , 0.366 , 0.603 , 1.014 , 1.604 , 0.926 , &
             0.340 , 0.001 /)

!
! associate wave number to spectral range
!
 DO jc=1,knchpf
   ido = kchan(jc)
   zomega = wvnum(ido,ksat)
   zfreq  = freq(ido,ksat)
   lir(jc) = .false.
   lmw(jc) = .false.
   IF ( zfreq > 0 .AND. zfreq <= 200. ) THEN
     lmw(jc) = .true.
   ELSE IF ( zomega < 2860. ) THEN
     lir(jc) = .true.
! nearest Ebert and Curry's coefficient
     zmin = 1.e+06
     DO jo = 1, nvalebcu
       zdom = abs( zomega - zebcuom(jo) )
       IF (zdom < zmin) THEN
         ind(jc) = jo
         zmin = zdom
       END IF
     END DO
   END IF
 END DO
!
! zenith angle 
!
 DO jl=1,knpf
   zview(jl) = 1. / cos( pangle(jl) /180. * pi )
 END DO
!
! pressure layering (Pa)
!
 DO jk=1,klev
   DO jl=1,knpf
     p1 = max( paph(jl,jk)*100., repsc )
     p2 = max( paph(jl,jk+1)*100., repsc )
     zdzst(jl,jk) = -1. *rgp /gravity /rm *LOG(p1/p2)
   END DO
 END DO

 DO jk = 1, klev
   DO jl = 1, knpf
!
     zlwgkg=max(pqlwp(jl,jk)*1000._JPRB,0._JPRB)
     ziwgkg=max(pqiwp(jl,jk)*1000._JPRB,0._JPRB)
     IF (pclfr(jl,jk) > (2.*repsc)) THEN
       zlwgkg=zlwgkg/pclfr(jl,jk)
       ziwgkg=ziwgkg/pclfr(jl,jk)
     ELSE
       zlwgkg=0.
       ziwgkg=0.
     END IF
! Liquid and ice water paths (g.m-2)
     zdp = paph(jl,jk+1)-paph(jl,jk)
     zdp = zdp * 100.
     zflwp(jl) = zlwgkg*zdp / gravity
     zfiwp(jl) = ziwgkg*zdp / gravity
! Liquid and ice water contents (kg.m-3)
     zlwc(jl) = (zlwgkg/1000.) * (pap(jl,jk)*100. * rm) / (rgp *pt(jl,jk))
     ziwc(jl) = (ziwgkg/1000.) * (pap(jl,jk)*100. * rm) / (rgp *pt(jl,jk))
!
     zradip(jl) = 1.
     zradlp(jl) = 1.
     zmultl = 0.
     zmsalu(jl) = 0.
!
     IF (zflwp(jl)+zfiwp(jl) /= 0.) THEN
!
! Liquid particle radius (micro-meters)
!
       IF (REAL(ilsm(jl)) < 0.5) THEN
         zradlp(jl)=10.
       ELSE
         zradlp(jl)=13.
       END IF
!
! Ice particle radius (micro-meters)
! Ou and Liou, 1995, Atmos. Res., 35, 127-138.
!
       IF (pt(jl,jk) < rtice) THEN
         ztempc=pt(jl,jk)-rtt
       ELSE
         ztempc=rtice-rtt
       END IF
       zradip(jl)=326.3+ &
         ztempc*(12.42 + ztempc*(0.197 + ztempc*0.0012))
       zradip(jl)=max(zradip(jl),30._JPRB)
       zradip(jl)=min(zradip(jl),60._JPRB)
!
! Water cloud emissivity 
! Smith and Shi, 1992, J. Atmos. Sc., 49, 823-844
!
       zmultl = 1.2-0.006*zradlp(jl)
       zmsalu(jl)= 0.130*zmultl
!
     END IF
   END DO
!
   DO jc = 1,knchpf
     ido = kchan(jc)
     idp = kprof(jc)
     idq = ind(jc)
     IF (lmw(jc)) THEN
       zdz = zdzst(idp,jk) * pt(idp,jk)
       zfreq  = freq(ido,ksat)
! Water
! Liebe et al., 1989, IEEE Trans. Antennas Propag., 37, 1617-1623.
       theta = 300.0 / pt(idp,jk)
       fac1  = theta - 1.0
       fac2  = fac1 * fac1

       eps0 = 77.66 + 103.3 * fac1
       eps1 = 5.48
       eps2 = 3.51

       fp   = 20.09 -  142.0 * fac1 + 294.0 * fac2
       fs   = 590.0 - 1500.0 * fac1

       fac3 = zfreq / fp
       fac4 = 1.0 + fac3 * fac3
       fac5 = zfreq / fs
       fac6 = 1.0 + fac5 * fac5

       zeps_r = (eps0 - eps1) / fac4 + (eps1 - eps2) / fac6 + eps2
       zeps_i = (eps0 - eps1) * fac3 / fac4 + (eps1 - eps2) * fac5 / fac6

       zhelp = zeps_i / ( (zeps_r + 2.0)**2 + zeps_i**2 )
       zbeta = 0.18851441 * zfreq * zlwc(idp) * zhelp
       zodw = zbeta * zview(idp) * zdz
! Ice
! Hufford, 1991, Int. J. Infrared Millimeter Waves, 12, 677-681.
       zeps_r = 3.15
       tk = pt(idp,jk)
       IF (tk > 273.16) tk = 273.16
       theta = 300.0 / tk
       a     = 1.0e-04 * (50.4 + 62.0 * (theta - 1.0)) &
               * exp (-22.1 * (theta - 1.0))
       b     = 1.0e-04 * (0.633 / theta - 0.131) &
               + (7.36e-04 * theta / (theta - 0.9927)) ** 2
       zeps_i = a / zfreq + b * zfreq
!
       zhelp = zeps_i / ( (zeps_r + 2.0)**2 + zeps_i**2 )
       zbeta = 0.18851441 * zfreq * ziwc(idp) * zhelp
       zodi = zbeta * zview(idp) * zdz
!
       pcldemis(jc,jk) = 1. - exp( - zodw - zodi )
!
     ELSE IF (lir(jc)) THEN
!
! Ice cloud emissivity 
! Ebert and Curry, 1992, J. Geophys. Res., 97:D4, 3831-3836
!
       zmsaiu = zview(idp) * (zebcual(idq)+zebcuga(idq)/zradip(idp))
!
! Cloud layer emissivity
!
       pcldemis(jc,jk) = 1. - exp( min(0._JPRB,-zmsalu(idp)*zflwp(idp) -zmsaiu*zfiwp(idp)) )
!
     ELSE
       pcldemis(jc,jk) = 0.
     END IF
   END DO
!
 END DO

 RETURN
 END SUBROUTINE EMISCLD
