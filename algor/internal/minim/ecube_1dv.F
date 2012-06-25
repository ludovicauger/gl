      subroutine ecube_1dv(t,f,fp,ta,fa,fpa,tlower,tupper)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

c
c --- arguments
c
      real t,f,fp,ta,fa,fpa,tlower,tupper
c
c --- variables locales
c
      real sign,den,anum
      double precision z1,b,discri
c
c           Using f and fp at t and ta, computes new t by cubic formula
c           safeguarded inside [tlower,tupper].
c
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ECUBE_1DV',0,ZHOOK_HANDLE)
      z1=dble(fp)+dble(fpa)-3.d0*dble(fa-f)/dble(ta-t)
      b=z1+dble(fp)
c
c              first compute the discriminant (without overflow)
c
      if (abs(z1).le.1.) then
          discri=z1*z1-dble(fp)*dble(fpa)
        else
          discri=dble(fp)/z1
          discri=discri*dble(fpa)
          discri=z1-discri
          if (z1.ge.0.d0 .and. discri.ge.0.d0) then
              discri=dsqrt(z1)*dsqrt(discri)
              go to 120
          endif
          if (z1.le.0.d0 .and. discri.le.0.d0) then
              discri=dsqrt(-z1)*dsqrt(-discri)
              go to 120
          endif
          discri=-1.d0
      endif
      if (discri.lt.0.d0) then
          if (fp.lt.0.) t=tupper
          if (fp.ge.0.) t=tlower
          go to 900
      endif
c
c  discriminant nonnegative, compute solution (without overflow)
c
      discri=dsqrt(discri)
  120 if (t-ta.lt.0.) discri=-discri
      sign=(t-ta)/abs(t-ta)
      if (sngl(b)*sign.gt.0.) then
          t=t+fp*(ta-t)/sngl(b+discri)
        else
          den=z1+b+dble(fpa)
          anum=b-discri
          if (abs((t-ta)*anum).lt.(tupper-tlower)*abs(den)) then
              t=t+anum*(ta-t)/den
            else
              t=tupper
          endif
      endif
  900 t=amax1(t,tlower)
      t=amin1(t,tupper)
      IF (LHOOK) CALL DR_HOOK('ECUBE_1DV',1,ZHOOK_HANDLE)
      end
c
c-----------------------------------------------------------------------
c

