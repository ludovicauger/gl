      subroutine ecube(t,f,fp,ta,fa,fpa,tlower,tupper)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none
!
! --- arguments
!
      REAL(KIND=8) :: t,f,fp,ta,fa,fpa,tlower,tupper
!
! --- variables locales
!
      REAL(KIND=8) :: sign,den,anum
      REAL(KIND=8) :: z1,b,discri
!
!           Using f and fp at t and ta, computes new t by cubic formula
!           safeguarded inside [tlower,tupper].
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ECUBE',0,ZHOOK_HANDLE)
      z1=fp+fpa-3.0_8*(fa-f)/(ta-t)
      b=z1+fp
!
!              first compute the discriminant (without overflow)
!
      if (abs(z1).le.1.0_8) then
          discri=z1*z1-fp*fpa
        else
          discri=fp/z1
          discri=discri*fpa
          discri=z1-discri
          if (z1.ge.0.0_8 .and. discri.ge.0.0_8) then
              discri=sqrt(z1)*sqrt(discri)
              go to 120
          endif
          if (z1.le.0.0_8 .and. discri.le.0.0_8) then
              discri=sqrt(-z1)*sqrt(-discri)
              go to 120
          endif
          discri=-1.0_8
      endif
      if (discri.lt.0.0_8) then
          if (fp.lt.0.0_8) t=tupper
          if (fp.ge.0.0_8) t=tlower
          go to 900
      endif
!
!  discriminant nonnegative, compute solution (without overflow)
!
      discri=sqrt(discri)
 120  continue
      if (t-ta.lt.0.0_8) discri=-discri
      sign=(t-ta)/abs(t-ta)
      if (b*sign.gt.0.0_8) then
          t=t+fp*(ta-t)/(b+discri)
        else
          den=z1+b+fpa
          anum=b-discri
          if (abs((t-ta)*anum).lt.(tupper-tlower)*abs(den)) then
              t=t+anum*(ta-t)/den
            else
              t=tupper
          endif
      endif
  900 continue
      t=max(t,tlower)
      t=min(t,tupper)
      IF (LHOOK) CALL DR_HOOK('ECUBE',1,ZHOOK_HANDLE)
      endsubroutine ecube
!
!-----------------------------------------------------------------------
!
