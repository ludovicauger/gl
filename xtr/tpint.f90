! Library:ver $RCSfile: tpint.F,v $, $Revision: 3.2 $
! checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $
! $State: Exp $, $Locker:  $
! $Log: tpint.F,v $
! Revision 3.2  2000/02/24 09:46:42  ksm
! ""
!
! Revision 3.1  1999/09/21 12:38:04  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE TPINT(T,PS,TS,FIS,NLON,NLAT,NLEV,                      &
     &                 PRES,TPRES,AF,BF)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!----------------------------------------------------------------------
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb) PRES
      REAL(KIND=jprb)      T(NLON*NLAT,NLEV),                           &
     &         PS(NLON*NLAT),                                           &
     &         TS(NLON*NLAT),                                           &
     &        FIS(NLON*NLAT),                                           &
     &      TPRES(NLON*NLAT),                                           &
     &         AF(NLEV),                                                &
     &         BF(NLEV)
!
!-----------------------------------------------------------------------
!
!     local declararations
!
      REAL(KIND=jprb) ETAF(NLEV),ALETAF(NLEV),DALEFI(NLEV-1)
!
      INTEGER(KIND=jpim) JHOR,JLEV
      REAL(KIND=jprb) TSTAR,ALSINT,FISDVG,ALFA,TZERO,TPLAT,TZPRIM,      &
     &                ZALETA,TLAPSE
      real(kind=jprb) refpre,zpf1,zpfn,zpfm,zpf0
      real(kind=jprb) gravit,rair
!
!-----------------------------------------------------------------------
!
!*      1.0 INITIALIZATION
!
      TLAPSE = 0.0065_jprb
      refpre = 101350.0_jprb
      gravit = 9.80665_jprb
      rair   = 287.04_jprb
!
!-----------------------------------------------------------------------
!
!*      2.0  COMPUTE VERTICAL INTERPOLATION FACTORS
!
      DO JLEV=1,NLEV
          ETAF(JLEV) = AF(JLEV)/REFPRE + BF(JLEV)
          ALETAF(JLEV) =  LOG(ETAF(JLEV))
      END DO
!
      DO JLEV=2,NLEV
         DALEFI(JLEV-1) = 1.0_jprb/( ALETAF(JLEV) - ALETAF(JLEV-1) )
      END DO
!
!-----------------------------------------------------------------------
!
!*      3.0  EXTRAPOLATION ABOVE THE HIGHEST MODEL LEVEL
!
      DO JHOR=1,nlon*nlat
!
         zpf1 = af(1) + bf(1)*ps(jhor)
         IF( PRES.LE.zpf1 ) THEN
            TPRES(JHOR) = T(JHOR,1)
         ENDIF
!
      end do
!
!-----------------------------------------------------------------------
!
!*      4.0  EXTRAPOLATION BELOW THE LOWEST MODEL LEVEL
!
!$omp parallel do private(jhor,tstar,zpfn,alsint,fisdvg,alfa,tzero,tplat,tzprim)
      DO JHOR=1,nlon*nlat
!
!*        4.1 EXTRACT SURFACE TEMPERATURE
!
         TSTAR = TS(JHOR)
!
         zpfn = af(nlev) + bf(nlev)*ps(jhor)
!
         IF( PRES.GE.zpfn .AND.                                         &
     &       PRES.LE.PS(JHOR)                 ) THEN
!
!*        4.2 INTERPOLATION BETWEEN GROUND AND LOWEST MODEL LEVEL
!
            TPRES(JHOR) = ( (PS(JHOR)-PRES)*                            &
     &                        T(JHOR,NLEV)   +                          &
     &                     (PRES-zpfn)*                                 &
     &                       TSTAR             )/                       &
     &                    (PS(JHOR)-zpfn)
!
         ENDIF
!
!*        4.3 EXTRAPOLATION BELOW THE GROUND
!
         IF( PRES.GT.PS(JHOR) ) THEN
!
            ALSINT = LOG( PRES/PS(JHOR) )
            FISDVG = FIS(JHOR)/GRAVIT
            ALFA = TLAPSE*RAIR/GRAVIT
            IF( FISDVG .GT. 2000._jprb ) THEN
               TZERO = TSTAR + TLAPSE*FISDVG
               TPLAT =   MIN(TZERO,298._jprb)
               IF( FISDVG .GT. 2500 ) THEN
                  TZPRIM = TPLAT
               ELSE
                  TZPRIM = 0.002_jprb*( (2500._jprb-FISDVG)*TZERO +     &
     &                          (FISDVG-2000._jprb)*TPLAT   )
               ENDIF
               ALFA = RAIR*(TZPRIM-TSTAR)/FIS(JHOR)
            ENDIF
            TPRES(JHOR) =                                               &
     &        TSTAR*( 1.0_jprb + ALFA*ALSINT +                          &
     &                0.5_jprb*( ALFA*ALSINT )**2  +                    &
     &                1._jprb/6._jprb*( ALFA*ALSINT )**3 )
!
         ENDIF
!
      end do
!$omp end parallel do
!
!-------------------------------------------------------------------
!
!       5.0 INTERPOLATION BETWEEN TWO MODEL LEVELS
!
!$omp parallel do private(jlev,jhor,zpfm,zpf0)
      DO JLEV=2,NLEV
!
         DO JHOR=1,nlon*nlat
!
            zpfm = af(jlev-1) + bf(jlev-1)*ps(jhor)
            zpf0 = af(jlev  ) + bf(jlev  )*ps(jhor)
!
            IF( PRES.GT.zpfm .AND.                                      &
     &          PRES.LE.zpf0         ) THEN
!
               ZALETA = LOG( ETAF(JLEV-1) +                             &
     &                  ( PRES - zpfm )/                                &
     &                  ( zpf0 - zpfm )*                                &
     &             ( ETAF(JLEV) - ETAF(JLEV-1) )        )
!
               TPRES(JHOR) = T(JHOR,JLEV-1) +                           &
     &              ( ZALETA - ALETAF(JLEV-1) )*                        &
     &                    DALEFI(JLEV-1)*                               &
     &              ( T(JHOR,JLEV) - T(JHOR,JLEV-1) )
!
            ENDIF
!
         end do
!
      end do
!$omp end parallel do
!
!---------------------------------------------------------------------
!
      RETURN
      END
