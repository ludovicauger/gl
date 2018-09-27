! Library:ver $RCSfile: fipint.F,v $, $Revision: 3.2 $
! checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $
! $State: Exp $, $Locker:  $
! $Log: fipint.F,v $
! Revision 3.2  2000/02/24 09:46:42  ksm
! ""
!
! Revision 3.1  1999/09/21 12:38:03  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE FIPINT(FI,PS,FIS,TS,NLON,NLAT,NLEV,TOPLEV,             &
     &                  PRES,FIPRES,                                    &
     &                  AH,BH)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!---------------------------------------------------------------------
!
!*    0.1 INPUT AND OUTPUT VARIABLES
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb)      FI(NLON*NLAT,TOPLEV:NLEV+1),                 &
     &          PS(NLON*NLAT),                                          &
     &         FIS(NLON*NLAT),                                          &
     &          TS(NLON*NLAT),                                          &
     &        PRES,                                                     &
     &      FIPRES(NLON*NLAT),                                          &
     &          AH(NLEV+1),                                             &
     &          BH(NLEV+1)
!
!-----------------------------------------------------------------------
!
!*     0.3 WORK SPACE AND LOCAL VARIABLES
!
      REAL(KIND=jprb) ETAH(TOPLEV:NLEV+1),ALETAH(TOPLEV:NLEV+1),        &
     &                DALEHI(TOPLEV:NLEV)
!
      INTEGER(KIND=jpim) JHOR,JLEV
      REAL(KIND=jprb) REFPRE,ALETA,TSTAR,ALFA,TZERO,TLAPSE,ALSINT
      real(kind=jprb) zph1,zph0,zphm,zph2
      real(kind=jprb) gravit,rair
!
!-----------------------------------------------------------------------
!
!      1.0 SET SOME LOCAL CONSTANTS AND CHECK INPUT
!
      REFPRE = 101350.0_jprb
      TLAPSE = 0.0065_jprb
      gravit = 9.80665_jprb
      rair   = 287.04_jprb
!
!-----------------------------------------------------------------------
!
!*     2.0 INITALIZE VERTICAL INTEGRATION WEIGHTS
!
      DO JLEV=TOPLEV,NLEV+1
         ETAH(JLEV) = AH(JLEV)/REFPRE + BH(JLEV)
         ALETAH(JLEV) =  LOG( ETAH(JLEV) )
      end do
!
      DO JLEV=TOPLEV+1,NLEV+1
         DALEHI(JLEV-1) = 1._jprb/( ALETAH(JLEV) - ALETAH(JLEV-1) )
      end do
!
!-----------------------------------------------------------------------
!
!*     3.0 LOOP OVER ALL HORIZONTAL GRIDPOINTS AND DO, IF NEEDED,
!*         EXTRAPOLATION ABOVE THE HIGHEST MODEL HALF LEVEL
!
!$OMP PARALLEL DO PRIVATE(JHOR,zph1,zph2,ALETA)
      DO JHOR=1,nlon*nlat
!
         zph1 = ah(toplev) + bh(toplev)*ps(jhor)
         zph2 = ah(toplev+1) + bh(toplev+1)*ps(jhor)
!
         IF( PRES.LE.zph1 ) THEN
!
            ALETA =  LOG( ETAH(toplev) +                                &
     &          ( ETAH(toplev+1) - ETAH(toplev) )*                      &
     &            ( zph1 - PRES )/                                      &
     &            ( zph1 - zph2 )    )
!
            FIPRES(JHOR) = FI(JHOR,TOPLEV) +                            &
     &               ( ALETAH(toplev) - ALETA )*DALEHI(toplev)*         &
     &               ( FI(JHOR,toplev) - FI(JHOR,toplev+1) )
!
         ENDIF
!
      end do
!$OMP END PARALLEL DO
!
!-----------------------------------------------------------------------
!
!*     4.0 LOOP OVER ALL HORIZONTAL GRIDPOINTS AND DO, IF NEEDED,
!*         INTERPOLATION BETWEEN TWO MODEL HALF LEVELS
!
      DO JLEV=TOPLEV+1,NLEV+1
!
!$OMP PARALLEL DO PRIVATE(JHOR,ALETA,zphm,zph0)
          DO JHOR=1,nlon*nlat
!
             zphm = ah(jlev-1) + bh(jlev-1)*ps(jhor)
             zph0 = ah(jlev)   + bh(jlev  )*ps(jhor)
!
             IF( PRES.GT.zphm .AND.                                     &
     &           PRES.LE.zph0        ) THEN
!
                ALETA = LOG( ETAH(JLEV-1) +                             &
     &                ( PRES - zphm )*                                  &
     &                ( ETAH(JLEV)-ETAH(JLEV-1) )/                      &
     &                ( zph0 - zphm )                   )
!
                FIPRES(JHOR) = FI(JHOR,JLEV) +                          &
     &            ( ALETAH(JLEV) - ALETA )*                             &
     &              DALEHI(JLEV-1)*                                     &
     &            ( FI(JHOR,JLEV-1) -                                   &
     &              FI(JHOR,JLEV)     )
!
            ENDIF
!
         end do
!$OMP END PARALLEL DO
!
      end do
!
!-----------------------------------------------------------------------
!
!*     5.0 LOOP OVER ALL HORIZONTAL GRIDPOINTS AND DO, IF NEEDED,
!*         EXTRAPOLATION BELOW THE GROUND
!
!$OMP PARALLEL DO PRIVATE(JHOR,TSTAR,ALFA,ALSINT)
      DO JHOR=1,nlon*nlat
!
         IF( PRES .GT. ps(jhor) ) THEN
!
!*       5.1 EXTRACT THE  SURFACE TEMPERATURE
!
            TSTAR = TS(JHOR)
!
!*           5.1.1 DETERMINE TEMPERATURE REDUCTION FACTOR
!
            IF( TSTAR .LT. 255.0_jprb ) THEN
!
!*               5.1.1.1  PREVENT TOO HIGH PRESSURES
!*                        UNDER COLD TERRAIN
!
               TSTAR = 0.5_jprb*( TSTAR + 255._jprb )
               ALFA = TLAPSE*RAIR/GRAVIT
!
            ELSE
!
!*                5.1.1.2 TRIAL EXTRAPOLATION OF
!*                        OF SEA-LEVEL TEMPERATURE
!
               TZERO = TSTAR + TLAPSE*FIS(JHOR)/GRAVIT
!
               IF( TZERO .GT. 290.5_jprb ) THEN
!
!*                    5.1.1.2.1  PREVENT TOO LOW PRESSURES
!*                               UNDER HOT TERRAIN
!
                  IF( TSTAR.LE.290.5_jprb ) THEN
                     ALFA = RAIR*(290.5_jprb-TSTAR)/FIS(JHOR)
                  ELSE
                     ALFA = 0._jprb
                     TSTAR = 0.5_jprb*(290.5_jprb+TSTAR)
                  ENDIF
!
               ELSE
!
!*                    5.1.1.2.2  NORMAL TEMP.REDUCTION FACTOR
!
                  ALFA = TLAPSE*RAIR/GRAVIT
!
               ENDIF
!
            ENDIF
!
!*       5.2 EXTRAPOLATION OF GEOPOTENTIAL BELOW THE SURFACE
!
            ALSINT =  LOG( PRES/PS(JHOR) )
            FIPRES(JHOR) = FIS(JHOR) -                                  &
     &          RAIR*TSTAR*ALSINT*( 1._jprb + 0.5_jprb*ALFA*ALSINT +    &
     &                              1._jprb/6._jprb*(ALFA*ALSINT)**2 )
!
         ENDIF
!
      end do
!$OMP END PARALLEL DO
!
!-----------------------------------------------------------------
!
!
      RETURN
      END SUBROUTINE FIPINT
