! Library:ver $RCSfile: xpint.F,v $, $Revision: 3.2 $
! checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $
! $State: Exp $, $Locker:  $
! $Log: xpint.F,v $
! Revision 3.2  2000/02/24 09:46:42  ksm
! ""
!
! Revision 3.1  1999/09/21 12:38:04  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE XPINT(PS,X,NLON,NLAT,NLEV,                             &
     &           PRES,XPRES,SCALE,                                      &
     &           AF,BF)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!----------------------------------------------------------------
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb)     PS(NLON*NLAT),                                &
     &          X(NLON*NLAT,NLEV),                                      &
     &         PRES,                                                    &
     &     XPRES(NLON*NLAT),SCALE
      REAL(KIND=jprb) AF(NLEV),BF(NLEV)
!
!-----------------------------------------------------------------------
!
!     0.1 LOCAL WORK SPACE AND LOCAL VARIABLES
!
!-------------------------------------------------------------------
!
      REAL(KIND=jprb) ETAF(NLEV),ALETAF(NLEV),DALETA(NLEV),ZALETA
!
      INTEGER(KIND=jpim) JHOR,KLEV
!
      real(kind=jprb) refpre,zpf1,zpfm,zpf0,zpfn
!
!----------------------------------------------------------------------
!
      refpre = 101350.0_jprb
!
!----------------------------------------------------------------------
!
!      2.0   EXTRACT ETA LEVELS INFORMATION AND
!            COMPUTE VERTICAL INTERPOLATION FACTORS
!
      DO KLEV=1,NLEV
         ETAF(KLEV) = AF(KLEV)/REFPRE + BF(KLEV)
         ALETAF(KLEV) = LOG( ETAF(KLEV) )
      end do
!
      DO KLEV=2,NLEV
         DALETA(KLEV-1) = 1.0_jprb/( ALETAF(KLEV) - ALETAF(KLEV-1) )
      end do
!
!----------------------------------------------------------------------
!
!*    3.  EXTRAPOLATION ABOVE THE HIGHEST ETA LEVEL
!
!omp parallel do private(jhor,zpf1)
      DO JHOR=1,nlon*nlat
!
         zpf1 = af(1) + bf(1)*ps(jhor)

         IF( PRES.LE.zpf1 ) THEN
             XPRES(JHOR) = X(JHOR,1)
         ENDIF
!
      end do
!omp end parallel
!
!----------------------------------------------------------------------
!
!     4. INTERPOLATION BETWEEN TWO ETA LEVELS
!
      DO KLEV=2,NLEV
!
         DO JHOR=1,nlon*nlat
!
            zpfm = af(klev-1) + bf(klev-1)*ps(jhor)
            zpf0 = af(klev  ) + bf(klev  )*ps(jhor)

               IF( PRES .GT. zpfm  .AND.                                &
     &             PRES .LE. zpf0           ) THEN
!
                  ZALETA =  LOG( ETAF(KLEV-1) +                         &
     &                   ( PRES - zpfm )/                               &
     &                   ( zpf0 - zpfm )*                               &
     &                ( ETAF(KLEV) - ETAF(KLEV-1) )   )
!
                  XPRES(JHOR) = X(JHOR,KLEV) +                          &
     &                  ( ALETAF(KLEV) - ZALETA )*                      &
     &                    DALETA(KLEV-1)*                               &
     &                  ( X(JHOR,KLEV-1) -                              &
     &                    X(JHOR,KLEV)     )
!
               ENDIF
!
            end do
!
         end do
!
!--------------------------------------------------------------------
!
!*    5.0  EXTRAPOLATION BELOW THE LOWEST MODEL LEVEL
!
      DO JHOR=1,nlon*nlat
!
         zpfn = af(nlev) + bf(nlev)*ps(jhor)
!
         IF( PRES.GE.zpfn ) THEN
            XPRES(JHOR)=X(JHOR,NLEV)
         ENDIF
!
      end do
!
!--------------------------------------------------------------------
!
!     6.0  CARRY OUT REQUIRED RE-SCALING OF OUTPUT
!
      DO JHOR=1,nlon*nlat
         XPRES(JHOR) = XPRES(JHOR)*SCALE
      end do
!
!---------------------------------------------------------------------
!
      RETURN
      END
