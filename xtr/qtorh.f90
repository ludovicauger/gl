      SUBROUTINE QTORH_GL(Q,RH,T,PS,AFULL,BFULL,                        &
     &                 NLON,NLAT,NLEV,TOPLEV)
!
      USE glkind, ONLY: jpim,jprb
      USE konstants, ONLY : epsilo
      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb) Q(NLON*NLAT,TOPLEV:NLEV),                         &
     &    RH(NLON*NLAT,TOPLEV:NLEV),                                    &
     &     T(NLON*NLAT,TOPLEV:NLEV),PS(NLON*NLAT)
      REAL(KIND=jprb) AFULL(NLEV), BFULL(NLEV)
!
!-----------------------------------------------------------------
!
! Saturation vapour pressure tables and functions
 
#include "ESCOM.inc"
#include "ESAT.inc"
 
!
!-----------------------------------------------------------------
!
!     LOCAL VARIABLES
!
      INTEGER(KIND=jpim) KHOR,NHOR,KLEV
      REAL(KIND=jprb) ZPP,ZES
!
!-----------------------------------------------------------------
!
      NHOR  = NLON*NLAT
!
      DO  KLEV=TOPLEV,NLEV
         DO  KHOR=1,NHOR
!
            ZPP = AFULL(KLEV) + PS(KHOR)*BFULL(KLEV)
            ZES = ESATW( T(KHOR,KLEV) )
!
            RH(KHOR,KLEV) = ZPP*Q(KHOR,KLEV)/(EPSILO*ZES)
!
            IF( RH(KHOR,KLEV) .LT. 0._jprb ) RH(KHOR,KLEV) = 0._jprb
!
         end do
!
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE QTORH_GL
