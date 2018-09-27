! Library:ver $RCSfile: pmslcom.F,v $, $Revision: 3.2 $
! checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $
! $State: Exp $, $Locker:  $
! $Log: pmslcom.F,v $
! Revision 3.2  2000/02/24 09:46:42  ksm
! ""
!
! Revision 3.1  1999/09/21 12:38:01  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE PMSLCOM(PS,FIS,TS,PSL,NLON,NLAT)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
      INTEGER(KIND=jpim) NLON,NLAT
      REAL(KIND=jprb) PS(NLON*NLAT),FIS(NLON*NLAT),                     &
     &     TS(NLON*NLAT),                                               &
     &     PSL(NLON*NLAT)
!
!-----------------------------------------------------------------------
!
!
      REAL(KIND=jprb) TLAPSE,TSTAR,ALFA,TZERO,ARG,RAIR,GRAVIT
      INTEGER(KIND=jpim) KHOR,NHOR
!
!-----------------------------------------------------------------------
!
!*   1.0   INITALIZE LOCAL CONSTANTS
!
      RAIR   =  287.04_jprb
      GRAVIT =  9.80665_jprb
      TLAPSE = 0.0065_jprb
      NHOR   = NLON*NLAT
!
!-----------------------------------------------------------------------
!
!*   2.0   START LOOP OVER ALL GRID-POINTS
!
      DO 2000 KHOR=1,NHOR
!
!*       2.1 SURFACE TEMPERATURE
!*           AND TEMP.REDUCTION FACTOR
!
      TSTAR = TS(KHOR)
!
      IF( TSTAR .LT. 255.0_jprb ) THEN
!
!*       2.2  PREVENT TOO HIGH PRESSURES
!*            UNDER COLD TERRAIN
!
         TSTAR = 0.5_jprb*( TSTAR + 255._jprb )
         ALFA = TLAPSE*RAIR/GRAVIT
!
      ELSE
!
!*       2.3  TRIAL EXTRA-POLATION OF SEA-LEVEL
!             TEMPERATURE
!
         TZERO = TSTAR + TLAPSE*FIS(KHOR)/GRAVIT
!
         IF( TZERO .GT. 290.5_jprb ) THEN
!
!*       2.4 PREVENT TOO LOW PRESSURES UNDER
!            HOT TERRAIN
!
            IF( TSTAR.LE.290.5_jprb ) THEN
               ALFA = RAIR*(290.5_jprb-TSTAR)/FIS(KHOR)
            ELSE
               ALFA = 0._jprb
               TSTAR = 0.5_jprb*(290.5_jprb+TSTAR)
            ENDIF
!
         ELSE
!
!*       2.5 NORMAL TEMP.REDUCTION FACTOR
!
            ALFA = TLAPSE*RAIR/GRAVIT
!
         ENDIF
!
      ENDIF
!
!*        2.6 COMPUTE SEA-LEVEL PRESSURE
!*            END LOOP OVER GRIDPOINTS
!
      ARG = FIS(KHOR)/RAIR/TSTAR
      PSL(KHOR) = PS(KHOR)*                                             &
     &                 EXP( ARG*( 1._jprb - 0.5_jprb*ALFA*ARG +         &
     &                            1._jprb/3._jprb*(ALFA*ARG)**2 ) )
!
 2000 CONTINUE
!
!-----------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE PMSLCOM
