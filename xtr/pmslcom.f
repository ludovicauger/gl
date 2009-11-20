c Library:ver $RCSfile: pmslcom.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: pmslcom.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:01  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE PMSLCOM(PS,FIS,T,TS,PSL,NLON,NLAT,NLEV)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb) PS(NLON*NLAT),FIS(NLON*NLAT),
     X      T(NLON*NLAT,NLEV),
     X     TS(NLON*NLAT),
     X     PSL(NLON*NLAT)
C
C-----------------------------------------------------------------------
C
C
      REAL(KIND=jprb) TLAPSE,TSTAR,ALFA,TZERO,ARG,RAIR,GRAVIT
      INTEGER(KIND=jpim) KHOR,NHOR
C
C-----------------------------------------------------------------------
C
C*   1.0   INITALIZE LOCAL CONSTANTS
C
      RAIR   =  287.04
      GRAVIT =  9.80665
      TLAPSE = 0.0065
      NHOR   = NLON*NLAT
C
C-----------------------------------------------------------------------
C
C*   2.0   START LOOP OVER ALL GRID-POINTS
C
      DO 2000 KHOR=1,NHOR
C
C*       2.1 SURFACE TEMPERATURE
C*           AND TEMP.REDUCTION FACTOR
C
      TSTAR = TS(KHOR)
C
      IF( TSTAR.LT.255.0 ) THEN
C
C*       2.2  PREVENT TOO HIGH PRESSURES
C*            UNDER COLD TERRAIN
C
         TSTAR = 0.5*( TSTAR + 255. )
         ALFA = TLAPSE*RAIR/GRAVIT
C
      ELSE
C
C*       2.3  TRIAL EXTRA-POLATION OF SEA-LEVEL
C             TEMPERATURE
C
         TZERO = TSTAR + TLAPSE*FIS(KHOR)/GRAVIT
C
         IF( TZERO.GT.290.5 ) THEN
C
C*       2.4 PREVENT TOO LOW PRESSURES UNDER
C            HOT TERRAIN
C
            IF( TSTAR.LE.290.5 ) THEN
               ALFA = RAIR*(290.5-TSTAR)/FIS(KHOR)
            ELSE
               ALFA = 0.
               TSTAR = 0.5*(290.5+TSTAR)
            ENDIF
C
         ELSE
C
C*       2.5 NORMAL TEMP.REDUCTION FACTOR
C
            ALFA = TLAPSE*RAIR/GRAVIT
C
         ENDIF
C
      ENDIF
C
C*        2.6 COMPUTE SEA-LEVEL PRESSURE
C*            END LOOP OVER GRIDPOINTS
C
      ARG = FIS(KHOR)/RAIR/TSTAR
      PSL(KHOR) = PS(KHOR)*
     X                 EXP( ARG*( 1. - 0.5*ALFA*ARG +
     X                            1./3.*(ALFA*ARG)**2 ) )
C
 2000 CONTINUE
C
C-----------------------------------------------------------------------
C
      RETURN
      END
