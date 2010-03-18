c Library:ver $RCSfile: fipint.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: fipint.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:03  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE FIPINT(FI,PS,FIS,TS,T,NLON,NLAT,NLEV,
     X                  PRES,FIPRES,
     X                  AH,BH,BF)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
C---------------------------------------------------------------------
C
C*    0.1 INPUT AND OUTPUT VARIABLES
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb)      FI(NLON*NLAT,NLEV+1),
     X          PS(NLON*NLAT),
     X         FIS(NLON*NLAT),
     X          TS(NLON*NLAT),
     X           T(NLON*NLAT,NLEV),
     X        PRES,
     X      FIPRES(NLON*NLAT),
     X          AH(NLEV+1),
     X          BH(NLEV+1),
     X          BF(NLEV)
C
C-----------------------------------------------------------------------
C
C*     0.3 WORK SPACE AND LOCAL VARIABLES
C
      REAL(KIND=jprb) ETAH(NLEV+1),ALETAH(NLEV+1),DALEHI(NLEV)
C
      INTEGER(KIND=jpim) JHOR,JLEV
      REAL(KIND=jprb) REFPRE,ALETA,TSTAR,ALFA,TZERO,TLAPSE,ALSINT
      real(kind=jprb) zph1,zph0,zphm,zphn,zph2
      real(kind=jprb) gravit,rair
C
C-----------------------------------------------------------------------
C
C      1.0 SET SOME LOCAL CONSTANTS AND CHECK INPUT
C
      REFPRE = 101350.0_jprb
      TLAPSE = 0.0065_jprb
      gravit = 9.80665_jprb
      rair   = 287.04_jprb
C
C-----------------------------------------------------------------------
C
C*     2.0 INITALIZE VERTICAL INTEGRATION WEIGHTS
C
      DO JLEV=1,NLEV+1
         ETAH(JLEV) = AH(JLEV)/REFPRE + BH(JLEV)
         ALETAH(JLEV) =  LOG( ETAH(JLEV) )
      end do
C
      DO JLEV=2,NLEV+1
         DALEHI(JLEV-1) = 1._jprb/( ALETAH(JLEV) - ALETAH(JLEV-1) )
      end do
C
C-----------------------------------------------------------------------
C
C*     3.0 LOOP OVER ALL HORIZONTAL GRIDPOINTS AND DO, IF NEEDED,
C*         EXTRAPOLATION ABOVE THE HIGHEST MODEL HALF LEVEL
C
      DO JHOR=1,nlon*nlat
C
         zph1 = ah(1) + bh(1)*ps(jhor)
         zph2 = ah(2) + bh(2)*ps(jhor)
c
         IF( PRES.LE.zph1 ) THEN
C
            ALETA =  LOG( ETAH(1) +
     X          ( ETAH(2) - ETAH(1) )*
     X            ( zph1 - PRES )/
     X            ( zph1 - zph2 )    )
C
            FIPRES(JHOR) = FI(JHOR,1) +
     X               ( ALETAH(1) - ALETA )*DALEHI(1)*
     X               ( FI(JHOR,1) - FI(JHOR,2) )
C
         ENDIF
C
      end do
C
C-----------------------------------------------------------------------
C
C*     4.0 LOOP OVER ALL HORIZONTAL GRIDPOINTS AND DO, IF NEEDED,
C*         INTERPOLATION BETWEEN TWO MODEL HALF LEVELS
C
      DO JLEV=2,NLEV+1
C
          DO JHOR=1,nlon*nlat
C
             zphm = ah(jlev-1) + bh(jlev-1)*ps(jhor)
             zph0 = ah(jlev)   + bh(jlev  )*ps(jhor)
c
             IF( PRES.GT.zphm .AND.
     X           PRES.LE.zph0        ) THEN
C
                ALETA = LOG( ETAH(JLEV-1) +
     X                ( PRES - zphm )*
     X                ( ETAH(JLEV)-ETAH(JLEV-1) )/
     X                ( zph0 - zphm )                   )
C
                FIPRES(JHOR) = FI(JHOR,JLEV) +
     X            ( ALETAH(JLEV) - ALETA )*
     X              DALEHI(JLEV-1)*
     X            ( FI(JHOR,JLEV-1) -
     X              FI(JHOR,JLEV)     )
C
            ENDIF
C
         end do
c
      end do
C
C-----------------------------------------------------------------------
C
C*     5.0 LOOP OVER ALL HORIZONTAL GRIDPOINTS AND DO, IF NEEDED,
C*         EXTRAPOLATION BELOW THE GROUND
C
      DO JHOR=1,nlon*nlat
C
         IF( PRES .GT. ps(jhor) ) THEN
C
C*       5.1 EXTRACT THE  SURFACE TEMPERATURE
C
            TSTAR = TS(JHOR)
C
C*           5.1.1 DETERMINE TEMPERATURE REDUCTION FACTOR
C
            IF( TSTAR .LT. 255.0_jprb ) THEN
C
C*               5.1.1.1  PREVENT TOO HIGH PRESSURES
C*                        UNDER COLD TERRAIN
C
               TSTAR = 0.5_jprb*( TSTAR + 255._jprb )
               ALFA = TLAPSE*RAIR/GRAVIT
C
            ELSE
C
C*                5.1.1.2 TRIAL EXTRAPOLATION OF
C*                        OF SEA-LEVEL TEMPERATURE
C
               TZERO = TSTAR + TLAPSE*FIS(JHOR)/GRAVIT
C
               IF( TZERO .GT. 290.5_jprb ) THEN
C
C*                    5.1.1.2.1  PREVENT TOO LOW PRESSURES
C*                               UNDER HOT TERRAIN
C
                  IF( TSTAR.LE.290.5_jprb ) THEN
                     ALFA = RAIR*(290.5_jprb-TSTAR)/FIS(JHOR)
                  ELSE
                     ALFA = 0._jprb
                     TSTAR = 0.5_jprb*(290.5_jprb+TSTAR)
                  ENDIF
C
               ELSE
C
C*                    5.1.1.2.2  NORMAL TEMP.REDUCTION FACTOR
C
                  ALFA = TLAPSE*RAIR/GRAVIT
C
               ENDIF
C
            ENDIF
C
C*       5.2 EXTRAPOLATION OF GEOPOTENTIAL BELOW THE SURFACE
C
            ALSINT =  LOG( PRES/PS(JHOR) )
            FIPRES(JHOR) = FIS(JHOR) -
     X          RAIR*TSTAR*ALSINT*( 1._jprb + 0.5_jprb*ALFA*ALSINT +
     X                              1._jprb/6._jprb*(ALFA*ALSINT)**2 )
C
         ENDIF
C
      end do
C
C-----------------------------------------------------------------
C
C
      RETURN
      END
