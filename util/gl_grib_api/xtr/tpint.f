c Library:ver $RCSfile: tpint.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: tpint.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:04  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE TPINT(T,PS,TS,FIS,NLON,NLAT,NLEV,
     X                 TOPLEV,
     X                 PRES,TPRES,AF,BF)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
C----------------------------------------------------------------------
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb) PRES
      REAL(KIND=jprb)      T(NLON*NLAT,TOPLEV:NLEV),
     X         PS(NLON*NLAT),
     X         TS(NLON*NLAT),
     X        FIS(NLON*NLAT),
     X      TPRES(NLON*NLAT),
     X         AF(NLEV),
     X         BF(NLEV)
C
C-----------------------------------------------------------------------
C
c     local declararations
c
      REAL(KIND=jprb) ETAF(TOPLEV:NLEV),
     x                ALETAF(TOPLEV:NLEV),DALEFI(TOPLEV:NLEV-1)
C
      INTEGER(KIND=jpim) JHOR,JLEV
      REAL(KIND=jprb) TSTAR,ALSINT,FISDVG,ALFA,TZERO,TPLAT,TZPRIM,
     x                ZALETA,TLAPSE
      real(kind=jprb) refpre,zpf1,zpfn,zpfm,zpf0
      real(kind=jprb) gravit,rair
C
C-----------------------------------------------------------------------
C
C*      1.0 INITIALIZATION
C
      TLAPSE = 0.0065_jprb
      refpre = 101350.0_jprb
      gravit = 9.80665_jprb
      rair   = 287.04_jprb
C
C-----------------------------------------------------------------------
C
C*      2.0  COMPUTE VERTICAL INTERPOLATION FACTORS
C
      DO JLEV=TOPLEV,NLEV
          ETAF(JLEV) = AF(JLEV)/REFPRE + BF(JLEV)
          ALETAF(JLEV) =  LOG(ETAF(JLEV))
      END DO
C
      DO JLEV=TOPLEV+1,NLEV
         DALEFI(JLEV-1) = 1.0_jprb/( ALETAF(JLEV) - ALETAF(JLEV-1) )
      END DO
C
C-----------------------------------------------------------------------
C
C*      3.0  EXTRAPOLATION ABOVE THE HIGHEST MODEL LEVEL
C
      DO JHOR=1,nlon*nlat
C
         zpf1 = af(TOPLEV) + bf(TOPLEV)*ps(jhor)
         IF( PRES.LE.zpf1 ) THEN
            TPRES(JHOR) = T(JHOR,TOPLEV)
         ENDIF
C
      end do
C
C-----------------------------------------------------------------------
C
C*      4.0  EXTRAPOLATION BELOW THE LOWEST MODEL LEVEL
C
      DO JHOR=1,nlon*nlat
C
C*        4.1 EXTRACT SURFACE TEMPERATURE
C
         TSTAR = TS(JHOR)
C
         zpfn = af(nlev) + bf(nlev)*ps(jhor)
C
         IF( PRES.GE.zpfn .AND.
     X       PRES.LE.PS(JHOR)                 ) THEN
C
C*        4.2 INTERPOLATION BETWEEN GROUND AND LOWEST MODEL LEVEL
C
            TPRES(JHOR) = ( (PS(JHOR)-PRES)*
     X                        T(JHOR,NLEV)   +
     X                     (PRES-zpfn)*
     X                       TSTAR             )/
     X                    (PS(JHOR)-zpfn)
C
         ENDIF
C
C*        4.3 EXTRAPOLATION BELOW THE GROUND
C
         IF( PRES.GT.PS(JHOR) ) THEN
C
            ALSINT = LOG( PRES/PS(JHOR) )
            FISDVG = FIS(JHOR)/GRAVIT
            ALFA = TLAPSE*RAIR/GRAVIT
            IF( FISDVG .GT. 2000._jprb ) THEN
               TZERO = TSTAR + TLAPSE*FISDVG
               TPLAT =   MIN(TZERO,298._jprb)
               IF( FISDVG .GT. 2500 ) THEN
                  TZPRIM = TPLAT
               ELSE
                  TZPRIM = 0.002_jprb*( (2500._jprb-FISDVG)*TZERO +
     X                          (FISDVG-2000._jprb)*TPLAT   )
               ENDIF
               ALFA = RAIR*(TZPRIM-TSTAR)/FIS(JHOR)
            ENDIF
            TPRES(JHOR) =
     X        TSTAR*( 1.0_jprb + ALFA*ALSINT +
     X                0.5_jprb*( ALFA*ALSINT )**2  +
     X                1._jprb/6._jprb*( ALFA*ALSINT )**3 )
C
         ENDIF
C
      end do
C
C-------------------------------------------------------------------
C
C       5.0 INTERPOLATION BETWEEN TWO MODEL LEVELS
C
      DO JLEV=TOPLEV+1,NLEV
C
         DO JHOR=1,nlon*nlat
C
            zpfm = af(jlev-1) + bf(jlev-1)*ps(jhor)
            zpf0 = af(jlev  ) + bf(jlev  )*ps(jhor)
c
            IF( PRES.GT.zpfm .AND.
     X          PRES.LE.zpf0         ) THEN
C
               ZALETA = LOG( ETAF(JLEV-1) +
     X                  ( PRES - zpfm )/
     X                  ( zpf0 - zpfm )*
     X             ( ETAF(JLEV) - ETAF(JLEV-1) )        )
C
               TPRES(JHOR) = T(JHOR,JLEV-1) +
     X              ( ZALETA - ALETAF(JLEV-1) )*
     X                    DALEFI(JLEV-1)*
     X              ( T(JHOR,JLEV) - T(JHOR,JLEV-1) )
C
            ENDIF
C
         end do
c
      end do
c
C---------------------------------------------------------------------
C
      RETURN
      END
