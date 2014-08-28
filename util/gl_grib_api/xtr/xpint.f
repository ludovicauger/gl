c Library:ver $RCSfile: xpint.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: xpint.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:04  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE XPINT(PS,X,NLON,NLAT,NLEV,
     X           TOPLEV,
     X           PRES,XPRES,SCALE,
     X           AF,BF)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
C----------------------------------------------------------------
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb)     PS(NLON*NLAT),
     X          X(NLON*NLAT,TOPLEV:NLEV),
     X         PRES,
     X     XPRES(NLON*NLAT),SCALE
      REAL(KIND=jprb) AF(NLEV),BF(NLEV)
C
C-----------------------------------------------------------------------
C
C     0.1 LOCAL WORK SPACE AND LOCAL VARIABLES
C
C-------------------------------------------------------------------
C
      REAL(KIND=jprb) ETAF(TOPLEV:NLEV),ALETAF(TOPLEV:NLEV),
     X                DALETA(TOPLEV:NLEV),ZALETA
C
      INTEGER(KIND=jpim) JHOR,KLEV
C
      real(kind=jprb) refpre,zpf1,zpfm,zpf0,zpfn
c
c----------------------------------------------------------------------
c
      refpre = 101350.0_jprb
c
C----------------------------------------------------------------------
C
C      2.0   EXTRACT ETA LEVELS INFORMATION AND
C            COMPUTE VERTICAL INTERPOLATION FACTORS
C
      DO KLEV=TOPLEV,NLEV
         ETAF(KLEV) = AF(KLEV)/REFPRE + BF(KLEV)
         ALETAF(KLEV) = LOG( ETAF(KLEV) )
      end do
C
      DO KLEV=TOPLEV+1,NLEV
         DALETA(KLEV-1) = 1.0_jprb/( ALETAF(KLEV) - ALETAF(KLEV-1) )
      end do
C
C----------------------------------------------------------------------
C
C*    3.  EXTRAPOLATION ABOVE THE HIGHEST ETA LEVEL
C
      DO JHOR=1,nlon*nlat
c
         zpf1 = af(TOPLEV) + bf(TOPLEV)*ps(jhor)

         IF( PRES.LE.zpf1 ) THEN
             XPRES(JHOR) = X(JHOR,TOPLEV)
         ENDIF
c
      end do
C
C----------------------------------------------------------------------
C
C     4. INTERPOLATION BETWEEN TWO ETA LEVELS
C
      DO KLEV=TOPLEV+1,NLEV
C
         DO JHOR=1,nlon*nlat
C
            zpfm = af(klev-1) + bf(klev-1)*ps(jhor)
            zpf0 = af(klev  ) + bf(klev  )*ps(jhor)

               IF( PRES .GT. zpfm  .AND.
     X             PRES .LE. zpf0           ) THEN
C
                  ZALETA =  LOG( ETAF(KLEV-1) +
     X                   ( PRES - zpfm )/
     X                   ( zpf0 - zpfm )*
     X                ( ETAF(KLEV) - ETAF(KLEV-1) )   )
C
                  XPRES(JHOR) = X(JHOR,KLEV) +
     X                  ( ALETAF(KLEV) - ZALETA )*
     X                    DALETA(KLEV-1)*
     X                  ( X(JHOR,KLEV-1) -
     X                    X(JHOR,KLEV)     )
C
               ENDIF
c
            end do
c
         end do
C
C--------------------------------------------------------------------
C
C*    5.0  EXTRAPOLATION BELOW THE LOWEST MODEL LEVEL
C
      DO JHOR=1,nlon*nlat
C
         zpfn = af(nlev) + bf(nlev)*ps(jhor)
c
         IF( PRES.GE.zpfn ) THEN
            XPRES(JHOR)=X(JHOR,NLEV)
         ENDIF
C
      end do
C
C--------------------------------------------------------------------
C
C     6.0  CARRY OUT REQUIRED RE-SCALING OF OUTPUT
C
      DO JHOR=1,nlon*nlat
         XPRES(JHOR) = XPRES(JHOR)*SCALE
      end do
C
C---------------------------------------------------------------------
C
      RETURN
      END
