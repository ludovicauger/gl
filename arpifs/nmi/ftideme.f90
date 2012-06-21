      FUNCTION FTIDEME(KHMO,KVMO,KVMOD)


      USE YOMDIM   , ONLY : NXMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMNMIB  , ONLY : FREQ2

#ifdef DOC

! Facteur corrigeant la tendance (diabatique) a la derniere iteration
! d'INMN pour les ondes de maree dans le schema d'EMERAUDE
! Correction to be applied to diabatic tendencies at the last iteration
! of NNMI for tidal waves with the EMERAUDE diabatic scheme

! KHMO : mode horizontal (6*NXPEC)                     (horizontal mode)
! KVMO : mode vertical (KVMOD)                         (vertical mode)
! ZFREQP : frequence propre du mode (FREQ2)            (eigenfrequency)
! ZFREQD : frequence de forcage, diurne ou semi-diurne (tidal frequency)
!  ( a -2*OMEGA pres)                                  (both reduced)

#endif
      IMPLICIT LOGICAL (L)

      REAL FTIDEME

      IF ((KVMO.GT.KVMOD).OR.
     &    (KHMO.LE.6*(NXMAX+1)).OR.(KHMO.GT.18*NXMAX)) THEN
        WRITE (NULOUT,999)
 999    FORMAT(' VERIFIER LA DEFINITION DES ONDES DE MAREE')
        FTIDEME= 1.
        RETURN
      ENDIF

      ZFREQP= FREQ2(KHMO,KVMO)
      IF (KHMO.LE.6*(2*NXMAX+1)) THEN
        ZFREQD= -.5
      ELSE
        ZFREQD= -1.
      ENDIF

      ZA= .2
      ZB= SQRT(MAX(0.,1.-((ZFREQP/ZFREQD-1.)/ZA)**2))
      ZFR= (ZFREQD-ZB*ZFREQP)/(1.-ZB)

      FTIDEME= ZFREQP/(ZFREQP-ZFR)
      RETURN
      END
