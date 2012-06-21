C*
C     ------------------------------------------------------------------
#ifdef DOC
C
C     AVIS AUX GENS DE LA PHYSIQUE :
C     WARNING TO PHYSICS PEOPLE    :
C     CA COMMENCE A URGER D' AVOIR L'ADJOINT DE LA PHYSIQUE  !
C     THE ADJOINT OF PHYSICS STARTS TO BE DESPERATELY NEEDED !
C     JE VEUX BIEN EN FAIRE UN CHOUIA MAIS C'EST BIEN POUR
C     VOUS FAIRE PLAISIR.
C     I ACCEPT TO CODE A SMALL CHOUIA BUT IT IS REALLY TO
C     PLEASE YOU
C
C     CE CHOUIA FAIT EFFECTIVEMENT PLAISIR!
C     I ENJOYED REALLY THIS CHOUIA!
C     ------------------------------------------------------------------
#endif
C     FUNCTION FOR COMPUTATION OF Es (adjoint)
C         INPUT : PTARG = TEMPERATURE
C                 PDELARG = 0 for water
C                           1 for ice(snow)
      FOEWAD(PTARG,PTARG5,PDELARG ) = FOEW( PTARG5,PDELARG) *
     S      ( ( RBETW+PDELARG*RBETD ) / PTARG5**2
     S       -( RGAMW+PDELARG*RGAMD ) /PTARG5) * PTARG
C
C
C     FUNCTION FOR SATURATED SPECIFIC HUMIDITY (adjoint)
C        INPUT : PESPFAR = FOEW DIVIDED BY PRESSURE
C              : PESPFAR5 = TRAJECTORY FOR THE SAME
      FOQSAD(PESPFAR,PESPFAR5) = MERGE((1.+RETV)/
     S                                 (1.+RETV*(1.-PESPFAR5))**2
     S                                ,1.
     S                                ,(1.-PESPFAR5).GT.0)
     S                         * PESPFAR
C
C
C     FUNCTION FOR COMPUTATION OF LATENT HEAT (adjoint)
C        INPUT : PTARG = TEMPERATURE
C                PDELARG = 0 if it is for water
C                          1 if it is for ice (snow)
      FOLHAD( PTARG,PDELARG ) =  RV * (
     *   - ( RGAMW+PDELARG*RGAMD ) * PTARG )
C
C
C     FUNCTION FOR COMPUTATION OF DERIVATION OF NATURAL LOGARITH
C     OF Es (adjoint)
C        INPUT : PTARG = TEMPERATURE
C                PDELARG = 0 if it is for water
C                          1 if it is for ice(snow)
      FODLEWAD( PTARG,PTARG5,PDELARG ) =
     S       ((RGAMW+PDELARG*RGAMD)*PTARG5
     S     - 2*(RBETW+PDELARG*RBETD))*PTARG
     S     / (PTARG5**3)
C
C     FUNCTION FOR DERIVATION OF SATURATED SPECIFIC HUMIDITY(adjoint)
C        INPUT : PQSFARG = FOQS
C                PESPFAR = FOEW DIVIDED BY PRESSURE
C                PDLEFAR = FODLEW.
      FODQSAD1(PQSFARG,PQSFARG5,PESPFAR5,PDLEFAR5)=
     S     (1.-2*PQSFARG5)*PDLEFAR5*PQSFARG
     S     /(1.-PESPFAR5)
C
      FODQSAD2(PQSFARG5,PESPFAR,PESPFAR5,PDLEFAR5)=
     S     (PQSFARG5-PQSFARG5**2)*PDLEFAR5*PESPFAR
     S     /((1.-PESPFAR5)**2)
C
      FODQSAD3(PQSFARG5,PESPFAR5,PDLEFAR,PDLEFAR5)=
     S     (PQSFARG5-PQSFARG5**2)*PDLEFAR
     S     /(1.-PESPFAR5)
C   ------------------------------------------------------------------

