!*
!     ------------------------------------------------------------------
#ifdef DOC

!     AVIS AUX GENS DE LA PHYSIQUE :
!     WARNING TO PHYSICS PEOPLE    :
!     CA COMMENCE A URGER D' AVOIR L'ADJOINT DE LA PHYSIQUE  !
!     THE ADJOINT OF PHYSICS STARTS TO BE DESPERATELY NEEDED !
!     JE VEUX BIEN EN FAIRE UN CHOUIA MAIS C'EST BIEN POUR
!     VOUS FAIRE PLAISIR.
!     I ACCEPT TO CODE A SMALL CHOUIA BUT IT IS REALLY TO
!     PLEASE YOU

!     CE CHOUIA FAIT EFFECTIVEMENT PLAISIR!
!     I ENJOYED REALLY THIS CHOUIA!
!     ------------------------------------------------------------------
#endif
!     FUNCTION FOR COMPUTATION OF Es (adjoint)
!         INPUT : PTARA = TEMPERATURE
!                 PDELARA = 0 for water
!                           1 for ice(snow)
REAL_B :: FOEWAD
REAL_B :: PTARA,PTARG5,PDELARA 
FOEWAD(PTARA,PTARG5,PDELARA ) = FOEW( PTARG5,PDELARA) *&
     &( ( RBETW+PDELARA*RBETD ) / PTARG5**2 &
      &-( RGAMW+PDELARA*RGAMD ) /PTARG5) * PTARA


!     FUNCTION FOR SATURATED SPECIFIC HUMIDITY (adjoint)
!        INPUT : PESPFAA = FOEW DIVIDED BY PRESSURE
!              : PESPFAR5 = TRAJECTORY FOR THE SAME
REAL_B :: FOQSAD
REAL_B :: PESPFAA,PESPFAR5
FOQSAD(PESPFAA,PESPFAR5) = MERGE((_ONE_+RETV)/&
                                &(_ONE_+RETV*(_ONE_-PESPFAR5))**2 &
                               &,_ONE_ &
                               &,(_ONE_-PESPFAR5) > 0)&
                        &* PESPFAA


!     FUNCTION FOR COMPUTATION OF LATENT HEAT (adjoint)
!        INPUT : PTARA = TEMPERATURE
!                PDELARA = 0 if it is for water
!                          1 if it is for ice (snow)
REAL_B :: FOLHAD 
FOLHAD( PTARA,PDELARA ) =  RV * (&
  &- ( RGAMW+PDELARA*RGAMD ) * PTARA )


!     FUNCTION FOR COMPUTATION OF DERIVATION OF NATURAL LOGARITH
!     OF Es (adjoint)
!        INPUT : PTARA = TEMPERATURE
!                PDELARA = 0 if it is for water
!                          1 if it is for ice(snow)
REAL_B :: FODLEWAD
FODLEWAD( PTARA,PTARG5,PDELARA ) =&
      &((RGAMW+PDELARA*RGAMD)*PTARG5 &
    &- 2*(RBETW+PDELARA*RBETD))*PTARA &
    &/ (PTARG5**3)

!     FUNCTION FOR DERIVATION OF SATURATED SPECIFIC HUMIDITY(adjoint)
!        INPUT : PQSFARA = FOQS
!                PESPFAA = FOEW DIVIDED BY PRESSURE
!                PDLEFAR = FODLEW.
REAL_B :: FODQSAD1,FODQSAD2,FODQSAD3
REAL_B :: PQSFARA,PQSFARG5,PDLEFAR5
FODQSAD1(PQSFARA,PQSFARG5,PESPFAR5,PDLEFAR5)=&
    &(_ONE_-2*PQSFARG5)*PDLEFAR5*PQSFARA &
    &/(_ONE_-PESPFAR5)

FODQSAD2(PQSFARG5,PESPFAA,PESPFAR5,PDLEFAR5)=&
    &(PQSFARG5-PQSFARG5**2)*PDLEFAR5*PESPFAA &
    &/((_ONE_-PESPFAR5)**2)

FODQSAD3(PQSFARG5,PESPFAR5,PDLEFAR,PDLEFAR5)=&
    &(PQSFARG5-PQSFARG5**2)*PDLEFAR &
    &/(_ONE_-PESPFAR5)
!   ------------------------------------------------------------------


