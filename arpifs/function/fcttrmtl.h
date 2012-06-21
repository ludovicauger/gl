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
!     FUNCTION FOR COMPUTATION OF Es (tangent linear)
!         INPUT : PTART = TEMPERATURE
!                 PDELART = 0 if it is for water
!                           1 if it is for ice(snow)
REAL_B :: FOEWTL
REAL_B :: PTART,PTARG5,PDELART
FOEWTL(PTART,PTARG5,PDELART ) = FOEW( PTARG5,PDELART) *&
     &( ( RBETW+PDELART*RBETD ) / PTARG5**2 &
      &-( RGAMW+PDELART*RGAMD ) /PTARG5) * PTART


!     FUNCTION FOR SATURATED SPECIFIC HUMIDITY (tangent linear)
!        INPUT : PESPFAT = FOEW DIVIDED BY PRESSURE
!              : PESPFAR5 = TRAJECTORY FOR THE SAME
REAL_B :: FOQSTL
REAL_B :: PESPFAT,PESPFAR5
FOQSTL(PESPFAT,PESPFAR5) = MERGE((_ONE_+RETV)/&
                                &(_ONE_+RETV*(_ONE_-PESPFAR5))**2 &
                               &,_ONE_ &
                               &,(_ONE_-PESPFAR5) > 0)&
                        &* PESPFAT


!     FUNCTION FOR COMPUTATION OF LATENT HEAT (tangent linear)
!        INPUT : PTART = TEMPERATURE
!                PDELART = 0 if it is for water
!                          1 if it is for ice (snow)
REAL_B :: FOLHTL
FOLHTL( PTART,PDELART ) =  RV * (&
  &- ( RGAMW+PDELART*RGAMD ) * PTART )


!     FUNCTION FOR COMPUTATION OF DERIVATION OF NATURAL LOGARITH
!     OF Es (tangent linear)
!        INPUT : PTART = TEMPERATURE
!                PDELART = 0 if it is for water
!                          1 if it is for ice(snow)
REAL_B :: FODLEWTL
FODLEWTL( PTART,PTARG5,PDELART ) =&
      &((RGAMW+PDELART*RGAMD)*PTARG5 &
    &- 2*(RBETW+PDELART*RBETD))*PTART &
    &/ (PTARG5**3)

!     FUNCTION FOR DERIVATION OF SATURATED SPECIFIC HUMIDITY
!     (tangent linear)
!        INPUT : PQSFART = FOQS
!                PESPFAT = FOEW DIVIDED BY PRESSURE
!                PDLEFAT = FODLEW.
REAL_B :: FODQSTL
REAL_B :: PQSFART,PQSFARG5,PDLEFAT,PDLEFAR5
FODQSTL(PQSFART,PQSFARG5,PESPFAT,PESPFAR5,PDLEFAT,PDLEFAR5)=&
    &(_ONE_-2*PQSFARG5)*PDLEFAR5*PQSFART/(_ONE_-PESPFAR5)&
   &+(PQSFARG5-PQSFARG5**2)*PDLEFAT/(_ONE_-PESPFAR5)&
   &+(PQSFARG5-PQSFARG5**2)*PDLEFAR5*PESPFAT &
   &/((_ONE_-PESPFAR5)**2)
!  ------------------------------------------------------------------


