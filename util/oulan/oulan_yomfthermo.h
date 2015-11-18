!
!  CD YOMFTHERMO : comdeck contenant les functions ilnine des fonctions
!  -------------   thermodynamiques
!  Auteur        : Ph. Caille                                  11/97
!-----------------------------------------------------------------------
!  fonctions thermodynamiques absolues
!  -----------------------------------
!  RLV : chaleur latente de vaporisation
!  RLS : chaleur latente de sublimation
!  RLF : chaleur latente de fusion
!  ESW : saturation en presence d'eau
!  ESS : saturation en presence de glace
!  ES  : saturation (si T > RTT eau, si T < RTT glace)
!
!  PTARG : temperature
!
      RLV(PTARG) = RLVTT + ( RCPV - RCW ) * ( PTARG - RTT )
      RLS(PTARG) = RLSTT + ( RCPV - RCS ) * ( PTARG - RTT )
      RLF(PTARG) = RLS(PTARG) - RLV(PTARG)
      ESW(PTARG) = EXP( RALPW - RBETW/PTARG - RGAMW*LOG(PTARG) )
      ESS(PTARG) = EXP( RALPS - RBETS/PTARG - RGAMS*LOG(PTARG) )
      ES (PTARG) = EXP(                                                 &
     &           (RALPW+RALPD*MAX(0.,SIGN(1.,RTT-PTARG)))               &
     &          -(RBETW+RBETD*MAX(0.,SIGN(1.,RTT-PTARG)))/PTARG         &
     &          -(RGAMW+RGAMD*MAX(0.,SIGN(1.,RTT-PTARG)))*LOG(PTARG))
!-----------------------------------------------------------------------
!  fonctions thermodynamiques definies de la physique
!
!  Tension de vapeur saturante
!  ---------------------------
!  PTARG   : temperature
!  PDELARG : 0 si eau, quel que soit PTARG
!            1 si glace, quel que soit PTARG
!
      FOEW ( PTARG,PDELARG ) = EXP (                                    &
     &     ( RALPW+PDELARG*RALPD )                                      &
     &   - ( RBETW+PDELARG*RBETD ) / PTARG                              &
     &   - ( RGAMW+PDELARG*RGAMD ) * LOG(PTARG) )
!
!  fonction derive du logarithme neperien de la precedente
!  -------------------------------------------------------
!  PTARG   : temperature
!  PDELARG : 0 si eau, quel que soit PTARG
!            1 si glace, quel que soit PTARG
!
      FODLEW ( PTARG,PDELARG ) = (                                      &
     &       ( RBETW+PDELARG*RBETD )                                    &
     &     - ( RGAMW+PDELARG*RGAMD ) * PTARG )                          &
     &     / ( PTARG*PTARG )
!
!  Humidite specifique saturante
!  -----------------------------
!  PESPFAR : rapport FOEW sur pression
!
      FOQS ( PESPFAR ) = PESPFAR / ( 1.+RETV*MAX(0.,(1.-PESPFAR)) )
!
!  fonction derivee en temperature de la precedente (FOQS)
!  -------------------------------------------------------
!  PQSFARG : FOQS
!  PESPFAR : rapport FOEW sur pression
!  PDLEFAR : FODLEW
!
      FODQS ( PQSFARG,PESPFAR,PDLEFAR ) = ( PQSFARG                     &
     &    * (1.-PQSFARG)*PDLEFAR ) / (1.-PESPFAR)
!
!  Chaleur latente
!  ---------------
!  PTARG   : temperature
!  PDELARG : 0 si eau, quel que soit PTARG
!            1 si glace, quel que soit PTARG
!
      FOLH ( PTARG,PDELARG ) =  RV * (                                  &
     &     ( RBETW+PDELARG*RBETD )                                      &
     &   - ( RGAMW+PDELARG*RGAMD ) * PTARG )
!-----------------------------------------------------------------------
