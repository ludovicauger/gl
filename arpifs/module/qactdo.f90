      MODULE QACTDO

      IMPLICIT NONE
      SAVE

!--------------------------------------------------------------------
!  CD QACTDO : Contient les variables logiques controlant le choix
!  ---------   des observations utilisees dans CANARI
!  Auteur                : C. Blondin    03/90
!  Derniere modification : Ph. Caille    10/90  03/96
!--------------------------------------------------------------------

!  LADXX et LADxxy   : formes generiques des variables logiques

!   avec xx = type d'observations
!      SY=SYNOP   AI=AIREP   SB=SATOB   DR=DRIBU   TP=TEMP
!      PL=PILOT   ST=SATEM   PB=PAOB    SC=scatte. RA=radiances

!         y = sous type (chiffre) ou zone/satellite (lettre)

!  Tableau recapitulatif

!       -----------------------------------------------------------
!    y |     1     |     2     |     3     |     4     |     5     |
!  xx  |-----------|-----------|-----------|-----------|-----------|
!      |           |           |           |           |           |
!  SY  |   SYNOP   |   SHIP    |   SYNOR   |   autre   |           |
!  AI  |   AIREP   |   AMDAR   |    ACAR   |           |           |
!  SB  | METEOSAT  | sat indien| sat japon.|    GOES   |   autre   |
!  DR  |   BUOY    |   BATHY   |   TESAC   |    SST    |           |
!  TP  |   TEMP    |TEMP simule|           |           |           |
!  PL  |   PILOT   | prof. vent|           |           |           |
!  ST  | ST 500km  | ST 250 km |    TOVS   |           |           |
!  PB  |   PAOB    |           |           |           |           |
!  SC  | Scatter.  |           |           |           |           |
!  RA  | radiances |           |           |           |           |
!       -----------------------------------------------------------

!--------------------------------------------------------------------
      LOGICAL LADSY 
      LOGICAL LADSY1 
      LOGICAL LADSY2 
      LOGICAL LADSY3 
      LOGICAL LADSY4 
      LOGICAL LADAI 
      LOGICAL LADAI1 
      LOGICAL LADAI2 
      LOGICAL LADAI3 
      LOGICAL LADSB 
      LOGICAL LADSB1 
      LOGICAL LADSB2 
      LOGICAL LADSB3 
      LOGICAL LADSB4 
      LOGICAL LADSB5 
      LOGICAL LADDR 
      LOGICAL LADDR1 
      LOGICAL LADDR2 
      LOGICAL LADDR3 
      LOGICAL LADDR4 
      LOGICAL LADTP 
      LOGICAL LADTP1 
      LOGICAL LADTP2 
      LOGICAL LADPL 
      LOGICAL LADPL1 
      LOGICAL LADPL2 
      LOGICAL LADST 
      LOGICAL LADST1 
      LOGICAL LADST2 
      LOGICAL LADST3 
      LOGICAL LADPB 
      LOGICAL LADPB1 
      LOGICAL LADSC 
      LOGICAL LADSC1 
      LOGICAL LADRA 
      LOGICAL LADRA1 
      END MODULE QACTDO
