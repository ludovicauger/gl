!--------------------------------------------------------------------
!  NA NACTDO : Contient les variables logiques controlant le choix
!  ---------   des observations utilisees dans CANARI
!  Auteur       : C. Blondin  03/90
!  modification : Ph. Caille  01/92  03/96
!--------------------------------------------------------------------
#ifdef DOC
!
!  LADxx et LADxxy  : formes generiques des variables logiques
!
!   avec xx = type d'observations
!      SY=SYNOP   AI=AIREP   SB=SATOB   DR=DRIBU   TP=TEMP
!      PL=PILOT   ST=SATEM   PB=PAOB    SC=scatte. RA=radiances
!
!         y = sous type
!
!  Tableau recapitulatif
!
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
!
!--------------------------------------------------------------------
#endif
      NAMELIST / NACTDO /
     &   LADSY , LADSY1 , LADSY2 , LADSY3 , LADSY4 ,
     &   LADAI , LADAI1 , LADAI2 , LADAI3 ,
     &   LADSB , LADSB1 , LADSB2 , LADSB3 , LADSB4 , LADSB5 ,
     &   LADDR , LADDR1 , LADDR2 , LADDR3 , LADDR4 ,
     &   LADTP , LADTP1 , LADTP2 , 
     &   LADPL , LADPL1 , LADPL2 ,
     &   LADST , LADST1 , LADST2 , LADST3 ,
     &   LADPB , LADPB1 ,
     &   LADSC , LADSC1 ,
     &   LADRA , LADRA1
