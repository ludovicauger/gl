C--------------------------------------------------------------------
C  NA NACTDO : Contient les variables logiques controlant le choix
C  ---------   des observations utilisees dans CANARI
C  Auteur       : C. Blondin  03/90
C  modification : Ph. Caille  01/92  03/96
C--------------------------------------------------------------------
#ifdef DOC
C
C  LADxx et LADxxy  : formes generiques des variables logiques
C
C   avec xx = type d'observations
C      SY=SYNOP   AI=AIREP   SB=SATOB   DR=DRIBU   TP=TEMP
C      PL=PILOT   ST=SATEM   PB=PAOB    SC=scatte. RA=radiances
C
C         y = sous type
C
C  Tableau recapitulatif
C
C       -----------------------------------------------------------
C    y |     1     |     2     |     3     |     4     |     5     |
C  xx  |-----------|-----------|-----------|-----------|-----------|
C      |           |           |           |           |           |
C  SY  |   SYNOP   |   SHIP    |   SYNOR   |   autre   |           |
C  AI  |   AIREP   |   AMDAR   |    ACAR   |           |           |
C  SB  | METEOSAT  | sat indien| sat japon.|    GOES   |   autre   |
C  DR  |   BUOY    |   BATHY   |   TESAC   |    SST    |           |
C  TP  |   TEMP    |TEMP simule|           |           |           |
C  PL  |   PILOT   | prof. vent|           |           |           |
C  ST  | ST 500km  | ST 250 km |    TOVS   |           |           |
C  PB  |   PAOB    |           |           |           |           |
C  SC  | Scatter.  |           |           |           |           |
C  RA  | radiances |           |           |           |           |
C       -----------------------------------------------------------
C
C--------------------------------------------------------------------
#endif
      NAMELIST / NACTDO /
     S   LADSY , LADSY1 , LADSY2 , LADSY3 , LADSY4 ,
     S   LADAI , LADAI1 , LADAI2 , LADAI3 ,
     S   LADSB , LADSB1 , LADSB2 , LADSB3 , LADSB4 , LADSB5 ,
     S   LADDR , LADDR1 , LADDR2 , LADDR3 , LADDR4 ,
     S   LADTP , LADTP1 , LADTP2 , 
     S   LADPL , LADPL1 , LADPL2 ,
     S   LADST , LADST1 , LADST2 , LADST3 ,
     S   LADPB , LADPB1 ,
     S   LADSC , LADSC1 ,
     S   LADRA , LADRA1
