      MODULE YOMCLI

      IMPLICIT NONE
      SAVE

!  *YOMCLI* : constants for new configuration 923

! Dataset description

!  - namelist -
!  NPINT  : size of the interpolation box 
!  LIEEE  : if ieee format is used
!  LGLOBE : if global dataset
!  NDATX  : x-size of the dataset (longitude) 
!  NDATY  : y-size of the dataset (longitude) 
!  ELONSW , ELATSW , ELONNE , ELATNE : for a local dataset (INCLI5)
!           latitudes and longitudes of the SW and NE corners (in degrees) 
!  - local, set directly by INCLI0 from namelist -
!  EDLON , EDLAT  : resolution of the dataset (in degrees)
!  NGLOBX, NGLOBY : corresponding numbers of points on the globe
!  - local, set by VAL923 according to LSOLV -
!  SMASK  : thresholds defining the masked areas
!  SMANQ  : value for missing data
!  NTPMER : land-use type for sea or lake
!  NTPGLA : land-use type for ice-cap
!  NSLICE : number of packet of latitudes which slice the domain.

! Fields characteristics
!  - namelist -
!  SVEG   : threshold for significant vegetation cover 
!           (below, vegetation characteristics are not considered)
!  SFCZ0  : scaling factor for the secondary part of z0 (urban., veget.)
!  STR,SWR: thresholds on T-RTT and Wr used to control snow cover in Part 6
!  - local, set by VAL923 according to LSOLV -
!  STHER  : ration of thermal to kinetic roughness length
!  SALBN,SALBX,SALBM,SALBG,SALBB : albedo (minimum,maximum,sea,ice,sea ice)
!  SEMIN,SEMIX,SEMIM,SEMIG,SEMIB : emissivity(minimum,maximum,sea,ice,sea ice)
!  SDEPN,SDEPX : soil depth (minimum,maximum)
!  SARGN,SARGX : clay percentage (minimum,maximum)
!  SSABN,SSABX : sand percentage (minimum,maximum)
!  SRSMN,SRSMX : minimum surface resistance (minimum,maximum)
!  SZZ0N,SZZ0M,SZZ0B,SZZ0U,SZZ0D : roughness length
!                                  (minimum,sea,sea-ice,urban areas,desert)

      LOGICAL LIEEE 
      LOGICAL LGLOBE 
      INTEGER NPINT 
      INTEGER NDATX 
      INTEGER NDATY 
      INTEGER NGLOBX 
      INTEGER NGLOBY 
      INTEGER NTPMER 
      INTEGER NTPGLA 
      INTEGER NSLICE 
      REAL ELONSW 
      REAL ELATSW 
      REAL ELONNE 
      REAL ELATNE 
      REAL EDLON 
      REAL EDLAT 
      REAL SMASK 
      REAL SMANQ 
      REAL SVEG 
      REAL SFCZ0 
      REAL STR
      REAL SWR
      REAL STHER 
      REAL SALBN 
      REAL SALBX 
      REAL SALBM 
      REAL SALBG 
      REAL SALBB 
      REAL SEMIN 
      REAL SEMIX 
      REAL SEMIM 
      REAL SEMIG 
      REAL SEMIB 
      REAL SDEPN 
      REAL SDEPX 
      REAL SARGN 
      REAL SARGX 
      REAL SSABN 
      REAL SSABX 
      REAL SRSMN 
      REAL SRSMX 
      REAL SZZ0N 
      REAL SZZ0M 
      REAL SZZ0B 
      REAL SZZ0U 
      REAL SZZ0D 

      END MODULE YOMCLI
