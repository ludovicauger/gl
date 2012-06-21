MODULE YOMCLI


#include "tsmbkind.h"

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
!  NTPMER : land-use type for sea (or lake)
!  NTPGLA : land-use type for ice-cap
!  NTPDES : land-use type for low vegetation, including deserts (land default)
!  NTPLAC : land-use type for lakes if a distinction is required
!  NSLICE : number of packet of latitudes which slice the domain.

! Fields characteristics
!  - namelist -
!  SVEG   : threshold for significant vegetation cover 
!           (below, vegetation characteristics are not considered)
!  SFCZ0  : scaling factor for the secondary part of z0 (urban., veget.)
!  STR,SWR: thresholds on T-RTT and Wr used to control snow cover in Part 6
!  - local, set by VAL923 according to LSOLV -
!  STHER  : ration of thermal to kinetic roughness length
!  SALBN,SALBX,SALBM,SALBG,SALBB,SALBD : albedo
!  SEMIN,SEMIX,SEMIM,SEMIG,SEMIB,SEMID : emissivity
!  (minimum,maximum,sea,ice,sea ice,desert)
!  SDEPN,SDEPX,SDEPD : soil depth
!  SARGN,SARGX,SARGD : clay percentage
!  SSABN,SSABX,SSABD : sand percentage
!  SRSMN,SRSMX,SRSMD : minimum surface resistance
!  (minimum,maximum,desert)
!  SZZ0N,SZZ0M,SZZ0B,SZZ0U,SZZ0D : roughness length
!  (minimum,sea,sea-ice,urban areas,desert)

LOGICAL LIEEE
LOGICAL LGLOBE
INTEGER_M :: NPINT
INTEGER_M :: NDATX
INTEGER_M :: NDATY
INTEGER_M :: NGLOBX
INTEGER_M :: NGLOBY
INTEGER_M :: NTPMER
INTEGER_M :: NTPGLA
INTEGER_M :: NTPDES
INTEGER_M :: NTPLAC
INTEGER_M :: NSLICE
REAL_B :: ELONSW
REAL_B :: ELATSW
REAL_B :: ELONNE
REAL_B :: ELATNE
REAL_B :: EDLON
REAL_B :: EDLAT
REAL_B :: SMASK
REAL_B :: SMANQ
REAL_B :: SVEG
REAL_B :: SFCZ0
REAL_B :: STR
REAL_B :: SWR
REAL_B :: STHER
REAL_B :: SALBN
REAL_B :: SALBX
REAL_B :: SALBM
REAL_B :: SALBG
REAL_B :: SALBB
REAL_B :: SALBD
REAL_B :: SEMIN
REAL_B :: SEMIX
REAL_B :: SEMIM
REAL_B :: SEMIG
REAL_B :: SEMIB
REAL_B :: SEMID
REAL_B :: SDEPN
REAL_B :: SDEPX
REAL_B :: SDEPD
REAL_B :: SARGN
REAL_B :: SARGX
REAL_B :: SARGD
REAL_B :: SSABN
REAL_B :: SSABX
REAL_B :: SSABD
REAL_B :: SRSMN
REAL_B :: SRSMX
REAL_B :: SRSMD
REAL_B :: SZZ0N
REAL_B :: SZZ0M
REAL_B :: SZZ0B
REAL_B :: SZZ0U
REAL_B :: SZZ0D

END MODULE YOMCLI
