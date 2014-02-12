INTERFACE
SUBROUTINE AROINI_SURFA (CDSURFEX_FNAME, CDPGD_FNAME, LDELAM, KULOUT,       &
                       & KPRINTLEV, KGPTOT, KGPTOT_CAP, KPROMA,             &
                       & K_REGIONS_NS,  K_REGIONS_EW,  KDIMREGIONS,         &
                       & K_REGIONS, KDGSAG,  KDGENG, KPROC,                 &
                       & K_BARRINC_DIWRGRID, KTAGDISTGP,                    &
                       & KSTA, KONL, KPTRFRSTLAT, KFRSTLAT , KLSTLAT,       &
                       & KPRCIDS , KGPSET2PE, KLOENG, KGPTOTL,              &
                       & KDGLG, KDGUXG, KDLON, PDISTR_E, LD_GATHERV_WRGP,   &
                       & LDFMWRIT, LDFMREAD, KEXTI, KEXTJ, KYPROC, KGPTOTG, &
                       & CDINIT, KNVAR)
USE PARKIND1, ONLY : JPRB, JPIM
IMPLICIT NONE
CHARACTER(LEN=*),    INTENT(IN), OPTIONAL :: CDSURFEX_FNAME                                               ! Surfex file name (radical)
CHARACTER(LEN=*),    INTENT(IN), OPTIONAL :: CDPGD_FNAME                                                  ! PGD file name (radical)
LOGICAL,             INTENT(IN), OPTIONAL :: LDELAM                                                       ! T for LAMs, F for global models
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KULOUT                                                       ! Logical unit for the output
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KPRINTLEV                                                    ! Verbosity level
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KGPTOT                                                       ! DIM of array
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KGPTOT_CAP                                                   ! DIM of array excepted upper E aladin zone
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KPROMA                                                       ! NPROMA
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: K_REGIONS_NS                                                 ! number of NS slicing
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: K_REGIONS_EW                                                 ! number of EW slicing
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KDIMREGIONS                                                  ! Size(K_REGIONS)
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: K_REGIONS(:)   ! (KDIMREGIONS)                               ! Number of partitions in each region
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KDGSAG                                                       ! NDGSAG in yomdim
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KDGENG                                                       ! NDGENG in yomdim
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KPROC                                                        ! number of mpi tasks
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: K_BARRINC_DIWRGRID                                           ! for use by diwrgrid*.F90 
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KTAGDISTGP                                                   ! tag for communications done in
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KSTA(:,:)      ! (KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW) ! Position of first grid column for the latitudes on a processor.
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KONL(:,:)      ! (KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW) ! number of grid columns for the latitudes on a processor.
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KPTRFRSTLAT(:) ! (K_REGIONS_NS)                              ! pointer to the last latitude of each a-set in NSTA and NONL array
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KFRSTLAT(:)    ! (K_REGIONS_NS)                              ! first lat of each a-set in grid-point space
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KLSTLAT(:)     ! (K_REGIONS_NS)                              ! last lat of each a-set in grid-point space
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KPRCIDS(:)     ! (KPROC)                                     ! array containing the process ids  
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KGPSET2PE(:,:) ! (K_REGIONS_NS,K_REGIONS_EW) 
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KLOENG(:)      ! (KDGSAG:KDGENG) 
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KGPTOTL(:,:)   ! (K_REGIONS_NS,K_REGIONS_EW)                ! number of points per region
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KDGLG                                                       ! number of rows of latitudes
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KDGUXG                                                      ! last  row of the area of interest in LAM
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KDLON                                                       ! length of a row of latitude
REAL(KIND=JPRB),     INTENT(IN), OPTIONAL :: PDISTR_E                                                    ! fraction of E-zone distributed
LOGICAL,             INTENT(IN), OPTIONAL :: LD_GATHERV_WRGP
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KEXTI                                                       ! DIM of E zone along LONG axis
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KEXTJ                                                       ! DIM of E zone along LAT  axis
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KYPROC                                                      ! Proc number
LOGICAL,             INTENT(IN), OPTIONAL :: LDFMWRIT
LOGICAL,             INTENT(IN), OPTIONAL :: LDFMREAD
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KGPTOTG                                                     ! DIM of array excepted for Gaussian grid
CHARACTER(LEN=*),    INTENT(IN), OPTIONAL :: CDINIT
INTEGER(KIND=JPIM),  INTENT(OUT),OPTIONAL :: KNVAR
END SUBROUTINE AROINI_SURFA
END INTERFACE
