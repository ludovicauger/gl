INTERFACE
      SUBROUTINE AROINI_SURFA(CDSURFEX_FNAME,KULOUT,KPRINTLEV,&
                          KDIM,KGPTOT_CAP,KPROMA,&
                          K_REGIONS_NS, K_REGIONS_EW, KDIMREGIONS,&
                          K_REGIONS,KDGSAG, KDGENG,KPROC,&
                          K_BARRINC_DIWRGRID,KTAGDISTGP,&
                          KSTA,KONL,KPTRFRSTLAT,KFRSTLAT ,KLSTLAT,&
                          KPRCIDS ,KGPSET2PE,KLOENG,KGPTOTL,&
                          KDGLG,KDGUXG,KDLON,PDISTR_E,LD_GATHERV_WRGP, LDFMWRIT,LDFMREAD, &
                          KEXTI,KEXTJ,KYPROC,&
                          KGPGLO )
      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_SURF* - routine to initialize externalised surface things for AROME
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2004
!!      A.Alias     06/2007 - setup for ARPEGE (Gaussian Grid)
!!      A.Alias     09/2007 - arguments added to AROINI_SURF (KULOUT/PLOCEN/PSTRET)
!!      Y.Seity     01/2008 - add consistency checks for date
!!      Y.Seity     09/2008 - modifications for DUSTS
!!      A.Alias     04/2008 - init surface file is from now in FA format for a ARPEGE run
!!      Y.Seity     10/2009 - Add missed deallocations
!!     R. El Khatib 06/2010 - CDSURFEX_FNAME
!!     P.Marguinaud 07/2010 - Read only for NBLOCK==1 and distribute on other procs
!!     P.Marguinaud 08/2010 - Cleaning
!!     P.Marguinaud 09/2010 - Broadcast small parameters
!!     A.Voldoire   12/2010 - test on PLOCEN fixed and CALL FLUSH added
!!     A.Alias      12/2010 - Modification to deal with FA file for ALADIN
!!     B.Decharme   12/2010 - Put Earth System Model key into SURFEX
!!     A.Alias      06/2011 - Bugfix : no open of file .des when LLFA
!!     P.Marguinaud 07/2001 - Use YSURFEX_CACHE_IN
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
!
USE MODD_IO_SURF_ARO, ONLY : COUT, NLUOUT,                        &
                           & CFILE, CFILETYPE, COUTFILE,          &
                           & CMODE,                               &
                           & LGAUSS, NGPTOTG,                     &
                           & NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,&
                           & NEXTI, NEXTJ, NGPTOT, NPROMA,        &
                           & NBLOCKTOT, NMASDEV,                  &
                           & NDESINFM,NDESOUTFM,XLON0,XRPK,XBETA, &
                           & NGPTOT_CAP,MYPROC,NSTA,NONL,         &
                           & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,     &
                           & NPRCIDS ,NGPSET2PE,NLOENG,NGPTOTL,   &
                           & N_REGIONS,N_REGIONS_NS,N_REGIONS_EW, &
                           & NPRINTLEV,MTAGDISTGP,NGPTOTMX,       &
                           & NPROC,NDGLG,NDGUXG,NDLON,RDISTR_E,   & 
                           & L_GATHERV_WRGP,M_BARRINC_DIWRGRID,   &
                           & LFMWRIT, LFMREAD
USE MODI_GET_FRAC_n
USE MODI_READ_ALL_NAMELISTS
USE MODI_INI_CSTS
!
USE MODI_FMREAD
USE MODI_FMWRIT
!
USE MODI_INI_SUN
USE MODI_INI_SW_SETUP
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=*), INTENT(IN) :: CDSURFEX_FNAME ! Surfex file name (radical)
INTEGER(KIND=JPIM),  INTENT(IN)    :: KULOUT     ! Logical unit for the output
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPRINTLEV  ! Verbosity level
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDIM       ! DIM of array
INTEGER(KIND=JPIM),  INTENT(IN)    :: KGPTOT_CAP ! DIM of array excepted upper E aladin zone
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPROMA     ! NPROMA
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_REGIONS_NS  ! number of NS slicing
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_REGIONS_EW  ! number of EW slicing
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDIMREGIONS   ! Size(K_REGIONS)
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_REGIONS(KDIMREGIONS) !Number of partitions in each region
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGSAG ! NDGSAG in yomdim
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGENG ! NDGENG in yomdim
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPROC  ! number of mpi tasks
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_BARRINC_DIWRGRID !for use by diwrgrid*.F90 
!routine(s) : Override this via nampar1.h
INTEGER(KIND=JPIM),  INTENT(IN)    :: KTAGDISTGP ! tag for communications done in
! DISGRID DIWRGRID
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSTA(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW) 
! Position of first grid column for the latitudes on a processor.
INTEGER(KIND=JPIM),  INTENT(IN)    :: KONL(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW)
! number of grid columns for the latitudes on a processor.

INTEGER(KIND=JPIM),  INTENT(IN)    :: KPTRFRSTLAT(K_REGIONS_NS) !pointer to the last latitude of each
!             a-set in NSTA and NONL arrays
INTEGER(KIND=JPIM),  INTENT(IN)    :: KFRSTLAT(K_REGIONS_NS) ! first lat of each a-set 
!in grid-point space
INTEGER(KIND=JPIM),  INTENT(IN)    :: KLSTLAT(K_REGIONS_NS) !  last lat of each a-set
! in grid-point space
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPRCIDS(KPROC) !array containing the process ids  
INTEGER(KIND=JPIM),  INTENT(IN)    :: KGPSET2PE(K_REGIONS_NS,K_REGIONS_EW) 
INTEGER(KIND=JPIM),  INTENT(IN)    :: KLOENG(KDGSAG:KDGENG) 
INTEGER(KIND=JPIM),  INTENT(IN)    :: KGPTOTL(K_REGIONS_NS,K_REGIONS_EW) !number of points per region
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGLG      ! number of rows of latitudes
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGUXG     ! last  row of the area of interest in LAM
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDLON      ! length of a row of latitude
REAL(KIND=JPRB),     INTENT(IN)    :: PDISTR_E   ! fraction of E-zone distributed
LOGICAL, INTENT(IN)                :: LD_GATHERV_WRGP

INTEGER(KIND=JPIM),  INTENT(IN)    :: KEXTI      ! DIM of E zone along LONG axis
INTEGER(KIND=JPIM),  INTENT(IN)    :: KEXTJ      ! DIM of E zone along LAT  axis
INTEGER(KIND=JPIM),  INTENT(IN)    :: KYPROC     ! Proc number
LOGICAL, INTENT(IN)     :: LDFMWRIT
LOGICAL, INTENT(IN)     :: LDFMREAD
INTEGER(KIND=JPIM),  OPTIONAL, INTENT(IN)                  :: KGPGLO    ! DIM of array excepted for Gaussian grid

END SUBROUTINE
END INTERFACE
