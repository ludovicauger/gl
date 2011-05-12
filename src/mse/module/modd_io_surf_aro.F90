!     ######spl
      MODULE MODD_IO_SURF_ARO
!     ##################
!
!!****  *MODD_IO_SURF_ARO - 
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!
!
!*       0.   DECLARATIONS
!
IMPLICIT NONE
CHARACTER(LEN=3),SAVE :: CFILETYPE='LFI' ! type of input or output file
CHARACTER(LEN=28),SAVE :: CFILE       ! Name of the input FM-file
CHARACTER(LEN=28),SAVE :: COUTFILE    ! Name of the output FM-file
CHARACTER(LEN=28),SAVE :: COUT        ! Name of output_listing file
INTEGER                :: NLUOUT      ! output listing logical unit
INTEGER                :: NDESINFM    ! .des from input file
INTEGER                :: NDESOUTFM   ! .des from output file

CHARACTER(LEN=6),SAVE          :: CMASK
INTEGER, DIMENSION(:), POINTER :: NMASK ! 1D mask to read only interesting
CHARACTER(LEN=5),SAVE          :: CACTION ! action being done ('READ ','WRITE')
!
CHARACTER (LEN=2),SAVE :: CSTORAGE_TYPE ! storage type for the informations 
                                 ! written in the FM files ( 'TT' if the MesoNH 
                                 ! prognostic fields are at the same instant;
                                 ! 'MT' if they are taken at two instants in
                                 ! succession; 'PG' for PGD files informations )
!
! projection parameters
!
REAL                                 :: XRPK, XLON0, XBETA
!
CHARACTER(LEN=6),SAVE  :: CMODE            ! Configuration in which the surface is used
                                           ! 'RUN' (NCONF=01), 'PRE' (NCONF=927)
! GAUSSian GRID (ARPEGE)
LOGICAL                              :: LGAUSS ! .TRUE. if fields on GAUSSian GRID 
INTEGER                              :: NGPTOTG !Total number of grid columns on the Globe
! dimensions for MNH files 
INTEGER                              :: NIU,NJU
INTEGER                              :: NIB,NJB,NIE,NJE
! dimensions for physical zone
INTEGER                              :: NI,NJ
! dimensions of E zone
INTEGER                              :: NEXTI, NEXTJ
! full dimension for 1 proc  
INTEGER                              :: NGPTOT
INTEGER                              :: NGPTOT_CAP
INTEGER                              :: NGPTOTMX ! max full lenght for 1 proc
! dimension of arrays in NPROMA loop
INTEGER                              :: NPROMA
INTEGER                              :: NBLOCK ! NPROMA loop index
INTEGER                              :: NBLOCKTOT ! total of NPROMA blocks
INTEGER                              :: NKPROMA! size of array (=NPROMA except for latest NBLOCK loop index)
INTEGER                              :: NINDX1 ! start index for current NPROMA loop array
INTEGER                              :: NINDX2 ! end   index for current NPROMA loop array
!
! number of the procs
INTEGER                              :: NPROC
! number of the actual proc
INTEGER                              :: MYPROC
! liste of NGPTOT of each proc (usefull for writting)
INTEGER, DIMENSION(:), ALLOCATABLE                 :: NGPTOTLS
! liste of adress correspondance for each proc (usefull for writting)
INTEGER, DIMENSION(:), ALLOCATABLE                 :: NPRCIDS
! tag of proc (usefull for writting)
INTEGER                              :: NTAG
INTEGER                              :: NOFFSET     ! end of previous proc block 
!
! number of the actual proc
!
! meso-NH version
INTEGER                              :: NMASDEV
!
! Counter of fields for tag in mpl writting
INTEGER                                :: NCOUNT_TAG
!
! Counter of fields in mpl reading
LOGICAL                                :: LEXIT_READ  ! when also counting for writing,
!                                                     ! (NBLOCK=0), nothing must be done for reading
LOGICAL                                :: LREAD       ! flag to read the fields in the file
!                                                     ! (instead of in the buffer)
LOGICAL                                :: LCOUNTR
INTEGER                                :: NCOUNTR
INTEGER                                :: NCOUNTR_TOT
REAL,DIMENSION(:,:),ALLOCATABLE,SAVE   :: XGPGR  ! buffer containing fields
! Counter of fields in mpl writting
LOGICAL                                :: LWRITE      ! flag to write the fields in the file
LOGICAL                                :: LCOUNTW
INTEGER                                :: NCOUNTW
INTEGER                                :: NCOUNTW_TOT
REAL,DIMENSION(:,:),ALLOCATABLE,SAVE   :: XGPGW  ! buffer containing fields
!
END MODULE MODD_IO_SURF_ARO
