!     ######spl
      SUBROUTINE AROINI_SURF(CDSURFEX_FNAME,KULOUT,KPRINTLEV,&
                          KDIM,KGPTOT_CAP,KPROMA,&
                          KSV,KSWB,K_REGIONS_NS, K_REGIONS_EW, KDIMREGIONS,&
                          K_REGIONS,KDGSAG, KDGENG,KPROC,&
                          K_BARRINC_DIWRGRID,KTAGDISTGP,&
                          KSTA,KONL,KPTRFRSTLAT,KFRSTLAT ,KLSTLAT,&
                          KPRCIDS ,KGPSET2PE,KLOENG,KGPTOTL,&
                          KDGLG,KDGUXG,KDLON,PDISTR_E,LD_GATHERV_WRGP,&
                          KYEAR, KMONTH, KDAY, KSSSSS, KEXTI,KEXTJ,KYPROC,PCO2,&
                          PMU0,&
                          PDIR_ALB,PSCA_ALB,PEMIS,PTSRAD,PSW_BANDS,OMCC03,PITM,KGPGLO,&
                          PLOCEN,PSTRET )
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
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
!
USE MODD_SURF_PAR,   ONLY   : XUNDEF
!
USE MODD_IO_SURF_ARO, ONLY :  COUT, NLUOUT, &
                              CFILE, CFILETYPE, COUTFILE, &
                              CMODE,                &
                              LGAUSS, NGPTOTG,      &
                              NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,&
                              NEXTI, NEXTJ, NGPTOT, NPROMA,        &
                              NBLOCKTOT, NMASDEV,                  &
                              NDESINFM,NDESOUTFM,XLON0,XRPK,XBETA, &
                              NGPTOT_CAP,MYPROC,NSTA,NONL,         &
                              NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,     &
                              NPRCIDS ,NGPSET2PE,NLOENG,NGPTOTL,   &
                              N_REGIONS,N_REGIONS_NS,N_REGIONS_EW,&
                              NPRINTLEV,MTAGDISTGP,NGPTOTMX,  &
                              NPROC,NDGLG,NDGUXG,NDLON,RDISTR_E,   & 
                              L_GATHERV_WRGP,M_BARRINC_DIWRGRID,   &
                              SURFEX_FIELD_BUF_RESET,              &
                              SURFEX_FIELD_BUF_CLEAN,              &
                              SURFEX_SETUP_MPI_SETUP,              &
                              SURFEX_SETUP_MPI_CLEANUP,            &
                              SURFEX_SETUP_MPI_XCHG
USE MODD_IO_SURF_FA, ONLY : NUNIT_FA, IVERBFA, CDNOMC, CFILEIN_FA
USE MODD_FROMMPA,  ONLY   : CSV_MSE, NSV_CHEMBEG_MSE, NSV_CHEMEND_MSE, &
                            NSV_AERBEG_MSE, NSV_AEREND_MSE,        &
                            NSV_SLTBEG_MSE, NSV_SLTEND_MSE,        &
                            NSV_DSTBEG_MSE, NSV_DSTEND_MSE,        &
                            NSV_DSTDEPBEG_MSE, NSV_DSTDEPEND_MSE,  &
                            NSV_CO2_MSE
USE MODD_SURF_ATM,   ONLY : LCPL_ESM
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
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSV        ! number of passiv scalars 
                                                 !for chemical scheme
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSWB       ! number of SW bands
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

INTEGER(KIND=JPIM),  INTENT(IN)    :: KYEAR      ! Current Year
INTEGER(KIND=JPIM),  INTENT(IN)    :: KMONTH     ! Current Month
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDAY       ! Current Day 
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSSSSS     ! Number of seconds since 0 TU
INTEGER(KIND=JPIM),  INTENT(IN)    :: KEXTI      ! DIM of E zone along LONG axis
INTEGER(KIND=JPIM),  INTENT(IN)    :: KEXTJ      ! DIM of E zone along LAT  axis
INTEGER(KIND=JPIM),  INTENT(IN)    :: KYPROC     ! Proc number
REAL(KIND=JPRB),     INTENT(IN)    :: PCO2       ! CO2 concentration (kg/kg)
REAL(KIND=JPRB),             DIMENSION(KDIM),     INTENT(IN)  :: PMU0      ! cos of zenithal angle at t  +dt
REAL(KIND=JPRB),             DIMENSION(KDIM,KSWB),INTENT(OUT) :: PDIR_ALB  ! direct albedo for each band
REAL(KIND=JPRB),             DIMENSION(KDIM,KSWB),INTENT(OUT) :: PSCA_ALB  ! diffuse albedo for each band
REAL(KIND=JPRB),             DIMENSION(KDIM),  INTENT(OUT) :: PEMIS     ! emissivity
REAL(KIND=JPRB),             DIMENSION(KDIM),  INTENT(OUT) :: PTSRAD    ! radiative temperature
REAL(KIND=JPRB),             DIMENSION(KSWB),  INTENT(IN)  :: PSW_BANDS ! centers of spectral bands
LOGICAL,                          INTENT(IN)    :: OMCC03    ! Oceanic variables are given by the coupler
REAL(KIND=JPRB), DIMENSION(KDIM),              INTENT(OUT) :: PITM      ! land-sea mask
INTEGER(KIND=JPIM),  OPTIONAL, INTENT(IN)                  :: KGPGLO    ! DIM of array excepted for Gaussian grid
REAL(KIND=JPRB),     OPTIONAL, INTENT(IN)                  :: PLOCEN    ! Longitude of the pole of stretching
REAL(KIND=JPRB),     OPTIONAL, INTENT(IN)                  :: PSTRET    ! Stretching factor
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=32)  :: YDESFM         ! .des file name
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGPCOMP        ! DIM of array excepted upper E aladin zone
INTEGER            :: IGRID,ILENCH,ILEN                !             "
CHARACTER(LEN=100) :: YCOMMENT                    !             "
CHARACTER (LEN=16) :: YRECFM         ! Name of the desired field in LFIFM file

INTEGER            :: NIMAX_ll,NJMAX_ll


INTEGER, DIMENSION(3)  :: IDATE
REAL                   :: ZTIME
REAL, DIMENSION(:), ALLOCATABLE  :: ZCO2
REAL, DIMENSION(:), ALLOCATABLE  :: ZRHODREF
REAL, DIMENSION(:), ALLOCATABLE  :: ZZENITH
REAL, DIMENSION(:), ALLOCATABLE  :: ZAZIM
REAL, DIMENSION(:), ALLOCATABLE  :: ZSEA, ZTOWN, ZWATER, ZNATURE
CHARACTER(LEN=6), DIMENSION(:) , ALLOCATABLE  :: YSV
INTEGER :: JLAT,JLAYER
INTEGER :: IGPTOTG,INB,ITYPTR,ITRONC,KNLATI,KNXLON,INIVER
INTEGER, DIMENSION(362)  :: INIP,INOZPA ! Revoir la dimension
INTEGER, DIMENSION(11)    :: KDATEF
REAL    :: ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI,ZPREFR
REAL, DIMENSION(362)     :: ZSINLA ! Revoir la dimension
REAL, DIMENSION(1000)    :: ZAHYBR,ZBHYBR ! Revoir la dimension
LOGICAL :: LLGARD,LLFA
!
INTEGER :: IBLOCK
!
!-------------------------------------------------------------------------------

!
! ** IO initialisation
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINI_SURF',0,ZHOOK_HANDLE)

!allocate
ALLOCATE(NSTA(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW))
ALLOCATE(NONL(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW))
ALLOCATE(NPTRFRSTLAT(K_REGIONS_NS))
ALLOCATE(NFRSTLAT(K_REGIONS_NS))
ALLOCATE(NLSTLAT(K_REGIONS_NS))
ALLOCATE(NPRCIDS(KPROC))
ALLOCATE(NGPSET2PE(K_REGIONS_NS,K_REGIONS_EW))
ALLOCATE(NLOENG(KDGSAG:KDGENG))
ALLOCATE(NGPTOTL(K_REGIONS_NS,K_REGIONS_EW))
ALLOCATE(N_REGIONS(KDIMREGIONS))
!init
NSTA(:,:)=KSTA(:,:)
NONL(:,:)=KONL(:,:) 
NPTRFRSTLAT(:)=KPTRFRSTLAT(:)
NFRSTLAT(:)=KFRSTLAT(:)
NLSTLAT(:)=KLSTLAT(:)
NPRCIDS(:)=KPRCIDS(:)
NGPSET2PE(:,:)=KGPSET2PE(:,:)
NLOENG(:)=KLOENG(:)
NGPTOTL(:,:)=KGPTOTL(:,:)
NGPTOTMX = MAXVAL(NGPTOTL)
N_REGIONS(:)=K_REGIONS(:)
N_REGIONS_NS=K_REGIONS_NS
N_REGIONS_EW=K_REGIONS_EW
NPRINTLEV=KPRINTLEV
NPROC=KPROC
MTAGDISTGP=KTAGDISTGP
NDGLG=KDGLG
NDGUXG=KDGUXG
NDLON=KDLON
RDISTR_E=PDISTR_E
L_GATHERV_WRGP=LD_GATHERV_WRGP  
M_BARRINC_DIWRGRID=K_BARRINC_DIWRGRID



IGPCOMP=MIN(KDIM,KGPTOT_CAP)
NBLOCKTOT = (IGPCOMP-1)/KPROMA + 1
MYPROC=KYPROC

CALL ALLOC_SURFEX(NBLOCKTOT)
CALL READ_ALL_NAMELISTS('AROME ','ALL')

CALL SURFEX_SETUP_MPI_SETUP ()

CMODE='RUN   '
!
IF( PRESENT(KGPGLO) ) THEN
  LGAUSS=.TRUE.
  NGPTOTG=KGPGLO
ENDIF
!
!    Ouverture fichier listing
!
IF (MYPROC==1) THEN
  COUT='OUTPUT_LISTING'
ELSE
  COUT='/dev/null'
ENDIF
CALL FMATTR(COUT,COUT,NLUOUT,IRESP)
OPEN(UNIT=NLUOUT,FILE=COUT,FORM='FORMATTED')
!
!    Ouverture fichier FM-initial
!
LLFA=.FALSE.
IF(CFILETYPE == 'FA') THEN
  LLFA=.TRUE.
ENDIF
CFILE=CDSURFEX_FNAME
! warning : CFILE 28 char only (too short !!)  while CDSURFEX_FNAME 128
! REK

IF(.NOT.LLFA) THEN
  IF (KYPROC == 1) THEN
    CALL FMOPEN(CFILE,'OLD',COUT,0,2,1,ININAR,IRESP)
  ENDIF
ELSE
  CDNOMC='INITSURF'
  CALL FAITOU(IRESP,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.FALSE., &
     &       1,200,INB,CDNOMC)
ENDIF

!
!    Lecture dimensions dans fichier FM-initial
!
IF(.NOT.LLFA) THEN

  IF (KYPROC == 1) THEN
    YRECFM='IMAX'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NIMAX_ll,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='JMAX'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NJMAX_ll,IGRID,ILENCH,YCOMMENT,IRESP)
  ENDIF

  CALL SURFEX_SETUP_MPI_XCHG (NIMAX_ll)
  CALL SURFEX_SETUP_MPI_XCHG (NJMAX_ll)

!
  NI=NIMAX_ll
  NJ=NJMAX_ll
  NIU=NIMAX_ll+2
  NJU=NJMAX_ll+2
  NIB=2
  NJB=2
  NIE=NIMAX_ll+1
  NJE=NJMAX_ll+1
  NEXTI=KEXTI
  NEXTJ=KEXTJ
!
!    Lecture de parametres de projection
  IF (KYPROC == 1) THEN
    CALL FMREAD(CFILE,'LON0',COUT,ILEN,XLON0,IGRID,ILENCH,YCOMMENT,IRESP)
    CALL FMREAD(CFILE,'RPK',COUT,ILEN,XRPK,IGRID,ILENCH,YCOMMENT,IRESP)
    CALL FMREAD(CFILE,'BETA',COUT,ILEN,XBETA,IGRID,ILENCH,YCOMMENT,IRESP)
  ENDIF

  CALL SURFEX_SETUP_MPI_XCHG (XLON0)
  CALL SURFEX_SETUP_MPI_XCHG (XRPK)
  CALL SURFEX_SETUP_MPI_XCHG (XBETA)
!
!    Lecture de la date and consistency checks
  IF (KYPROC == 1) THEN
    YRECFM='DTCUR%TDATE'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,IDATE,IGRID,ILENCH,YCOMMENT,IRESP)
    YRECFM='DTCUR%TIME'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZTIME,IGRID,ILENCH,YCOMMENT,IRESP)
  ENDIF

  CALL SURFEX_SETUP_MPI_XCHG (IDATE)
  CALL SURFEX_SETUP_MPI_XCHG (ZTIME)


  IF(KYEAR/=IDATE(1)) THEN
    WRITE(KULOUT,*) ' YEAR(surfex) =',IDATE(1),' MONTH(atm)=',KYEAR
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Year different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Year different !!')
  ENDIF
  IF(KMONTH/=IDATE(2)) THEN
    WRITE(KULOUT,*) ' MONTH(surfex) =',IDATE(2),' MONTH(atm)=',KMONTH
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Month different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Month different !!')
  ENDIF
  IF(KDAY/=IDATE(3)) THEN
    WRITE(KULOUT,*) ' DAY(surfex) =',IDATE(3),' DAY(atm)=',KDAY
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Day different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Day different !!')
  ENDIF
  !add +- 60 because of CFU activation => surfex time increment at STEP 0 !
  IF(KSSSSS>INT(ZTIME).OR.KSSSSS<(INT(ZTIME)-60)) THEN
    WRITE(KULOUT,*) ' TIME(surfex) =',INT(ZTIME),' TIME(atm)=',KSSSSS
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Time different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Time different !!')
  ENDIF
ELSE
!
!
  LLGARD=.TRUE.
  CALL FACIES(CDNOMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI, &
     &        ITRONC,KNLATI,KNXLON,INIP(1),INOZPA(1),ZSINLA(1), &
     &        INIVER,ZPREFR,ZAHYBR,ZBHYBR,LLGARD)
  IF (LGAUSS) THEN
  IF( PRESENT(KGPGLO) ) THEN
    IGPTOTG=0
    DO JLAT=1,KNLATI/2
      IGPTOTG=INIP(JLAT)+IGPTOTG
    ENDDO
    IGPTOTG=2*IGPTOTG
    IF(IGPTOTG/=NGPTOTG) THEN
      WRITE(KULOUT,*) '     ---- NGPTOTG(surfex)=',IGPTOTG,' NGPTOTG(atm)=',NGPTOTG
      WRITE(KULOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different')
    ENDIF
  ELSE
    WRITE(KULOUT,*) 'AROINI_SURF : Missing NGPTOTG in call to AROINI_SURF'
    CALL ABOR1_SFX('AROINI_SURF : Missing NGPTOTG in call to AROINI_SURF')
  ENDIF
  IF( PRESENT(PLOCEN) ) THEN
    IF(ZSLOPO/=SIN(PLOCEN)) THEN
      WRITE(KULOUT,*) '     ---- ZSLOPO(surfex)=',ZSLOPO,' SIN(RLOCEN(atm))=',SIN(PLOCEN)
      WRITE(KULOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different - Long. Pole'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different - Long. Pole')
    ENDIF
  ELSE
   WRITE(KULOUT,*) 'AROINI_SURF : Missing RLOCEN in call to AROINI_SURF'
   CALL  ABOR1_SFX('AROINI_SURF : Missing RLOCEN in call to AROINI_SURF') 
  ENDIF
  IF( PRESENT(PSTRET) ) THEN
    IF(ZFACDI/=PSTRET) THEN
      WRITE(KULOUT,*) '     ---- CODIL(surfex)=',ZFACDI,' RSTRET(atm)=',PSTRET
      WRITE(KULOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different -stretching'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different -stretching')
   ENDIF
  ELSE
    WRITE(KULOUT,*) 'AROINI_SURF : Missing RSTRET in call to AROINI_SURF'
    CALL  ABOR1_SFX('AROINI_SURF : Missing RSTRET in call to AROINI_SURF')
  ENDIF
  ! Initialiser les variables pour ARPEGE
  NI=0
  NJ=0
  NEXTI=0
  NEXTJ=0
 ELSE
  ! ALADIN
  NI=KNXLON
  NJ=KNLATI
  NIU=NI
  NJU=NJ
  NIB=1
  NJB=1
  NIE=NI
  NJE=NJ
  NEXTI=KEXTI
  NEXTJ=KEXTJ
 ENDIF

!
!    Lecture de la date and consistency checks
  CALL FADIES(IRESP,NUNIT_FA,KDATEF)
  CALL FAIRME(IRESP,NUNIT_FA,'OLD')
  IF(KYEAR/=KDATEF(1)) THEN
    WRITE(KULOUT,*) ' YEAR(surfex) =',KDATEF(1),' YEAR(atm)=',KYEAR
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Year different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Year different !!')
  ENDIF
  IF(KMONTH/=KDATEF(2)) THEN
    WRITE(KULOUT,*) ' MONTH(surfex) =',KDATEF(2),' MONTH(atm)=',KMONTH
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Month different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Month different !!')
  ENDIF
  IF(KDAY/=KDATEF(3)) THEN
    WRITE(KULOUT,*) ' DAY(surfex) =',KDATEF(3),' DAY(atm)=',KDAY
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Day different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Day different !!')
  ENDIF
  ZTIME=KDATEF(7)*3600+KDATEF(4)*3600+KDATEF(5)*60
  IF(KSSSSS>INT(ZTIME)) THEN
    WRITE(KULOUT,*) ' TIME(surfex) =',INT(ZTIME),' TIME(atm)=',KSSSSS
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Time different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Time different !!')
  ENDIF
  IDATE(1)=KDATEF(1)
  IDATE(2)=KDATEF(2)
  IDATE(3)=KDATEF(3)
ENDIF
NGPTOT=KDIM
NGPTOT_CAP=KGPTOT_CAP
NPROMA=KPROMA
!
IF(.NOT.LLFA) THEN
!
!    Lecture version Meso-NH origine fichier FM-initial
  IF (KYPROC == 1) THEN
    CALL FMREAD(CFILE,'MASDEV',COUT,ILEN,NMASDEV,IGRID,ILENCH,YCOMMENT,IRESP)
  ENDIF

  CALL SURFEX_SETUP_MPI_XCHG (NMASDEV)

ENDIF
!
!    Ouverture fichiers FM-sortie
! ATTENTION IL FAUT UN FICHIER PAR PAS DE SORTIE....
! IL FAUT AUSSI REMPLIR CERTAINS ArTICLES DANS LE FICHIER DE SORTIE
!
COUTFILE='SORTIE'
!
!    Unité logique fichier .des entree
!
IF(.NOT.LLFA) THEN
  YDESFM=ADJUSTL(ADJUSTR(CFILE)//'.des')
  CALL FMLOOK(YDESFM, COUT,NDESINFM, IRESP)
ENDIF


ALLOCATE(YSV(KSV))

ALLOCATE(ZCO2(KDIM))
ALLOCATE(ZRHODREF(KDIM))
ALLOCATE(ZZENITH (KDIM))
ALLOCATE(ZAZIM   (KDIM))
!
! ZRHODREF used only for chemistry, not used in AROME prototype
ZRHODREF(:)=1.16
!
ZCO2(:)=PCO2
!
!
! Astronomic parameter initialisation
!
ZZENITH (:) = ACOS( PMU0 (:) )
!
ZAZIM   (:) = 0. !Azimuthal angle is not used in SURFEX
!
! Earth System Model key initialisation
!
IF(OMCC03)THEN
   LCPL_ESM       = .TRUE.
ENDIF

! Externalised Surface Initialisation
!
! fixed options : SIZE(CSV_MSE,1) passive scalar
!                 6 short-wave spectral bands
!
IF (KSV > 0) THEN
  YSV(:) = "     "
  DO JLAYER=1,SIZE(CSV_MSE,1)
    YSV(JLAYER)(1:6) = CSV_MSE(JLAYER)(1:6)
  END DO
  DO JLAYER=NSV_DSTBEG_MSE,NSV_DSTEND_MSE
    YSV(JLAYER) = TRIM(CSV_MSE(JLAYER))
  END DO
  DO JLAYER=NSV_DSTDEPBEG_MSE,NSV_DSTDEPEND_MSE
    YSV(JLAYER) = TRIM(CSV_MSE(JLAYER))
  END DO
  DO JLAYER=NSV_CHEMBEG_MSE,NSV_CHEMEND_MSE
    YSV(JLAYER) = '#'//TRIM(CSV_MSE(JLAYER))
  END DO
  DO JLAYER=NSV_AERBEG_MSE,NSV_AEREND_MSE
    YSV(JLAYER) = '@'//TRIM(CSV_MSE(JLAYER))
  END DO
  IF (NSV_CO2_MSE > 0) YSV(NSV_CO2_MSE) = TRIM(CSV_MSE(NSV_CO2_MSE))
ENDIF

!
! Model number initialisation (or later NPROMA bloc number)
!
PDIR_ALB = XUNDEF
PSCA_ALB = XUNDEF
PEMIS    = XUNDEF
PTSRAD   = XUNDEF
PITM     = 0.
!
ALLOCATE(ZSEA   (KDIM))
ALLOCATE(ZNATURE(KDIM))
ALLOCATE(ZWATER (KDIM))
ALLOCATE(ZTOWN  (KDIM))
!
ZSEA    = 0.
ZNATURE = 0.
ZWATER  = 0.
ZTOWN   = 0.


CALL PROCESS_SURFEX_BLOCK (1)
CALL SURFEX_SETUP_MPI_CLEANUP ()

DO IBLOCK = 2, NBLOCKTOT

  CALL SURFEX_FIELD_BUF_RESET ()
  CALL PROCESS_SURFEX_BLOCK (IBLOCK)

END DO

PITM(:) = ZNATURE(:) + ZTOWN(:)

DEALLOCATE(YSV)

DEALLOCATE(ZCO2)
DEALLOCATE(ZRHODREF)
DEALLOCATE(ZZENITH)
DEALLOCATE(ZAZIM)
DEALLOCATE(ZSEA          )
DEALLOCATE(ZWATER        )
DEALLOCATE(ZNATURE       )
DEALLOCATE(ZTOWN         )


CALL SURFEX_FIELD_BUF_CLEAN ()

CALL GOTO_SURFEX(1,.TRUE.)

IF (LHOOK) CALL DR_HOOK('AROINI_SURF',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE PROCESS_SURFEX_BLOCK(IBLOCK)
USE MODD_IO_SURF_ARO, ONLY :  NINDX1, NINDX2, NKPROMA, NBLOCK
INTEGER, INTENT(IN) :: IBLOCK
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZW1, ZW2
REAL, DIMENSION(:),   ALLOCATABLE :: ZW3, ZW4

  NBLOCK   = IBLOCK
  NINDX1   = 1+(NBLOCK-1)*NPROMA
  NINDX2   = MIN(NBLOCK*NPROMA,IGPCOMP)
  NKPROMA  = NINDX2-NINDX1+1

  CALL GOTO_SURFEX(NBLOCK,.TRUE.)

  ALLOCATE(ZW1(NKPROMA,KSWB))
  ALLOCATE(ZW2(NKPROMA,KSWB))
  ALLOCATE(ZW3(NKPROMA))
  ALLOCATE(ZW4(NKPROMA))

  CALL INIT_SURF_ATM_n('AROME ','ALL',                                        &
                       NKPROMA,                                               &
                       KSV, KSWB,                                             &
                       YSV,ZCO2(NINDX1:NINDX2),ZRHODREF(NINDX1:NINDX2),       &
                       ZZENITH(NINDX1:NINDX2),ZAZIM(NINDX1:NINDX2),PSW_BANDS, &
                       ZW1, ZW2, ZW3, ZW4,                                    &
                       IDATE(1), IDATE(2), IDATE(3), ZTIME,                   &
                       '                            ','      ',               &
                       'OK'                                                   )

  DO JLAYER =1, KSWB
    PDIR_ALB(NINDX1:NINDX2,JLAYER) = ZW1(:,JLAYER)
    PSCA_ALB(NINDX1:NINDX2,JLAYER) = ZW2(:,JLAYER)
  END DO

  PEMIS (NINDX1:NINDX2) = ZW3(:)
  PTSRAD(NINDX1:NINDX2) = ZW4(:)

  CALL GET_FRAC_n('AROME ',NKPROMA,ZSEA   (NINDX1:NINDX2),ZWATER(NINDX1:NINDX2), &
                                   ZNATURE(NINDX1:NINDX2),ZTOWN (NINDX1:NINDX2)  )

  
  DEALLOCATE(ZW1)
  DEALLOCATE(ZW2)
  DEALLOCATE(ZW3)
  DEALLOCATE(ZW4)

END SUBROUTINE PROCESS_SURFEX_BLOCK

END SUBROUTINE AROINI_SURF

