!     ######spl
SUBROUTINE AROINI_SURFA (CDSURFEX_FNAME, CDPGD_FNAME, LDELAM, KULOUT,       &
                       & KPRINTLEV, KGPTOT, KGPTOT_CAP, KPROMA,             &
                       & K_REGIONS_NS,  K_REGIONS_EW,  KDIMREGIONS,         &
                       & K_REGIONS, KDGSAG,  KDGENG, KPROC,                 &
                       & K_BARRINC_DIWRGRID, KTAGDISTGP,                    &
                       & KSTA, KONL, KPTRFRSTLAT, KFRSTLAT , KLSTLAT,       &
                       & KPRCIDS , KGPSET2PE, KLOENG, KGPTOTL,              &
                       & KDGLG, KDGUXG, KDLON, PDISTR_E, LD_GATHERV_WRGP,   &
                       & LDFMWRIT, LDFMREAD, KEXTI, KEXTJ, KYPROC, KGPTOTG, &
                       & CDINIT,KNVAR)
USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_SURF* - routine to initialize externalised surface things for AROME;
!!                   Parameters from the model are duplicated in this routine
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
!!      S.Malardel   *Meteo France*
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
!!     P.Marguinaud 01/2012 - Create from aroini_surf.F90
!!     R. El Khatib 29/2012 - Surfex output listing driven by the host model
!!     P.Marguinaud 09/2012 - Make all arguments optional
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
                           & CMODE, CFILE_SAVE,CFILEPGD,          &
                           & LGAUSS, NGPTOTG,                     &
                           & NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,&
                           & NEXTI, NEXTJ, NGPTOT, NPROMA,        &
                           & NBLOCKTOT, NMASDEV,                  &
                           &          NDESOUTFM,XLON0,XRPK,XBETA, &
                           & NGPTOT_CAP,MYPROC,NSTA,NONL,         &
                           & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,     &
                           & NPRCIDS ,NGPSET2PE,NLOENG,NGPTOTL,   &
                           & N_REGIONS,N_REGIONS_NS,N_REGIONS_EW, &
                           & NPRINTLEV,MTAGDISTGP,NGPTOTMX,       &
                           & NPROC,NDGLG,NDGUXG,NDLON,RDISTR_E,   &
                           & L_GATHERV_WRGP,M_BARRINC_DIWRGRID,   &
                           & LFMWRIT, LFMREAD
USE MODD_ASSIM,       ONLY : LASSIM,CASSIM_ISBA,NVAR
USE MODD_ISBA_n,      ONLY : NPATCH

USE MODI_GET_FRAC_n
USE MODI_READ_ALL_NAMELISTS
USE MODI_INI_CSTS
!
USE MODI_FMREAD
USE MODI_FMWRIT
!
USE MODI_INI_SUN
USE MODI_INI_SW_SETUP

USE MODI_ALLOC_SURFEX
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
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
INTEGER(KIND=JPIM),  INTENT(IN), OPTIONAL :: KGPTOTG
CHARACTER(LEN=*),    INTENT(IN), OPTIONAL :: CDINIT
INTEGER(KIND=JPIM),  INTENT(OUT),OPTIONAL :: KNVAR 

#include "abor1.intfb.h"

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL :: LLFA
INTEGER :: IGPCOMP
LOGICAL :: LLMPI
LOGICAL :: LELAM
CHARACTER (LEN=16) :: CLINIT
LOGICAL, SAVE :: LALREADYREAD=.FALSE.
!
!-------------------------------------------------------------------------------

!
! ** IO initialisation
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINI_SURFA',0,ZHOOK_HANDLE)

IF (PRESENT (CDINIT)) THEN
  CLINIT = CDINIT
ELSE
  CLINIT = 'ALL'
ENDIF


IF (PRESENT (LDFMWRIT)) THEN
  LFMWRIT=LDFMWRIT
ENDIF

IF (PRESENT (LDFMREAD)) THEN
  LFMREAD=LDFMREAD
ENDIF

IF (PRESENT (CDSURFEX_FNAME)) THEN
  CFILE = CDSURFEX_FNAME
ELSEIF (LFMREAD) THEN
  CALL ABOR1 ('AROINI_SURFA: CDSURFEX_FNAME IS REQUIRED WHEN LFMREAD')
ENDIF

IF (PRESENT (CDSURFEX_FNAME)) THEN
  CFILEPGD = CDPGD_FNAME
ELSEIF (LFMREAD) THEN
  CALL ABOR1 ('AROINI_SURFA: CDPGD_FNAME IS REQUIRED WHEN LFMREAD')
ENDIF

IF (PRESENT (LDELAM)) THEN
  LELAM = LDELAM
ELSE
  LELAM = .TRUE.
ENDIF

IF (PRESENT (KULOUT)) THEN
  NLUOUT = KULOUT
ELSE
  NLUOUT = 6
ENDIF

INQUIRE (UNIT=KULOUT, NAME=COUT)

IF (PRESENT (KPROC)) THEN
  NPROC=KPROC
ENDIF

LLMPI = (NPROC > 1) .AND. (LFMWRIT .OR. LFMREAD)

IF (PRESENT (KSTA)) THEN
  ALLOCATE(NSTA(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW))
  NSTA(:,:)=KSTA(:,:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KSTA IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KONL)) THEN
  ALLOCATE(NONL(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW))
  NONL(:,:)=KONL(:,:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KONL IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KPTRFRSTLAT)) THEN
  ALLOCATE(NPTRFRSTLAT(K_REGIONS_NS))
  NPTRFRSTLAT(:)=KPTRFRSTLAT(:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KPTRFRSTLAT IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KFRSTLAT)) THEN
  ALLOCATE(NFRSTLAT(K_REGIONS_NS))
  NFRSTLAT(:)=KFRSTLAT(:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KFRSTLAT IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KLSTLAT)) THEN
  ALLOCATE(NLSTLAT(K_REGIONS_NS))
  NLSTLAT(:)=KLSTLAT(:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KLSTLAT IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KPRCIDS)) THEN
  ALLOCATE(NPRCIDS(KPROC))
  NPRCIDS(:)=KPRCIDS(:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KPRCIDS IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KGPSET2PE)) THEN
  ALLOCATE(NGPSET2PE(K_REGIONS_NS,K_REGIONS_EW))
  NGPSET2PE(:,:)=KGPSET2PE(:,:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KGPSET2PE IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KLOENG)) THEN
  ALLOCATE(NLOENG(KDGSAG:KDGENG))
  NLOENG(:)=KLOENG(:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KLOENG IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KGPTOTL)) THEN
  ALLOCATE(NGPTOTL(K_REGIONS_NS,K_REGIONS_EW))
  NGPTOTL(:,:)=KGPTOTL(:,:)
  NGPTOTMX = MAXVAL(NGPTOTL)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KGPTOTL IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (K_REGIONS)) THEN
  ALLOCATE(N_REGIONS(KDIMREGIONS))
  N_REGIONS(:)=K_REGIONS(:)
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: K_REGIONS IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (K_REGIONS_NS)) THEN
  N_REGIONS_NS=K_REGIONS_NS
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: K_REGIONS_NS IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (K_REGIONS_EW)) THEN
  N_REGIONS_EW=K_REGIONS_EW
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: K_REGIONS_EW IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KPRINTLEV)) THEN
  NPRINTLEV=KPRINTLEV
ENDIF

IF (.NOT. PRESENT (KGPTOT)) CALL ABOR1 ('AROINI_SURFA: KGPTOT IS REQUIRED')

IF (PRESENT (KTAGDISTGP)) THEN
  MTAGDISTGP=KTAGDISTGP
ELSEIF (LLMPI) THEN
  CALL ABOR1 ('AROINI_SURFA: KTAGDISTGP IS REQUIRED WHEN NPROC > 1')
ENDIF

IF (PRESENT (KDGLG)) THEN
  NDGLG=KDGLG
ELSEIF (LELAM) THEN
  CALL ABOR1 ('AROINI_SURFA: KDGLG IS REQUIRED WHEN LELAM')
ENDIF

IF (PRESENT (KDGUXG)) THEN
  NDGUXG=KDGUXG
ELSEIF (LELAM) THEN
  CALL ABOR1 ('AROINI_SURFA: KDGUXG IS REQUIRED WHEN LELAM')
ENDIF

IF (PRESENT (KDLON)) THEN
  NDLON=KDLON
ELSEIF (LELAM) THEN
  CALL ABOR1 ('AROINI_SURFA: KDLON IS REQUIRED WHEN LELAM')
ENDIF

IF (PRESENT (PDISTR_E)) THEN
  RDISTR_E=PDISTR_E
ENDIF

IF (PRESENT (LD_GATHERV_WRGP  )) THEN
  L_GATHERV_WRGP=LD_GATHERV_WRGP
ENDIF

IF (PRESENT (K_BARRINC_DIWRGRID)) THEN
  M_BARRINC_DIWRGRID=K_BARRINC_DIWRGRID
ENDIF

IF (PRESENT (KPROMA)) THEN
  NPROMA=KPROMA
ELSEIF (PRESENT (KGPTOT)) THEN
  NPROMA=KGPTOT
ENDIF

IF (PRESENT (KGPTOT)) THEN
  NGPTOT=KGPTOT
ENDIF

IF (PRESENT (KGPTOT_CAP)) THEN
  NGPTOT_CAP=KGPTOT_CAP
ELSEIF (PRESENT (KGPTOT)) THEN
  NGPTOT_CAP=KGPTOT
ENDIF

IF (PRESENT (KYPROC)) THEN
  MYPROC=KYPROC
ELSEIF (NPROC == 1) THEN
  MYPROC=1
ENDIF

IF (PRESENT (KGPTOTG)) THEN
  NGPTOTG=KGPTOTG
ELSEIF (NPROC == 1) THEN
  NGPTOTG=NGPTOT
ENDIF

CFILE_SAVE = CFILE

IGPCOMP    = MIN (NGPTOT, NGPTOT_CAP)
NBLOCKTOT  = (IGPCOMP-1) / NPROMA + 1

CMODE      = 'RUN   '
LGAUSS     = .NOT.LDELAM

LLFA       = (CFILETYPE == 'FA')

IF ((.NOT. LLFA) .OR. (.NOT. LGAUSS)) THEN
  IF (PRESENT (KEXTI) .AND. PRESENT (KEXTJ)) THEN
    NEXTI=KEXTI
    NEXTJ=KEXTJ
  ELSE
    CALL ABOR1 ('AROINI_SURFA: KEXTI AND KEXTJ ARE REQUIRED')
  ENDIF
ENDIF

CALL ALLOC_SURFEX (NBLOCKTOT)

LALREADYREAD=(CLINIT == 'PRE')
IF ( (LASSIM) .AND. (CASSIM_ISBA == "EKF") .AND. ( NVAR > 1 )) THEN
  LALREADYREAD=.TRUE.
ENDIF
CALL READ_ALL_NAMELISTS('AROME ',CLINIT,LALREADYREAD)

IF ( LASSIM .AND. CASSIM_ISBA == "EKF" ) THEN
  KNVAR=NVAR+3
ELSE
  KNVAR=1
ENDIF

LALREADYREAD=.TRUE.
IF (LHOOK) CALL DR_HOOK('AROINI_SURFA',1,ZHOOK_HANDLE)

END SUBROUTINE AROINI_SURFA
