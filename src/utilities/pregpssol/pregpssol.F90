PROGRAM PREGPSSOL

!**** PROGRAM PREGPSSOL - PRE-PROCESSING PACKAGE FOR GROUND-BASED GPS DATA
 
!          PAUL POLI         MF             10/AUG/2005

!*    PURPOSE
!     -------
 
!        SELECT GROUND-BASED GPS OBSERVATIONS FROM A PRE-DETERMINED 
!     LIST OF STATIONS, VERIFY COORDINATES CONSISTENCY, 
!     APPLY GROSS DATA QUALITY CHECKS, 
!     AVERAGE DATA BY TIMESLOT (OR SELECT ONLY CLOSEST OBSERVATION IN TIME),
!     AND APPLY SIMPLE (STATION-DEPENDENT) BIAS CORRECTION.

!*    METHOD
!     ------

!    Pre-processing package for ground-based GPS ZTD observations
!   This package:
!   * reads in a list of stations containing:
!       () statid,lat,lon,alt,dt,bias,obserr
!   * reads in all the ZTD observations for a given synoptic time
!   * filters out all the stations for which
!       () statid,date,hhmmss,lat,lon,alt,obsvalue,dt is missing
!       () statid is not in the list of selected stations
!       () lat,lon,alt,dt do not fit the ones specified in the list
!   * assigns tslot and time difference with central time to each observation
!   * ARPEGE: averages all obs for a given tslot,statid
!   * ALADIN/AROME: selects observation closest to central time
!   * removes a bias from the observations
 
!*    EXTERNALS
!     ---------

!    GET_MODEL_GPSSOL
!    READ_LIST_GPSSOL
!    READ_OBSOUL_GPSSOL
!    GET_TSLOT_GPSSOL
!    FILTER_GPSSOL
!    WRITE_OBSOUL_GPSSOL
 
!**   MODIFICATIONS
!     -------------
!     P.Poli      13072006 : Added option ll_timediff to select only
!                            observation closest to central time
!     P.Poli      03052007 : Increased nmaxs and nmax
!     P.Poli      07112007 : Update for AROME
!     J.Sanchez   11122013 : Update for Harmonie
!     ------------------------------------------------------------------

  USE PARKIND1, ONLY:JPRB,JPIM

  implicit none

  ! variables

  integer, parameter :: lunnam=4 ! Unit for namelist
  logical, parameter :: ll_blacklist=.FALSE., ll_writerefdata=.FALSE.
  logical :: ll_timediff

  ! in the list of pre-selected stations
  integer(KIND=JPIM), parameter :: nmaxs=5000,nmax=60000
  integer(KIND=JPIM) :: ns
  character(len=8),  dimension(nmaxs)          :: statids
  real   (KIND=JPRB),dimension(nmaxs)          :: lats,lons,alts,dts, &
                                                   bias,obserrs
  integer(KIND=JPIM),dimension(7)              :: tslot_cent

  ! in the OBSOUL.gpssol file
  integer(KIND=JPIM) :: n,dat0,tim0
  character(len=8),  dimension(nmax)            :: statid
  integer(KIND=JPIM),dimension(nmax)            :: date,hhmmss,tslot,timediff
  real   (KIND=JPRB),dimension(nmax)            :: lat,lon,alt,dt,obsvalue

  ! selection mask
  integer(KIND=JPIM), dimension(nmaxs,7) :: nobs
  integer(KIND=JPIM), dimension(nmaxs,7,12) :: mask

  ! filenames
  character(len=100) :: fic_list_gpssol='list_gpssol', &
                        fic_obsoul_gpssol='OBSOUL.gnss', &
                        fic_obsoul_gpssol_out='OBSOUL.gpssol'

  ! Namelsit variables
  integer(KIND=JPIM) :: IMODEL   ! Model, 2=AROME
  logical :: lstatic_bias        ! Switch for static bais correction
  real (KIND=JPRB) :: robserrs


  ! namelist
  namelist/namgpssol/imodel,lstatic_bias,robserrs

  imodel = 2
  lstatic_bias  = .TRUE.
  robserrs = 0.012

  open(lunnam,STATUS='OLD')
  read(lunnam,namgpssol)
  close(lunnam)
  

  ! for AROME and ALADIN, retain only obs closest to central time
  IF (IMODEL == 1 .or. IMODEL == 2) THEN
     ll_timediff=.TRUE.
  ELSE
     ll_timediff=.FALSE.
  ENDIF

  call READ_LIST_GPSSOL(fic_list_gpssol,nmaxs, &
    ns,statids,lats,lons,alts,dts,bias,obserrs,robserrs)
  
  IF (ns /= 0) THEN

    call READ_OBSOUL_GPSSOL(fic_obsoul_gpssol,nmax, &
      n,statid,date,hhmmss,lat,lon,alt,dt,obsvalue,dat0,tim0)

      IF (n /= 0) THEN

        call GET_TSLOT_GPSSOL(IMODEL,tim0,nmax,n,hhmmss,tslot,timediff,tslot_cent)

        call FILTER_GPSSOL(IMODEL,nmaxs,ns,statids,lats,lons,alts,dts, &
        nmax,n,statid,hhmmss,tslot,timediff,lat,lon,alt,dt,obsvalue, &
        nobs,mask,ll_timediff)
    
        IF (SUM(nobs(:,:)) > 0) THEN
          call WRITE_OBSOUL_GPSSOL(fic_obsoul_gpssol_out, &
            IMODEL,nmax,nmaxs,ns,dat0,tim0,statids,date,tslot_cent, &
            lats,lons,alts,dts,obsvalue,bias,obserrs,nobs,mask, &
            ll_blacklist,ll_writerefdata,lstatic_bias)
        ELSE
          print *,'No ',trim(fic_obsoul_gpssol_out),' file written.'
        ENDIF

      ELSE
              
        print *,'pregpssol: ERROR: Could not find observations in file ', &
                trim(fic_obsoul_gpssol)
        
      ENDIF

  ELSE

      print *,'pregpssol: ERROR: Please supply a correct file ',trim(fic_list_gpssol),' in input.'

  ENDIF

  print *,'pregpssol: program terminated.'
  
END PROGRAM PREGPSSOL
