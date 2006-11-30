PROGRAM PREGPSSOL

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Pre-processing package for ground-based GPS ZTD observations
  ! This package:
  ! * reads in a list of stations containing:
  !     () statid,lat,lon,alt,dt,bias,obserr
  ! * reads in all the ZTD observations for a given synoptic time
  ! * filters out all the stations for which
  !     () statid,date,hhmmss,lat,lon,alt,obsvalue,dt is missing
  !     () statid is not in the list of selected stations
  !     () lat,lon,alt,dt do not fit the one specified in the list
  ! * assigns tslot to each observation
  ! * averages all obs for a given tslot,statid
  ! * removes a bias from the observations
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! History:
  !  Aug2005  Paul Poli, METEO FRANCE    Original code
  !  Mar2006  Paul Poli, METEO FRANCE    Added option ll_blacklist
  !                             If set, writes station names ....X...
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! SUBROUTINES CALLED: 5
  !  * read_list_gpssol
  !  * read_obsoul_gpssol
  !  * get_tslot_gpssol
  !  * filter_gpssol
  !  * superob_gpssol
  !  * write_obsoul_gpssol
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  USE parkind1, ONLY:JPRB,JPIM

  implicit none

  ! variables

  logical, parameter :: ll_blacklist=.TRUE., ll_writerefdata=.TRUE.

  ! in the list of pre-selected stations
  integer(KIND=JPIM), parameter :: nmaxs=2000,nmax=20000
  integer(KIND=JPIM) :: ns
  character(len=8),  dimension(nmaxs)          :: statids
  real   (KIND=JPRB),dimension(nmaxs)          :: lats,lons,alts,dts, &
                                                   bias,obserrs
  integer(KIND=JPIM),dimension(7)              :: tslot_cent

  ! in the OBSOUL.gpssol file
  integer(KIND=JPIM) :: n,dat0,tim0
  character(len=8),  dimension(nmax)            :: statid
  integer(KIND=JPIM),dimension(nmax)            :: date,hhmmss,tslot
  real   (KIND=JPRB),dimension(nmax)            :: lat,lon,alt,dt,obsvalue

  ! selection mask
  integer(KIND=JPIM), dimension(nmaxs,7) :: nobs
  integer(KIND=JPIM), dimension(nmaxs,7,12) :: mask

  ! filenames
  character(len=100) :: fic_list_gpssol='list_gpssol', &
                        fic_obsoul_gpssol='OBSOUL.conv', &
                        fic_obsoul_gpssol_out='OBSOUL.gpssol'

  call READ_LIST_GPSSOL(fic_list_gpssol,nmaxs, &
    ns,statids,lats,lons,alts,dts,bias,obserrs)
  
  IF (ns .ne. 0) THEN

    call READ_OBSOUL_GPSSOL(fic_obsoul_gpssol,nmax, &
      n,statid,date,hhmmss,lat,lon,alt,dt,obsvalue,dat0,tim0)

      IF (n .ne. 0) THEN

        call GET_TSLOT_GPSSOL(dat0,tim0,nmax,n,date,hhmmss,tslot,tslot_cent)
    
        call FILTER_GPSSOL(nmaxs,ns,statids,lats,lons,alts,dts, &
          nmax,n,statid,hhmmss,tslot,lat,lon,alt,dt,obsvalue, &
          nobs,mask)

        IF (SUM(nobs(:,:)) .gt. 0) THEN
          call WRITE_OBSOUL_GPSSOL(fic_obsoul_gpssol_out, &
            nmax,nmaxs,ns,dat0,tim0,statids,date,hhmmss,tslot_cent, &
            lats,lons,alts,dts,obsvalue,bias,obserrs,nobs,mask, &
            ll_blacklist,ll_writerefdata)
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
