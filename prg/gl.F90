PROGRAM gl
 
 !
 ! This program can:
 !
 ! Interpolate fields/gridpoints from projection (0,3,5,10) to (0,3,5,10)
 ! Rotate winds
 ! Convert a HIRLAM/ECMWF forecast to a FA file 
 ! List a grib file
 ! List a FA   file
 ! List a lfi  file
 ! Convert from FA/LFI to GRIB[1|2]/NETCDF
 ! Create new domain in projection (0,3,5,10)
 !
 ! Ulf Andrae, 2004-2017, SMHI
 !

 USE glkind,           ONLY : jpim
 USE grib_api_list,    ONLY : do_set_ksec,glist,lgribinfo,lgribprint, &
                              lmakemean, clear_grib_api_head
 USE namelist_control, ONLY : infile,input_format,input_source, &
                              lignore_duplicates,lignore_shortname, &
                              cignore_duplicates, &
                              lnhdyn,lphys_area,luse_full_name, &
                              naminterp,outfile,output_format, &
                              polster_projlat,printlev, &
                              check_namelist,init_naminterp
 USE konstants,        ONLY : ini_constants
 USE fa_and_grib,      ONLY : print_trans_tab,print_param_list
#ifdef ALADIN
 USE cadre,            ONLY : clear_cadre,lfainfo,clear_falfi
 USE glspectral,       ONLY : clear_spectral
#endif
 USE grib_api, ONLY : grib_close_file,grib_index_release
 USE timing

 IMPLICIT NONE

 !
 ! External 
 !

 INTEGER(KIND=jpim) :: iargc

 !
 ! Local
 !

 CHARACTER(LEN=200) :: arg    = ' '
 CHARACTER(LEN= 30) :: ctag
 CHARACTER(LEN= 10) :: action = 'DEFAULT'
 CHARACTER(LEN=  2) :: cid

 INTEGER(KIND=jpim), PARAMETER :: nunit = 09

 INTEGER(KIND=jpim) :: i,n,iret,numarg,ierr,id,tid

 LOGICAL :: found_namelist = .FALSE.,   &
            found_file     = .FALSE.,   &
            lconvert       = .FALSE.,   &
            ltiming        = .FALSE.

!$    integer(kind=jpim) :: omp_get_num_threads, omp_get_thread_num

 !-------------------------------------

!$omp parallel
!$    if ( omp_get_thread_num() == 0 ) then
!$       write(*,*) 'gl runs with OpenMP threads:', omp_get_num_threads()
!$    endif
!$omp end parallel

 tid=0
 CALL add_timing(tid,'Init')

 ! Init some variables
 id = -1 

 ! Setup physical constants
 CALL ini_constants

 !
 ! Init namelist
 !

 CALL init_naminterp

#ifdef ALADIN
 ! Make sure Dr Hook does not call MPI init
 CALL c_drhook_not_mpi()
 CALL lfifra(.FALSE.)
#endif

 !
 ! Get number of arguments
 !

 numarg = iargc()
 
 !
 ! Loop over all arguments
 !

 i = 1
 ARG_LOOP : DO WHILE ( i <= numarg ) 

    CALL getarg(i,arg)

    SELECT CASE(arg)

    CASE('-i')
       WRITE(6,naminterp)
       STOP

    CASE('-igd')
       cignore_duplicates = .TRUE.
       lignore_duplicates = .TRUE.

    CASE('-igs')
       lignore_shortname = .TRUE.

    CASE('-o')
       i = i+1
       CALL getarg(i,outfile)

#ifdef ALADIN
#if defined(ALADIN) && defined(USE_NETCDF)
    CASE('-nc')
       lconvert       = .TRUE.
       input_format   = 'FA'
       output_format  = 'NETCDF'
       lignore_duplicates = .TRUE.

    CASE('-ufn')
       luse_full_name = .TRUE.
#endif

    CASE('-musc')
       output_format = 'MUSC'
       input_format  = 'FA'
       lconvert      = .TRUE.

    CASE('-lbc')
       action='LBC'
       i = i+1
       CALL getarg(i,input_source)

    CASE('-d')
       lnhdyn  = .TRUE.

    CASE('-p')
       lphys_area     = .TRUE.
       input_format   = 'FA'
       lconvert       = .TRUE.

    CASE('-c')
       input_format   = 'FA'
       lconvert       = .TRUE.

    CASE('-f')
       input_format = 'FA'

    CASE('-l')
       input_format = 'LFI'

    CASE('-sst')
       action='SST'
       i = i+1
       CALL getarg(i,input_source)

     CASE('-sst3')
       action='MERGE_SST'
       found_file = .TRUE.
#else
    CASE('-d','-p','-c','-f','l','w','W','sst','-musc','-lbc','-nc')

#endif
    CASE('-pl')
       i = i+1
       CALL getarg(i,arg)
       READ(arg,*,IOSTAT=ierr)polster_projlat
       IF ( ierr /= 0 ) THEN
          WRITE(6,*)'Could not read -pl argument:',TRIM(arg)
          CALL abort
       ENDIF

    CASE('-of')
       i = i+1
       CALL getarg(i,arg)
       output_format  = TRIM(arg)

    CASE('-m')
       lmakemean = .TRUE.

    CASE('-v')
      lgribprint = .TRUE.
      printlev   = printlev + 1

    CASE('-s')
      printlev = printlev - 1

    CASE('-q')
       CALL cross_check_trans_tab
       STOP

    CASE('-g')
       lgribinfo  = .TRUE.

#ifdef ALADIN
       lfainfo    = .TRUE.
#endif

    CASE('-n')
       found_namelist = .TRUE.

       i = i+1
       CALL getarg(i,arg)
       OPEN(nunit,FILE=TRIM(arg),STATUS='OLD')
       READ(nunit,naminterp,IOSTAT=iret)
       IF (iret /= 0 ) THEN
          WRITE(6,*)'Could not open or read naminterp'
          WRITE(6,naminterp)
          CALL abort
       ENDIF
       WRITE(6,*)'Read namelist number',1

       IF ( printlev > 0 ) THEN
          WRITE(6,*)
          WRITE(6,*)'Using namelist :',TRIM(arg)
          WRITE(6,*)
       ENDIF

    CASE('-timing')
       ltiming = .TRUE.

    CASE('-tp')
       CALL print_param_list
       STOP

    CASE('-t')
       CALL print_trans_tab
       STOP

    CASE('-wa')
       CALL print_tab4wiki('ATMOSPHERE')
       STOP

    CASE('-ws')
       CALL print_tab4wiki('SURFEX')
       STOP

    CASE DEFAULT

       IF ( arg(1:1) == '-' ) THEN
         WRITE(6,*)'Uknown option:',TRIM(arg)
       ELSE
         found_file = .TRUE.
         infile     = arg
       ENDIF

    END SELECT

    i = i + 1

 ENDDO ARG_LOOP

 !
 ! Make choices
 !

 IF (.NOT.found_file .AND. TRIM(infile) == '#' ) THEN

   !
   ! Print help
   !

   WRITE(6,*)
#ifdef ALADIN
   WRITE(6,*)'USAGE: gl file [-n namelist_file] [-o output_file] -[lfgmicpsdtq] [-lbc CONF]'

   WRITE(6,*)
   WRITE(6,*)'gl [-f] file, list the content of a file, -f for FA/lfi files  '
   WRITE(6,*)'-c    : Convert a FA/lfi file to grib ( -f implicit )          '
   WRITE(6,*)'-of GRIB[1|2] : Specify output format                          '
#ifdef USE_NETCDF
   WRITE(6,*)'-nc   : Convert a FA file to NetCDF output without extension zone'
   WRITE(6,*)'        (-f implicit )                                  '
   WRITE(6,*)'-ufn  : Use the FA name as output name in NETCDF               '
#endif
   WRITE(6,*)'-p    : Convert a FA file to grib output without extension zone'
   WRITE(6,*)'        (-c and -f implicit )                                  '
   WRITE(6,*)'-musc : Convert a MUSC FA file ASCII ( -c implicit )           '
   WRITE(6,*)'-lbc ARG : Convert a CONF file to HARMONIE input               '
   WRITE(6,*)'           where CONF is ifs or hir as in ECMWF/HIRLAM data    '
   WRITE(6,*)'        climate_aladin assumed available                       '
   WRITE(6,*)'-d    : Together with -lbc it gives a (bogus) NH boundary file   '
   WRITE(6,*)'        climate_aladin assumed available                       '
#else
   WRITE(6,*)'USAGE: gl file [-n namelist_file] [-o output_file] -[migs]'
#endif

   WRITE(6,*)'-s    : Work as silent as possible                             '
   WRITE(6,*)'-v    : Increase verbosity                                     '
#ifdef ALADIN
   WRITE(6,*)'-g    : Prints ksec/cadre/lfi info                             '
#else
   WRITE(6,*)'-g    : Prints ksec info                                       '
#endif
   WRITE(6,*)'-m    : Prints min,mean,max of the fields                      '
   WRITE(6,*)'-i    : Prints the namelist options (useless)                  '
   WRITE(6,*)'-tp   : Prints the GRIB parameter usage                        '
   WRITE(6,*)'-t    : Prints the FA/lfi/GRIB table (useful)                  '
   WRITE(6,*)'-wa   : Prints the atmosphere FA/NETCDF/GRIB table in wiki fmt '
   WRITE(6,*)'-ws   : Prints the surfex FA/NETCDF/GRIB table in wiki fmt     '
   WRITE(6,*)'-q    : Cross check the FA/lfi/GRIB table (try it)             '
   WRITE(6,*)'-pl X : Give polster_projlat in degrees                        '
   WRITE(6,*)
   WRITE(6,*)'gl file -n namelist_file : interpolates file according to      '
   WRITE(6,*)'                           namelist_file                       '
   WRITE(6,*)'gl -n namelist_file : creates an empty domain according to     '
   WRITE(6,*)'                      specifications in namelist_file          '
   WRITE(6,*)'-igd  : Set lignore_duplicates=T                               '
   WRITE(6,*)'-igs  : Set lignore_shortname=T. Use indicatorOfParameter      '
   WRITE(6,*)'            instead of shortName for selection                 '
   WRITE(6,*)
   WRITE(6,*)' -timing : Record and display time elapsed for each namelist   '
   WRITE(6,*)

   STOP

 ENDIF

 SELECT CASE(TRIM(action))

#ifdef ALADIN

 CASE('LBC')

    !
    ! Create LBC file from any data
    !

    CALL any2harm(infile,outfile)

 CASE('SST')

    !
    ! Interpolation of ECMWF SST and SIC with Land Sea Mask
    !
    WRITE(6,*)
    WRITE(6,*)'Interpolation of ECMWF SST and SIC with Land Sea Mask  '
    WRITE(6,*)

    CALL ec2ald_sst(infile,outfile)

 CASE('MERGE_SST')

    !
    ! Interpolation and merging of ECMWF SST and SIC with possibly more data sources using Land Sea Mask
    !
    WRITE(6,*)
    WRITE(6,*)'Interpolation and merging of ECMWF SST and SIC with possibly more data sources using Land Sea Mask  '
    WRITE(6,*)

    CALL merge_ocean2harm(outfile)

#endif

 CASE ('DEFAULT')

    IF (found_namelist .OR. lconvert) THEN

    !
    ! Make interpolation/copy according to namelist
    !
    IF ( ltiming ) CALL acc_timing(tid,'Init')
      
      n = 1
      NAM_LOOP : DO

        IF ( ltiming ) THEN
         tid=0
         WRITE(cid,'(I2.2)')n
         ctag = 'Loop_'//cid
         CALL add_timing(tid,ctag)
        ENDIF
        CALL check_namelist
        CALL any2any(infile,outfile)
        IF ( ltiming ) THEN
         CALL acc_timing(tid,ctag)
        ENDIF

        IF (.NOT. found_namelist ) EXIT NAM_LOOP

        ! Reset some values
        do_set_ksec = .TRUE.
        CALL init_naminterp
  
        n = n + 1
        READ(nunit,naminterp,IOSTAT=iret)
        SELECT CASE(iret)
         CASE( 0)
          WRITE(6,*)'Read namelist number',n
         CASE(-1)
          EXIT NAM_LOOP
         CASE DEFAULT
          WRITE(6,*)'Read namelist number',n
          WRITE(6,*)'Error reading namelist',iret
          CALL abort
        END SELECT

      ENDDO NAM_LOOP

    ELSE

       !
       ! Make table of content
       !

       IF (TRIM(input_format)=='GRIB') THEN
          CALL gropen(id,infile)
          CALL grib_index_release(glist(id)%idx)
          CALL grib_close_file(glist(id)%unit)
#ifdef ALADIN
       ELSEIF(TRIM(input_format) == 'FA' .OR. TRIM(input_format) == 'LFI' ) THEN
          CALL fa_or_lfi(id,infile)
          CALL lfifer(iret,glist(id)%unit,' ')
          CALL clear_cadre
          CALL clear_spectral
#endif
       ELSE
          WRITE(6,*)'This should not happen in gl!'
          CALL abort
       ENDIF
       ! Clear header information
       CALL clear_grib_api_head(glist(id))

    ENDIF

 CASE DEFAULT

    WRITE(6,*)'This should not happen in gl!'
    CALL abort

 END SELECT


 ! Cleanup
#ifdef ALADIN
 CALL clear_cadre
! CALL clear_falfi
 CALL clear_spectral
#endif

 IF ( ltiming ) CALL view_timing

END PROGRAM gl
