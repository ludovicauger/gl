PROGRAM gl
 
 !
 ! This program can:
 !
 ! Interpolate fields/gridpoints from projection (0,3,5,10) to (0,3,5,10)
 ! Rotate winds
 ! Convert a HIRLAM forecast to a FA file 
 ! List a grib file
 ! List a FA   file
 ! List a lfi  file
 ! Create new domain in projection (0,3,5,10)
 !
 ! Ulf Andrae, 2004-2006, SMHI
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE griblist
 USE namelist_control
 USE konstants
 USE fa_and_grib, ONLY : print_trans_tab,print_param_list
#ifdef ALADIN
 USE cadre,       ONLY : clear_cadre,lfainfo,clear_falfi
 USE spectral,    ONLY : clear_spectral
#endif

 IMPLICIT NONE

 !
 ! External 
 !

 INTEGER(KIND=jpim) :: iargc

 !
 ! Local
 !

 CHARACTER(LEN=200) ::  infile = 'domain',   &
                        arg    = ' '
 CHARACTER(LEN= 10) ::  action = 'DEFAULT'

 INTEGER(KIND=jpim), PARAMETER :: nunit = 09
 INTEGER(KIND=jpim), PARAMETER :: npar  = 1

 INTEGER(KIND=jpim) :: i,n,iret,        &
            numarg,ierr,                &
            lunit = 30,                 &
            ounit = 31

 LOGICAL :: found_namelist = .false.,   &
            found_file     = .false.

 !-------------------------------------

 ! Setup physical constants
 CALL ini_constants

 !
 ! Init namelist
 !

 CALL init_naminterp

#ifdef ALADIN
 ! Make sure Dr Hook does not call MPI init
 CALL C_DRHOOK_NOT_MPI()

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

#ifdef ALADIN
    CASE('-musc')
       action        = 'CONVERT'
       output_format = 'MUSC'
       input_format  = 'FA'
#endif ALADIN

    CASE('-i')
       WRITE(6,naminterp)
       STOP

    CASE('-igd')
       lignore_duplicates = .TRUE.

    CASE('-o')
       i = i+1
       CALL getarg(i,outfile)

#ifdef ALADIN
#ifdef FLUX
    CASE('-W')
       action         = 'CONVERT'
       write_gmt      = .TRUE.
       lpp_2D         = .TRUE.
       input_format   = 'FA'

    CASE('-w')
       write_gmt      = .FALSE.
       lpp_2D         = .TRUE.
       action         = 'CONVERT'
       input_format   = 'FA'
#endif FLUX

    CASE('-e')
       action='ECMWF'

    CASE('-d')
       lnhdyn  = .TRUE.

    CASE('-a')
       action='ALADIN'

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

    CASE('-p')
       action         = 'CONVERT'
       lphys_area     = .TRUE.
       input_format   = 'FA'

    CASE('-c')
       action         = 'CONVERT'
       input_format   = 'FA'

#if defined(ALADIN) && defined(USE_NETCDF)
    CASE('-nc')
       action         = 'CONVERT'
       lphys_area     = .TRUE.
       input_format   = 'FA'
       output_format  = 'NETCDF'
#endif

    CASE('-f')
       input_format = 'FA'

    CASE('-l')
       input_format = 'LFI'

    CASE('-sst')
       action='SST'

#else
    CASE('-e','-d','-p','-a','-c','-f','l','w','W','sst')

#endif

    CASE('-m')
       lmakemean = .TRUE.

    CASE('-s')
      printlev = 0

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

       IF ( printlev > 0 ) THEN
          WRITE(6,*)
          WRITE(6,*)'Using namelist :',TRIM(arg)
          WRITE(6,*)
       ENDIF

    CASE('-tp')
       CALL print_param_list
       STOP

    CASE('-t')
       CALL print_trans_tab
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

 IF (.NOT.found_file) THEN

    IF (found_namelist) THEN

       !
       ! Create new domain
       !

       IF (LEN(TRIM(outfile)) == 0 )outfile = TRIM(infile)//'.new'
       WRITE(6,*)'Empty domain created ',TRIM(outfile)
       CALL new_domain(ounit,outgeo,outfile, &
            ahalf,bhalf,afull,bfull,maxl)
       WRITE(6,*)'Output geometry:'
       CALL print_geo(outgeo)
       STOP

    ELSE 

       !
       ! Print help
       !

       WRITE(6,*)
#ifdef ALADIN
       WRITE(6,*)'USAGE: gl file [-n namelist_file] [-o output_file] -[lfgmicpasdetq]'

       WRITE(6,*)
       WRITE(6,*)'gl [-f] file, list the content of a file, -f for FA/lfi files  '
       WRITE(6,*)'-c    : Convert a FA/lfi file to grib ( -f implicit )          '
#ifdef USE_NETCDF
       WRITE(6,*)'-nc   : Convert a FA file to NetCDF output without extension zone'
       WRITE(6,*)'        (-f implicit )                                  '
#endif
       WRITE(6,*)'-p    : Convert a FA file to grib output without extension zone'
       WRITE(6,*)'        (-c and -f implicit )                                  '
       WRITE(6,*)'-musc : Convert a MUSC FA file ASCII ( -c implicit )           '
       WRITE(6,*)'-a    : Convert a HIRLAM file to ALADIN input                  '
       WRITE(6,*)'        climate_aladin assumed available                       '
       WRITE(6,*)'-d    : Together with -a it gives a (bogus) NH boundary file   '
       WRITE(6,*)'-e    : Convert a ECMWF file to ALADIN input                   '
       WRITE(6,*)'        climate_aladin assumed available                       '
#else
       WRITE(6,*)'USAGE: gl file [-n namelist_file] [-o output_file] -[migs]'
#endif

       WRITE(6,*)'-s    : Work as silent as possible                             '
#ifdef ALADIN
       WRITE(6,*)'-g    : Prints ksec/cadre/lfi info                             '
#else
       WRITE(6,*)'-g    : Prints ksec info                                       '
#endif
       WRITE(6,*)'-m    : Prints min,mean,max of the fields                      '
       WRITE(6,*)'-i    : Prints the namelist options (useless)                  '
       WRITE(6,*)'-tp   : Prints the GRIB parameter usage                        '
       WRITE(6,*)'-t    : Prints the FA/lfi/GRIB table (useful)                  '
       WRITE(6,*)'-q    : Cross check the FA/lfi/GRIB table (try)                '
       WRITE(6,*)'-pl X : Give polster_projlat in degrees                         '
       WRITE(6,*)
       WRITE(6,*)'gl file -n namelist_file : interpolates file according to      '
       WRITE(6,*)'                           namelist_file                       '
       WRITE(6,*)'gl -n namelist_file : creates an empty domain according to     '
       WRITE(6,*)'                      specifications in namelist_file          '
       WRITE(6,*)'-igd  : Set lignore_duplicates=F                               '
       WRITE(6,*)

       STOP

    ENDIF

 ENDIF

 SELECT CASE(TRIM(action))

#ifdef ALADIN

 CASE('ALADIN')

    !
    ! Create LBC file from HIRLAM data
    !
    CALL hl2ald(infile,outfile)

 CASE('ECMWF')

    !
    ! Create LBC file from ECMWF data
    !

    CALL ec2ald(infile,outfile)

 CASE('SST')

    !
    ! Interpolation of ECMWF SST and SIC with Land Sea Mask
    !
    WRITE(6,*)
    WRITE(6,*)'Interpolation of ECMWF SST and SIC with Land Sea Mask  '
    WRITE(6,*)

    CALL ec2ald_sst(infile,outfile)

#endif

 CASE ('CONVERT')

    IF (TRIM(input_format) == 'GRIB' .AND. TRIM(output_format)=='FA') THEN
       WRITE(6,*)
       WRITE(6,*)'Conversion from GRIB to FA is not straightforward'
       WRITE(6,*)
       STOP
    ENDIF

    !
    ! Make interpolation/copy according to namelist
    !

    
    CALL check_namelist
    CALL any2any(infile,outfile)


 CASE ('DEFAULT')

    IF (found_namelist) THEN

      !
      ! Make interpolation/copy according to namelist
      !
      
      n = 1
      NAM_LOOP : DO
  
         CALL check_namelist
         CALL any2any(infile,outfile)

         ! Reset some values
         do_set_ksec = .TRUE.
         CALL init_naminterp
  
         n = n + 1
         WRITE(6,*)'Read namelist number',n
         READ(nunit,naminterp,IOSTAT=iret)
         IF (iret /= 0 ) EXIT NAM_LOOP

      ENDDO NAM_LOOP

    ELSE

       !
       ! Make table of content
       !

       IF (TRIM(input_format)=='GRIB') THEN
          CALL gropen(lunit,infile)
          CALL pbclose(lunit,iret)
#ifdef ALADIN
       ELSEIF(TRIM(input_format) == 'FA' .OR. TRIM(input_format) == 'LFI' ) THEN
          CALL fa_or_lfi(infile,lunit)
          CALL lfifer(iret,lunit,' ')
          CALL clear_cadre
          CALL clear_spectral
#endif
       ELSE
          WRITE(6,*)'This should not happen in gl!'
          CALL abort
       ENDIF

    ENDIF

 CASE DEFAULT

    WRITE(6,*)'This should not happen in gl!'
    CALL abort

 END SELECT


 ! Cleanup
#ifdef ALADIN
 CALL clear_cadre
 CALL clear_falfi
 CALL clear_spectral
#endif
 CALL clear_gribhead(glist)
 CALL clear_gribhead(mem)

END PROGRAM gl
