PROGRAM create_forcing
 
 !
 ! This program can:
 !
 ! Read a sequence of grib/fa/lfi files and create output for offline SURFEX experiments
 ! Interpolate fields/gridpoints from projection (0,3,5,10) to (0,3,5,10)
 ! Rotate winds
 ! Map SURFEX variables to input variables
 ! Re-scale units to SURFEX units
 ! Call the external routine to write SURFEX OFFLINE forcing
 !
 ! Trygve Aspelien met.no
 !

 USE glkind, ONLY: jpim,jprb
 USE griblist, ONLY: glist,clear_gribhead
 USE namelist_control, only : printlev,forc_tstep,forc_interv,lffmin,&
                              input_format,output_format,naminterp,&
                              init_naminterp,check_namelist,lignore_duplicates,&
                              lphys_area,readkey
 USE surfex_forcing
 USE konstants, ONLY: ini_constants
 USE fa_and_grib, ONLY: print_trans_tab
 USE typez,       ONLY: gribkey
#ifdef ALADIN
 USE cadre,       ONLY: clear_cadre,lfainfo
 USE spectral,    ONLY: clear_spectral
#endif

 IMPLICIT NONE

 !
 ! External 
 !

 INTEGER(KIND=jpim) :: iargc,ifile

 !
 ! Local
 !

 CHARACTER(LEN=200) ::  dummy = 'dummy'
 CHARACTER(LEN=200) ::  arg    = ' '

 INTEGER(KIND=jpim), PARAMETER :: nunit = 09
 INTEGER(KIND=jpim), PARAMETER :: npar  = 1

 INTEGER(KIND=jpim) :: i,iret,numarg,ierr,lunit=30,nfiles=0
   
 INTEGER(KIND=jpim) :: base_date,base_time,valid_date,valid_time,fclength
 INTEGER(KIND=jpim) :: prev_date,prev_time,prev_fclength,ntry
 INTEGER(KIND=jpim) :: tstep,nrealtimes
 LOGICAL :: found_namelist = .false.
 LOGICAL :: found_model    = .false.
 LOGICAL :: found_times    = .false.

 !-------------------------------------

 ! Setup physical constants
 CALL ini_constants
 !
 ! Init namelist
 !
 CALL init_naminterp

 ntry = 0

#ifdef ALADIN
 ! Make sure Dr Hook does not call MPI init
 CALL C_DRHOOK_NOT_MPI()
 CALL lfifra(.FALSE.)
#endif

 ! Get number of arguments
 numarg = iargc()
 
 ! Loop over all arguments
 do ifile=1,2
   i = 1
   if (ifile == 2) then
     allocate(infiles(0:nfiles))
   endif
   nfiles=0
   ARG_LOOP : DO WHILE ( i <= numarg ) 
     CALL getarg(i,arg)
     SELECT CASE(arg)
#ifdef ALADIN
     CASE('-f')
       input_format = 'FA'
       lphys_area = .TRUE.
     CASE('-l')
       input_format = 'LFI'
#else
     CASE('-f','l')
#endif
     CASE('-s')
       printlev = 0
     CASE('-igd')
       lignore_duplicates = .TRUE.
     CASE('-n')
       found_namelist = .TRUE.
       i = i+1
       if ( ifile == 1 ) then
         CALL getarg(i,arg)
         OPEN(nunit,FILE=TRIM(arg),STATUS='OLD',IOSTAT=iret)
         IF (iret /= 0 ) THEN
           WRITE(6,*)'Could not open naminterp'
           CALL abort
         ENDIF
         READ(nunit,naminterp,IOSTAT=iret)
         IF (iret /= 0 ) THEN
           WRITE(6,*)'Could not read naminterp'
           WRITE(6,naminterp)
           CALL abort
         ENDIF
         IF ( printlev > 0 ) THEN
           WRITE(6,*)
           WRITE(6,*)'Using namelist :',TRIM(arg)
           WRITE(6,*)
         ENDIF
       endif
     CASE('-m')
       found_model = .TRUE.
       i = i+1
       if ( ifile == 1 ) then
         CALL getarg(i,arg)
         model=TRIM(arg)
       endif
     CASE DEFAULT
       nfiles=nfiles+1
       ntimes=nfiles
       if ( ifile == 2 ) then
         infiles(nfiles)= arg
       endif
     END SELECT
     i = i + 1
   ENDDO ARG_LOOP
 ENDDO
 
 ! Make choices
 IF ( (nfiles < 1 ) .or. ( .not.found_model )) THEN

   if (.not.found_model) then
     write(*,*)
     write(*,*) 'You must specify a model!'
   endif

   ! Print help
   WRITE(6,*)
   WRITE(6,*)'USAGE: create_forcing file [-n namelist_file] -m input_model -[f] file1 file2 .... fileN'
   WRITE(6,*)
   WRITE(6,*) 'In case two files are valid for the same time, the program assumes that from that file'
   WRITE(6,*) 'forcasts come from a newer cycle'
   WRITE(6,*)
   WRITE(6,*)'-f    : Input file(s) is/are FA/lfi file(s)'
   WRITE(6,*)'-s    : silent mode'
   WRITE(6,*)'-igd  : Set lignore_duplicates=F                               '
   WRITE(6,*)'To override default option use a namelist with correct values'
   CALL ABORT()
 ENDIF

 ! Override default variables by namelist
 IF (found_namelist) THEN
    CALL check_namelist
 ENDIF

 ! Initalize forcing step intervall in seconds
 if (lffmin) then
   ztstepfrc=forc_interv*forc_tstep
 else
   ztstepfrc=forc_interv*3600.
 endif

 ! Initialize parameters for model
 call surfex_forcing_init()

 ! Output format for surfex forcing output
 output_format="FORCING"
 sfx_t_ind=1
 do ifile=1,nfiles
   write(*,*) 'Create_forcing ',trim(infiles(ifile)),' ',trim(model),' ',sfx_t_ind
   CALL any2any(trim(infiles(ifile)),dummy)

   ! Check that the read time match with the last read + intervall
   base_date=glist%key(2)%yy*10000+glist%key(2)%mm*100+glist%key(2)%dd
   base_time=glist%key(2)%hh*10000+glist%key(2)%mn*100
   if (lffmin) then
     fclength=glist%key(2)%ff*forc_tstep
     tstep=forc_interv*forc_tstep
   else
     fclength=glist%key(2)%ff*3600
     tstep=forc_interv*3600
   endif
   call adddtg(base_date,base_time,fclength,valid_date,valid_time)
   if ( ifile > 1 ) then
     if ((valid_date /= newdate ) .or. (valid_time /= newtime)) then
       if ((valid_date == prev_date ) .and. (valid_time == prev_time)) then
         write(*,*) 'Same valid time as previous time found. Assuming starting on from a new cycle'
         write(*,*) 'This lead time: ',fclength,'Previous lead time: ',prev_fclength
         ntry=ntry+1
       endif 
       if (ntry > 1 ) then
         write(*,*) 'Mismatch in time for intervall (in seconds): ',tstep
         write(*,*) 'This is your ',ntry,' to find a valid file'
         write(*,*) '  Actual time: ',valid_date,valid_time
         write(*,*) 'Expected time: ',newdate,newtime
         call abort
       endif
     else
       write(*,*) 'Read file valid for: ',valid_date,valid_time
       ! Set next expected time
       call adddtg(valid_date,valid_time,tstep,newdate,newtime)
       if (printlev > 4 ) write(*,*) valid_date,valid_time,tstep,newdate,newtime
       ntry=0
       prev_date=valid_date
       prev_time=valid_time
       prev_fclength=fclength
       sfx_t_ind=sfx_t_ind+1
     endif
   else
     ! File1 has nothing to compare against....
     ! Set next expected time
     call adddtg(valid_date,valid_time,tstep,newdate,newtime)
     if (printlev > 4 ) write(*,*) valid_date,valid_time,tstep,newdate,newtime
     prev_date=valid_date
     prev_time=valid_time
     prev_fclength=fclength
     sfx_t_ind=sfx_t_ind+1
   endif

   ! Cleanup
#ifdef ALADIN
   CALL clear_cadre
#endif
   CALL clear_gribhead(glist)
   ! Clear the readkey otherwise setup_readkey will mess things up
   readkey = gribkey(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,-1,0,0,-1,-1, &
             0._jprb,0._jprb,0._jprb,0._jprb,'#',.TRUE.,.FALSE.)

 enddo

#ifdef ALADIN
   CALL clear_spectral
#endif


 nrealtimes=sfx_t_ind-1

 ! Rain is liquid + solid as defined in grb/postprocess.f90, remove solid
 PRAIN = PRAIN - PSNOW

 ! Write the forcing from buffer variables
 write(*,*) 'Writing forcing to files in format ',trim(yforcing_filetype)
 CALL write_forcing(YFORCING_FILETYPE,YEAR,MONTH,DAY,TIME,NPOINTS,NREALTIMES,ZTSTEPFRC,&
                    PCO2(1:nrealtimes,1:npoints),PDIR_SW(1:nrealtimes,1:npoints),PSCA_SW(1:nrealtimes,1:npoints),&
                    PLW(1:nrealtimes,1:npoints),PWINDSPEED(1:nrealtimes,1:npoints),PWINDDIR(1:nrealtimes,1:npoints),&
                    PRAIN(1:nrealtimes,1:npoints),PSNOW(1:nrealtimes,1:npoints),PTA(1:nrealtimes,1:npoints),&
                    PQA(1:nrealtimes,1:npoints),PPS(1:nrealtimes,1:npoints),PZREF(1:npoints),PUREF(1:npoints),&
                    PZS(1:npoints),PLON(1:npoints),PLAT(1:npoints))


 ! Cleanup
 call surfex_forcing_finalize()

END PROGRAM create_forcing
