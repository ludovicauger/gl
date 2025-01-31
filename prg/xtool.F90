PROGRAM xtool

 ! 
 ! Tool for GRIB/FA/LFI file comparison and modification
 !
 ! Read two files and perform operator on the fields
 ! 
 ! Output is a new field with the same meta information as 
 ! the first field or a summary on the screen
 !
 ! Fields may be interpolated or resampled
 !
 ! Ulf Andrae, SMHI, 2008-2017
 !

 USE glkind,           ONLY : jpim,jprb,jpib
 USE typez,            ONLY : grib_api_key
 USE namelist_control, ONLY : ahalf,bhalf,change_keys,input_format, &
                              lbiper,lignore_duplicates, &
                              lignore_shortname,lmisval,lphys_area, &
                              lcheck_misval, &
                              lresample,misval,rmisval,naminterp,operator, &
                              order,outgeo,outfile,outkey,output_format,&
                              printlev,readkey,rvalue,salff,salmaxobj, &
                              thres_scale,xkey, init_naminterp,main_prog
 USE grib_api_list,    ONLY : glist,lgribinfo,lgribprint,lmakemean, &
                              clear_grib_api_head,print_grib_api_key, &
                              soft_check_key, soft_check_key_name
 USE interpol,         ONLY : demand_inside,missing_data, clear_interpol, &
                              interpolate,resample,setup_interpol, &
                              set_interpol_misval,setup_weights
 USE fa_and_grib,      ONLY : grib_text
#ifdef ALADIN
 USE cadre,            ONLY : clear_cadre, lxundef_is_set
 USE glspectral,       ONLY : clear_spectral
 USE hacks,            ONLY : c_drhook_not_mpi
#endif
 USE grib_api, ONLY : grib_close_file

 IMPLICIT NONE

 ! Parameters
 INTEGER(KIND=jpim), PARAMETER :: nunit = 9   ! Namelist unit
 INTEGER(KIND=jpim), PARAMETER :: mid   = 3   ! Maximum number of different fields

 REAL(KIND=jprb), PARAMETER :: zeps_geo = 1.e-6_jprb

 REAL(KIND=jprb) :: zeps = 1.e-10_jprb

 ! External
 INTEGER(KIND=jpim) :: iargc

 ! Local
 INTEGER(KIND=jpim) ::         &
            numarg,i,j,id,     &
            nreadkey,npppkey,  &
            iret,llinc,        &
            sll(mid),          &
            ell(mid),          &
            fcint,ll(mid),     &
            tdate,ttime,       &
            ndate,ntime,       &
            nacc,nmiss,nid,    &
            npts,nptsmiss,     &
            aid,ito,           &
            nin,nfa,           &
            indsfx,            &
            smbr,embr,cmbr,    &
            indmin,indmax

 INTEGER(KIND=jpib) ::         &
            sdtg(mid),         &
            edtg(mid),         &
            cdtg(mid)

 REAL(KIND=jprb)    :: insize,outsize,bias,rms,     &
                       mindiff,maxdiff,rescale_value

 TYPE(grib_api_key)  :: key

 REAL(KIND=jprb), ALLOCATABLE ::     tmp(:,:),       &
                          fld(:,:,:),     &
                       allfld(:,:,:),     &
                      allfld2(:,:,:),     &
                       accfld(:,:,:),     &
                      accfld2(:,:,:)

 CHARACTER(LEN=2) :: cmonth,cday,caccu
 CHARACTER(LEN=4) :: cyear
 CHARACTER(LEN=8) :: iform(mid)
 CHARACTER(LEN=150) :: arg,unit,          &
                       path(mid),         &
                       accu_input_file ='#'
 
 LOGICAL :: do_interpol(mid),              &
               rot_diff(mid),              &
              spec_diff(mid),              &
            print_first,                   & 
            found_file,ldum,ldum2,ldum3,   &
            lsetup_readkey,                &
            bookkeeping,rescaling,do_plev, &
            found_any_file,                &
            lmisval_field,lsame,           &
            demand_equal,lprint_summary

 LOGICAL, ALLOCATABLE :: ltmp(:,:),ltmp_resample(:,:), &
                         lmap(:,:,:),                  & ! T: none of the input fields has a missing value
                         lmapor(:,:),                  & ! T: any of the input fields has a valid value (not a missing value)
                         lmapsame(:),                  & ! T: distribution of missing values is the same in input fields (lmap = lmapor)
                         luse(:)                         ! T: use the field, not all points are missing 

#ifdef ALADIN
 CHARACTER(LEN=8) :: framework(mid)='ALD'
#endif
 !------------------------------------------------------------
#ifdef ALADIN

 ! Make sure Dr Hook does not call MPI init
 CALL C_DRHOOK_NOT_MPI()

#endif

 !
 ! Init
 !
 main_prog = 'xtool'

 CALL init_naminterp

 print_first = .TRUE.
  ll   = 0
 sll   = -1
 ell   = -1
 llinc = 1
 sdtg  = -1 
 edtg  = -1 
 fcint = -1
 ll(1) = -1
 ll(2) = -1
 ll(3) = -1
 smbr  = -1
 embr  = -1
 cmbr  = -1
 path        = '#'
 iform       = 'GRIB'

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 lmakemean  = .FALSE.
 demand_equal = .FALSE.

 nacc   = 0
 nmiss  = 0

 lsetup_readkey = .TRUE.
 bookkeeping    = .FALSE.
 rescaling      = .FALSE.
 found_any_file = .FALSE.

 do_interpol = .FALSE.
 rot_diff    = .FALSE.
 spec_diff   = .FALSE.

 DO i=1,3
  j=i
  CALL allocate_grib_api_head(j)
 ENDDO

 !
 ! Get number of arguments
 !

 numarg = iargc()

 IF ( numarg == 0 ) CALL xtool_help
 
 !
 ! Loop over all arguments
 !

 i = 1
 ARG_LOOP : DO WHILE ( i <= numarg )

    CALL getarg(i,arg)

    SELECT CASE(arg)

    CASE('-igs')

      lignore_shortname = .TRUE.

    CASE('-de')

      demand_equal = .TRUE.

    CASE('-igd')

      lignore_duplicates = .TRUE.

    CASE('-a')
       i = i+1
       CALL getarg(i,accu_input_file)
       bookkeeping = .TRUE.

    CASE('-h','--help','-help')
      CALL xtool_help
      STOP

    CASE('-sll')
       i = i+1
       CALL getarg(i,arg)
       sll(1) = hhmm2mm(arg)
       sll(2) = sll(1)
    CASE('-sll1')
       i = i+1
       CALL getarg(i,arg)
       sll(1) = hhmm2mm(arg)
    CASE('-sll2')
       i = i+1
       CALL getarg(i,arg)
       sll(2) = hhmm2mm(arg)
    CASE('-sll3')
       i = i+1
       CALL getarg(i,arg)
       sll(3) = hhmm2mm(arg)

    CASE('-ell')
       i = i+1
       CALL getarg(i,arg)
       ell(1) = hhmm2mm(arg)
       ell(2) = ell(1)
    CASE('-ell1')
       i = i+1
       CALL getarg(i,arg)
       ell(1) = hhmm2mm(arg)
    CASE('-ell2')
       i = i+1
       CALL getarg(i,arg)
       ell(2) = hhmm2mm(arg)
    CASE('-ell3')
       i = i+1
       CALL getarg(i,arg)
       ell(3) = hhmm2mm(arg)

    CASE('-llinc')
       i = i+1
       CALL getarg(i,arg)
       llinc = hhmm2mm(arg)

    CASE('-sdtg')
       i = i+1
       CALL getarg(i,arg)
       sdtg(1) = arg2dtg(arg)
       sdtg(2) = sdtg(1)
    CASE('-sdtg1')
       i = i+1
       CALL getarg(i,arg)
       sdtg(1) = arg2dtg(arg)
    CASE('-sdtg2')
       i = i+1
       CALL getarg(i,arg)
       sdtg(2) = arg2dtg(arg)
    CASE('-sdtg3')
       i = i+1
       CALL getarg(i,arg)
       sdtg(3) = arg2dtg(arg)

    CASE('-edtg')
       i = i+1
       CALL getarg(i,arg)
       edtg(1) = arg2dtg(arg)
       edtg(2) = edtg(1)
    CASE('-edtg1')
       i = i+1
       CALL getarg(i,arg)
       edtg(1) = arg2dtg(arg)
    CASE('-edtg2')
       i = i+1
       CALL getarg(i,arg)
       edtg(2) = arg2dtg(arg)
    CASE('-edtg3')
       i = i+1
       CALL getarg(i,arg)
       edtg(3) = arg2dtg(arg)

    CASE('-ll')
       i = i+1
       CALL getarg(i,arg)
       ll(1) = hhmm2mm(arg)
       ll(2) = ll(1)
    CASE('-ll1')
       i = i+1
       CALL getarg(i,arg)
       ll(1) = hhmm2mm(arg)
    CASE('-ll2')
       i = i+1
       CALL getarg(i,arg)
       ll(2) = hhmm2mm(arg)
    CASE('-ll3')
       i = i+1
       CALL getarg(i,arg)
       ll(3) = hhmm2mm(arg)

    CASE('-cmbr')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')cmbr
    CASE('-smbr')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')smbr
    CASE('-embr')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')embr

    CASE('-fcint')
       i = i+1
       CALL getarg(i,arg)
       fcint = hhmm2mm(arg)

    CASE('-p1')
       i = i+1
       CALL getarg(i,path(1))
    CASE('-p2')
       i = i+1
       CALL getarg(i,path(2))
    CASE('-p3')
       i = i+1
       CALL getarg(i,path(3))

    CASE('-i1')
       i = i+1
       CALL getarg(i,iform(1))
    CASE('-i2')
       i = i+1
       CALL getarg(i,iform(2))
    CASE('-i3')
       i = i+1
       CALL getarg(i,iform(3))

    CASE('-f1')
       i = i+1
       CALL getarg(i,glist(1)%fname)
    CASE('-f2')
       i = i+1
       CALL getarg(i,glist(2)%fname)
    CASE('-f3')
       i = i+1
       CALL getarg(i,glist(3)%fname)

    CASE('-op')
       i = i+1
       CALL getarg(i,operator)

    CASE('-to')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')ito
       zeps = 10.**(ito)

    CASE('-of')
       i = i+1
       CALL getarg(i,output_format)

    CASE('-o')
       i = i+1
       CALL getarg(i,outfile)

    CASE('-v')
       printlev = printlev + 1

    CASE('-s')
       printlev = printlev - 1

    CASE('-g')
       lgribinfo  = .TRUE.

    CASE('-m')
       lmakemean = .TRUE.

    CASE('-p')
       lphys_area     = .TRUE.

    CASE('-r')
       i = i+1
       CALL getarg(i,arg)
       READ(arg,*) rescale_value
       rescaling = .TRUE.

    CASE('-n')

       i = i+1
       CALL getarg(i,arg)
       OPEN(nunit,FILE=TRIM(arg),STATUS='OLD')
       READ(nunit,naminterp,IOSTAT=iret)
       IF (iret /= 0 ) THEN
          WRITE(6,'(2A)')'Could not open or read nameinterp ',TRIM(arg)
          WRITE(6,naminterp)

          CALL abort
       ENDIF

       IF ( printlev > 0 ) THEN
          WRITE(6,*)
          WRITE(6,'(2A)')'Using namelist :',TRIM(arg)
          WRITE(6,*)
       ENDIF

#ifdef ALADIN
    CASE('-f')
       iform = 'FA'
    CASE('-l')
       iform = 'LFI'
#endif

    CASE DEFAULT

       i = i+1
       WRITE(6,'(2A)')'Unknown handle:',TRIM(arg)

    END SELECT

    i = i + 1

 ENDDO ARG_LOOP

 IF ( sdtg(1) == -1 .AND. smbr == -1 ) THEN

   ! No period given

   IF ( TRIM(glist(1)%fname) == '#')  THEN
      WRITE(6,*)'Please give filename as: -f1 NAME1 [ -f2 NAME2 ]'
      CALL abort
   ENDIF

   nid = 1

   IF (  TRIM(glist(2)%fname) /= '#' ) nid = 2
   IF (  TRIM(glist(3)%fname) /= '#' ) nid = 3

 ELSE
   IF ( TRIM(path(1)) == '#' ) THEN
      WRITE(6,*)'Please give filepath as: -p1 PATH1 -p2 PATH2'
      CALL abort
   ELSEIF ( TRIM(path(2)) == '#' ) THEN
      nid = 1
   ELSEIF ( TRIM(path(3)) == '#' ) THEN
      nid = 2
   ELSE 
      nid = 3
   ENDIF
 ENDIF

 ! Print summary

 IF ( sdtg(1) /= -1_jpib .OR. smbr /= -1 ) THEN

    IF ( sdtg(2) == -1_jpib .AND. nid > 1 ) THEN

       tdate = sdtg(1)/10000
       ttime = MOD(cdtg(1),10000)*100
       CALL adddtg(tdate,ttime,60*(ll(1)-ll(2)),ndate,ntime)
       sdtg(2) = ndate*10000_jpib + ntime/100_jpib

       tdate = edtg(1)/10000
       ttime = MOD(edtg(1),10000)*100
       CALL adddtg(tdate,ttime,60*(ll(1)-ll(2)),ndate,ntime)
       edtg(2) = ndate*10000_jprb + ntime/100_jpib

    ENDIF

    IF ( nid == 1) THEN
       IF ( sdtg(1) /= -1 ) &
       WRITE(6,*)'Period ',sdtg(1),edtg(1),ll(1)
       IF ( sll(1) /= -1 ) &
       WRITE(6,*)'Forecasts ',sll(1),ell(1),llinc
       IF ( fcint /= -1 ) &
       WRITE(6,*)'Forecast interval is ',fcint
       WRITE(6,'(2A)')'Path :',TRIM(path(1))
    ELSE
       WRITE(6,*)'Period first  file',sdtg(1),edtg(1),ll(1)
       WRITE(6,*)'Period second file',sdtg(2),edtg(2),ll(2)
       WRITE(6,*)'Forecast interval is ',fcint
       WRITE(6,'(2A)')'Path first  file:',TRIM(path(1))
       WRITE(6,'(2A)')'Path second file:',TRIM(path(2))
    ENDIF
 ELSE
    WRITE(6,'(2A)')'First  file:',TRIM(glist(1)%fname)
    WRITE(6,'(2A)')'Second file:',TRIM(glist(2)%fname)
    IF ( nid == 3 ) WRITE(6,'(2A)')'Third  file:',TRIM(glist(3)%fname)
 ENDIF

 WRITE(6,'(2A)')'Operator is ',TRIM(operator)
 WRITE(6,*)'nid is',nid
 WRITE(6,'(2A)')'Output format is ',TRIM(output_format)
 IF ( TRIM(output_format) /= 'SCREEN' .AND. &
      TRIM(output_format) /= 'NETCDF' ) THEN
   IF ( LEN(TRIM(outfile)) == 0 ) outfile = 'test.grb'
   WRITE(6,'(2A)')'Output file is ',TRIM(outfile)
 ENDIF
 IF (rescaling) THEN
   WRITE(6,*)'!!!!!!!!!!!!!!!!!!!!!!'
   WRITE(6,*)'Output is rescaled by ',rescale_value
   WRITE(6,*)'!!!!!!!!!!!!!!!!!!!!!!'
 ENDIF

 ! Set current dtg and forecast length
 cdtg = sdtg
 DO i=1,nid
   IF ( sll(i) == -1 ) sll(i) = ll(i)
   IF ( sll(i) >  -1 )  ll(i) = sll(i)
   IF ( ell(i) == -1 ) ell(i) = sll(i)
 ENDDO
 IF ( cmbr == -1 ) cmbr = smbr
 IF ( embr == -1 ) embr = smbr

 IF ( TRIM(accu_input_file) /= '#' ) THEN

    INQUIRE(FILE=accu_input_file,EXIST=found_file)
    IF (.NOT. found_file) THEN
       WRITE(6,'(2A)')'Could not find ',TRIM(accu_input_file)
       CALL abort
    ENDIF

    CALL gropen(aid,accu_input_file)
    IF ( outgeo%gridtype == '#' ) THEN
       outgeo = glist(aid)%geo
    ELSE
       CALL same_geo(outgeo,glist(aid)%geo,zeps_geo, &
            do_interpol(1),rot_diff(1),spec_diff(1))
       IF ( ANY((/do_interpol(1),rot_diff(1),spec_diff(1)/)) ) THEN
          WRITE(6,*)'Accumulation and output geometry differ'
          CALL abort
       ENDIF
    ENDIF
    WRITE(6,*)
    WRITE(6,*)'Accumulation field '
    CALL print_geo(outgeo)

    CALL setup_readkey(aid,nreadkey,npppkey,do_plev)
    lsetup_readkey = .FALSE.

    ALLOCATE(accfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
    accfld = 0._jprb

    DO j=1,nreadkey

       key=readkey(j)

       ! Copy date information
       CALL soft_check_key(key,glist(aid)%key,glist(aid)%nkey)

       key=glist(aid)%key(key%pos)
       CALL gread(aid,       &
                  outgeo%nlon,  &
                  outgeo%nlat,  &
                  key,accfld(:,:,j))

    ENDDO

    CALL grib_close_file(glist(aid)%unit)
    CALL clear_grib_api_head(glist(aid))

    nacc  = key%nacc
    nmiss = key%miss
    WRITE(6,*)'Accumulation information in file (accumulated/missing)',nacc,nmiss
    WRITE(6,*)

    SELECT CASE(TRIM(operator))

       CASE('RMSE','RMS')
   
          accfld = nacc * accfld**2
   
       CASE('DIFF','AVE')
        
          accfld = nacc * accfld 

       CASE('SQR','PROD','SUM','MIN','MAX')
        
          accfld = accfld 

       CASE DEFAULT

          WRITE(6,'(2A)')'Unknown operator for accumulation file',TRIM(operator)
          CALL abort
   
       END SELECT 
   

 ENDIF

 TIME_LOOP : DO

  DO id = 1,nid

    ! If this is a time loop we have to construct the filename from path
    IF ( cdtg(id) /=-1 .OR. cmbr /= -1 ) THEN
       CALL check_path(cdtg(id),ll(id),cmbr,path(id),glist(id)%fname)
    ENDIF
    INQUIRE(FILE=glist(id)%fname,EXIST=found_file)
 
    IF (.NOT. found_file) THEN

       nmiss = nmiss + 1
       WRITE(6,'(2A)')'Could not find  :',TRIM(glist(id)%fname)
       WRITE(6,*)'Skip this time '

       IF ( demand_equal ) CALL abort

       DO i = 1,id-1

          !
          ! Close GRIB/FA/lfi files
          !

          SELECT CASE(TRIM(iform(i)))
           CASE('GRIB')
             CALL grib_close_file(glist(i)%unit)
#ifdef ALADIN
           CASE('FA')
             CALL fairme(iret,glist(i)%unit,'KEEP')
           CASE('LFI')
             CALL lfifer(iret,glist(i)%unit,'CLOSE')
#endif
          END SELECT

       ENDDO

       DO i=1,nid

         ll(i) = ll(i) + llinc
         IF ( ll(i) > ell(i) ) THEN
          ll(i) = sll(i)
          tdate = cdtg(i)/10000
          ttime = MOD(cdtg(i),10000)*100
          CALL adddtg(tdate,ttime,60*fcint,ndate,ntime)
          cdtg(i) = ndate*10000_jpib + ntime/100_jpib
          IF ( cdtg(i) > edtg(i) ) EXIT TIME_LOOP
         ENDIF

       ENDDO

       CYCLE TIME_LOOP

    ENDIF

    IF ( bookkeeping ) &
    WRITE(6,'(2A)')'BOOKKEEPING Use ',TRIM(glist(id)%fname)

    SELECT CASE(TRIM(iform(id)))

    CASE('GRIB')
       i = id
       CALL gropen(i,glist(id)%fname)

#ifdef ALADIN
    CASE('FA')
       glist(id)%unit = 30 + id 
       WRITE(framework(id)(4:5),'(I2.2)')glist(id)%unit
       CALL fl(id)
       lcheck_misval = ( lcheck_misval .OR. lxundef_is_set )
    CASE('LFI')
       glist(id)%unit = 30 + id 
       i = id
       CALL openlfi(i)
#endif
    CASE DEFAULT

       WRITE(6,*)'This file format is not supported ',TRIM(iform(id))
       CALL abort

    END SELECT


    IF ( print_first .AND. id == 1 .AND. lsetup_readkey ) THEN
       CALL setup_readkey(id,nreadkey,npppkey,do_plev)
       lsetup_readkey = .FALSE.
    ENDIF

 ENDDO

 ! Open and fill table of content for both files

 IF ( print_first .AND. printlev > 0 ) THEN
    WRITE(6,*)'Field ',1
    CALL print_geo(glist(1)%geo)
    IF ( nid > 1 ) THEN
       WRITE(6,*)'Field ',2
       CALL print_geo(glist(2)%geo)
    ENDIF
    WRITE(6,*)
 ENDIF

 ! Setup geometry

 IF ( outgeo%gridtype == '#' ) THEN
#ifdef ALADIN
    IF ( TRIM(iform(1)) == 'FA' ) input_format = 'FA'
#endif
    CALL adjust_area(1,outgeo,ldum)
 ENDIF

 !
 ! Abort in case of different spectral geometries
 ! Handling of two or more different spectral representations
 ! is not coded yet
 !

 nfa = 0
 nin = 0
 DO id=1,nid
    CALL same_geo(outgeo,glist(id)%geo,zeps_geo, &
                  do_interpol(id),rot_diff(id),spec_diff(id))
    IF ( TRIM(iform(id)) == 'FA' ) nfa = nfa + 1
    IF ( do_interpol(id)         ) nin = nin + 1
 ENDDO

 IF ( nfa >= 2 .AND. nin >= 1 ) THEN
    CALL same_geo(glist(1)%geo,glist(2)%geo,zeps_geo,ldum,ldum2,ldum3)
    IF ( nfa == 2 .AND. ldum3 ) THEN
       WRITE(6,*)'Cannot handle different spectral geometries'
       WRITE(6,*)'Please convert to grib or grid point space first'
       CALL abort
    ENDIF
 ENDIF

 !
 ! Interpolation summary
 !

 IF ( ANY(do_interpol(1:nid)) .AND. print_first ) THEN
    WRITE(6,*)'Fields will be interpolated to:'
    CALL print_geo(outgeo)
    WRITE(6,*)'Interpolation flags for the different files',do_interpol(1:nid)
    WRITE(6,*)'Interpolation order :',order
 ENDIF

 IF ( print_first ) print_first = .FALSE.

 IF (.NOT.ALLOCATED(lmap)    ) ALLOCATE(    lmap(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
 IF (.NOT.ALLOCATED(lmapor)  ) ALLOCATE(  lmapor(outgeo%nlon,outgeo%nlat))
 IF (.NOT.ALLOCATED(fld)     ) ALLOCATE(     fld(outgeo%nlon,outgeo%nlat,nid))
 IF (.NOT.ALLOCATED(allfld)  ) ALLOCATE(  allfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
 IF (.NOT.ALLOCATED(luse)    ) ALLOCATE(    luse(nreadkey+npppkey))
 IF (.NOT.ALLOCATED(lmapsame)) ALLOCATE(lmapsame(nreadkey+npppkey))

 IF (.NOT.ALLOCATED(accfld) .AND. &
      ( cdtg(1) /= -1 .OR. cmbr /= -1 ) ) THEN
     ALLOCATE(accfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
     accfld = 0._jprb
 ENDIF

 found_any_file = .TRUE.
 luse           = .FALSE.
 lmapsame       = .FALSE.

 !
 ! Loop over all requested fields 
 !

 DO j=1,nreadkey

    key=readkey(j)

    IF (lcheck_misval) THEN
       CALL set_interpol_misval(rmisval)
    ENDIF
    fld = missing_data
    allfld(:,:,j) = missing_data

    DO id = 1,nid

       !
       ! Switch reading key if requested
       !

       IF ( change_keys .AND. id > 1 ) key=xkey(j,id)

       IF ( ALLOCATED(tmp) ) DEALLOCATE(tmp)
       ALLOCATE(tmp(glist(id)%geo%nlon,glist(id)%geo%nlat))

       ! Copy date information and match record
       IF ( key%faname /= '#' ) THEN
         CALL soft_check_key_name(key,glist(id)%key,glist(id)%nkey)
       ELSE
         CALL soft_check_key(key,glist(id)%key,glist(id)%nkey)
       ENDIF

       lmisval_field = .FALSE.

       SELECT CASE(TRIM(iform(id)))

       CASE('GRIB')

         IF ( key%pos /= -1 ) THEN
          CALL gread(id,                     &
                     glist(id)%geo%nlon,     &
                     glist(id)%geo%nlat,     &
                     glist(id)%key(key%pos), &
                     tmp)      
         ELSE
          IF ( printlev > 0 ) &
          CALL print_grib_api_key('Missing',key)
          lmisval_field = .TRUE.
          tmp = misval
         ENDIF

#ifdef ALADIN
       CASE('FA')
         IF ( key%pos /= -1 ) THEN
          CALL  fread(id,                  &
                      glist(id)%geo%nlon,  &
                      glist(id)%geo%nlat,  &
                      key,tmp)

            IF ( TRIM(key%faname) == 'SURFPRESSION' .AND.  MAXVAL(tmp) < 100._jprb ) &
            tmp = EXP(tmp)
         ELSE
            IF ( printlev > 0 ) &
            CALL print_grib_api_key('Missing',key)
            lmisval_field = .TRUE.
            tmp = misval
          ENDIF

       CASE('LFI')

          IF ( key%pos /= -1 ) THEN
            CALL  lfiread(glist(id)%unit,  &
                      glist(id)%geo%nlon,  &
                      glist(id)%geo%nlat,  &
                      key,tmp)

          ELSE
            IF ( printlev > 0 ) &
            CALL print_grib_api_key('Missing',key)
            lmisval_field = .TRUE.
            tmp = misval
          ENDIF

#endif

       END SELECT
   
       IF ( do_interpol(id)) THEN

          CALL clear_interpol
          IF (lcheck_misval) THEN
             CALL set_interpol_misval(rmisval)
          ENDIF
          demand_inside = .FALSE.

          IF ( ALLOCATED(ltmp) ) DEALLOCATE(ltmp)
          ALLOCATE(ltmp(glist(id)%geo%nlon,glist(id)%geo%nlat))
          ltmp = .TRUE.

          IF ( (lmisval_field .OR. lmisval)   &
                .OR. TRIM(operator) == 'SAL' ) THEN
             WHERE(ABS(tmp - misval ) < 1._jprb ) ltmp = .FALSE.
          ENDIF

          IF ( lresample ) THEN

             ! Make resolution comparison in meters
             insize  =  glist(id)%geo%dlat
             outsize =         outgeo%dlat

             IF ( insize  < 5._jprb ) insize  = insize * 110000._jprb
             IF ( outsize < 5._jprb ) outsize = outsize * 110000._jprb

             IF ( insize > outsize ) THEN

                !
                ! Interpolation
                !

                CALL setup_interpol(glist(id)%geo,outgeo)
                CALL setup_weights(order,outgeo,glist(id)%geo,ltmp)

             ELSE

                !
                ! Average
                !

                ALLOCATE(ltmp_resample(outgeo%nlon,outgeo%nlat))
                ltmp_resample = .TRUE.
                CALL setup_interpol(outgeo,glist(id)%geo)
                CALL setup_weights(order,glist(id)%geo,outgeo,ltmp_resample)
                DEALLOCATE(ltmp_resample)

             ENDIF

          ELSE

             !
             ! Normal interpolation
             !

             CALL setup_interpol(glist(id)%geo,outgeo)
             CALL setup_weights(order,outgeo,glist(id)%geo,ltmp)

          ENDIF

          IF ( lresample ) THEN
             CALL resample(glist(id)%geo,outgeo,                &
                  tmp,fld(:,:,id),ltmp)
          ELSE
             CALL interpolate(order,                            &
                  glist(id)%geo%nlon,glist(id)%geo%nlat,tmp,    &
                  outgeo%nlon,outgeo%nlat,fld(:,:,id))
          ENDIF

       ELSE

          ! Just make a simple copy
          fld(:,:,id) = tmp          

       ENDIF

    ENDDO

    SELECT CASE(nid)

    CASE(1)

       IF (lcheck_misval) THEN
          WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6_jprb )
             lmap(:,:,j) = .TRUE.
          ELSEWHERE
             lmap(:,:,j) = .FALSE.
          ENDWHERE
       ELSE
          lmap(:,:,:) = .TRUE.
       ENDIF

       luse(j)=(ANY(lmap(:,:,j)))

       SELECT CASE(TRIM(operator))

       !
       ! Apply selected operation on the fields
       !

       CASE('SUM','AVE','MIN','MAX')
          allfld(:,:,j) = fld(:,:,1)
       CASE('SQR')
          allfld(:,:,j) = fld(:,:,1)*fld(:,:,1)
       CASE DEFAULT

          WRITE(6,*)'Unknown operator for nid=1 ',TRIM(operator)
          CALL abort

       END SELECT

       !
       ! Apply rescaling
       !
       IF(rescaling) THEN
          allfld(:,:,j) = rescale_value*allfld(:,:,j)
       ENDIF


    CASE(2)

       IF (lcheck_misval) THEN
          WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6_jprb .AND.   &
                 ABS(fld(:,:,2)-missing_data)>1.e-6_jprb       ) 
             lmap(:,:,j) = .TRUE.
             lmapor(:,:) = .TRUE.
          ELSEWHERE(ABS(fld(:,:,1)-missing_data)>1.e-6_jprb .OR.  &
                    ABS(fld(:,:,2)-missing_data)>1.e-6_jprb       )
             lmap(:,:,j) = .FALSE.
             lmapor(:,:) = .TRUE.
          ELSEWHERE
             lmap(:,:,j) = .FALSE.
             lmapor(:,:) = .FALSE.
          ENDWHERE
          IF (ALL(lmap(:,:,j) .EQV. lmapor(:,:))) THEN
             lmapsame(j) = .TRUE.
          ELSE
             lmapsame(j) = .FALSE.
          ENDIF
       ELSE
          lmap(:,:,j) = .TRUE.
          lmapsame(j) = .TRUE.
       ENDIF

       luse(j)=(ANY(lmap(:,:,j)))

       SELECT CASE(TRIM(operator))

       !
       ! Apply selected operation on the two fields
       !

       CASE('STDV')
          IF (.NOT.ALLOCATED(allfld2)) ALLOCATE(allfld2(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
          allfld(:,:,j)  =  fld(:,:,1) - fld(:,:,2)
          allfld2(:,:,j) = (fld(:,:,1) - fld(:,:,2))**2
       CASE('RMSE','RMS','MS')
          allfld(:,:,j) = (fld(:,:,1) - fld(:,:,2))**2
       CASE('DIFF')
          allfld(:,:,j) = fld(:,:,1) - fld(:,:,2)
       CASE('SUM')
          allfld(:,:,j) = fld(:,:,1) + fld(:,:,2)
       CASE('PROD')
          allfld(:,:,j) = fld(:,:,1) * fld(:,:,2)
       CASE('AVE')
          allfld(:,:,j) = 0.5_jprb * (fld(:,:,1) + fld(:,:,2))
       CASE('SAL')
    
          ! Call the sal routines
    
          IF ( cdtg(1) == -1 ) THEN
   
             ! Copy time information from the first file
             ! Skip first record if it is ASIMOF
   
             IF ( glist(1)%key(1)%pid == 254 .AND.  &
                  glist(1)%key(1)%level == 65535 ) THEN
                  WRITE(cyear ,'(I4.4)')glist(1)%key(2)%date/10000
                  WRITE(cmonth,'(I2.2)')MOD(glist(1)%key(2)%date/100,100)
                  WRITE(cday  ,'(I2.2)')MOD(glist(1)%key(2)%date,100)
                  WRITE(caccu ,'(I2.2)')glist(1)%key(2)%endstep
             ELSE
                  WRITE(cyear ,'(I4.4)')glist(1)%key(1)%date/10000
                  WRITE(cmonth,'(I2.2)')MOD(glist(1)%key(1)%date/100,100)
                  WRITE(cday  ,'(I2.2)')MOD(glist(1)%key(1)%date,100)
                  WRITE(caccu ,'(I2.2)')glist(1)%key(1)%endstep
             ENDIF

             ! Overide forecast length by namelist choice.
             IF ( salff /= -1 ) WRITE(caccu ,'(I2.2)')salff
   
          ELSE
               WRITE(cyear ,'(I4.4)') cdtg(1) / 1000000
               WRITE(cmonth,'(I2.2)')  MOD (cdtg(1)/10000,100)
               WRITE(cday  ,'(I2.2)')  MOD (cdtg(1)/100  ,100)
               WRITE(caccu ,'(I2.2)')  ll(1)-ll(2)
          ENDIF
   

          outsize = outgeo%dlat
          IF ( outsize < 5._jprb ) outsize = outsize * 111._jprb
          outsize = outsize / 1000._jprb
   
          WRITE(6,*)'Call sal with:',cyear,cmonth,cday,caccu

          ! Make sure we compare the same domain
          WHERE(ABS(fld(:,:,2) - missing_data) < 1.e-6_jprb ) fld(:,:,1) = missing_data

          CALL sal_common(outgeo%nlon,outgeo%nlat,          &
                          salmaxobj,                        &
                          fld(:,:,1),fld(:,:,2),            &
                          cyear,cmonth,cday,caccu,          &
                          missing_data,outsize,             &
                          thres_scale,rvalue)

       CASE DEFAULT

          WRITE(6,*)'Unknown operator',TRIM(operator)
          CALL abort

       END SELECT

       !
       ! Apply rescaling
       !
       IF(rescaling) THEN
         allfld(:,:,j) = rescale_value*allfld(:,:,j)
         IF( TRIM(operator) == "STDV" ) THEN
           allfld2(:,:,j) = rescale_value*allfld2(:,:,j)
         ENDIF
       ENDIF

    CASE(3)

       IF (lcheck_misval) THEN
          WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6_jprb .AND.   &
                 ABS(fld(:,:,2)-missing_data)>1.e-6_jprb .AND.   &
                 ABS(fld(:,:,3)-missing_data)>1.e-6_jprb       ) 
             lmap(:,:,j) = .TRUE.
             lmapor(:,:) = .TRUE.
          ELSEWHERE(ABS(fld(:,:,1)-missing_data)>1.e-6_jprb .OR.  &
                    ABS(fld(:,:,2)-missing_data)>1.e-6_jprb .OR.  &
                    ABS(fld(:,:,3)-missing_data)>1.e-6_jprb       )
             lmap(:,:,j) = .FALSE.
             lmapor(:,:) = .TRUE.
          ELSEWHERE
             lmap(:,:,j) = .FALSE.
             lmapor(:,:) = .FALSE.
          ENDWHERE
          IF (ALL(lmap(:,:,j) .EQV. lmapor(:,:))) THEN
             lmapsame(j) = .TRUE.
       ELSE
             lmapsame(j) = .FALSE.
          ENDIF
       ELSE
          lmap(:,:,j) = .TRUE.
          lmapsame(j) = .TRUE.
       ENDIF

       luse(j)=(ANY(lmap(:,:,j)))

       SELECT CASE(TRIM(operator))

       !
       ! Apply selected operation on the three fields
       !

       CASE('DIFF')

          allfld(:,:,j) = fld(:,:,1) - fld(:,:,2) - fld(:,:,3)

       CASE('SAL')
    
          ! Call the sal routines
    
          IF ( cdtg(1) == -1 ) THEN
   
             ! Copy time information from the first file
             ! Skip first record if it is ASIMOF
   
             IF ( glist(1)%key(1)%pid == 254 .AND.  &
                  glist(1)%key(1)%level == 65535 ) THEN
                  WRITE(cyear ,'(I4.4)')glist(1)%key(2)%date/10000
                  WRITE(cmonth,'(I2.2)')MOD(glist(1)%key(2)%date/100,100)
                  WRITE(cday  ,'(I2.2)')MOD(glist(1)%key(2)%date,100)
                  WRITE(caccu ,'(I2.2)')glist(1)%key(2)%endstep
             ELSE
                  WRITE(cyear ,'(I4.4)')glist(1)%key(1)%date/10000
                  WRITE(cmonth,'(I2.2)')MOD(glist(1)%key(1)%date/100,100)
                  WRITE(cday  ,'(I2.2)')MOD(glist(1)%key(1)%date,100)
                  WRITE(caccu ,'(I2.2)')glist(1)%key(1)%endstep
             ENDIF

             ! Overide forecast length by namelist choice.
             IF ( salff /= -1 ) WRITE(caccu ,'(I2.2)')salff
   
          ELSE
               WRITE(cyear ,'(I4.4)') cdtg(1) / 1000000
               WRITE(cmonth,'(I2.2)')  MOD (cdtg(1)/10000,100)
               WRITE(cday  ,'(I2.2)')  MOD (cdtg(1)/100  ,100)
               WRITE(caccu ,'(I2.2)')  ll(1)-ll(2)
          ENDIF
   

          outsize = outgeo%dlat
          IF ( outsize < 5._jprb ) outsize = outsize * 111._jprb
          outsize = outsize / 1000._jprb
   
          WRITE(6,*)'Call sal with:',cyear,cmonth,cday,caccu

          fld(:,:,1) = fld(:,:,1) - fld(:,:,2)

          ! Make sure we compare the same domain
          WHERE(ABS(fld(:,:,3) - missing_data) < 1.e-6_jprb ) fld(:,:,1) = missing_data

          CALL sal_common(outgeo%nlon,outgeo%nlat,          &
                          salmaxobj,                        &
                          fld(:,:,1),fld(:,:,3),            &
                          cyear,cmonth,cday,caccu,          &
                          missing_data,outsize,             &
                          thres_scale,rvalue)

       CASE DEFAULT

          WRITE(6,*)'Unknown operator',TRIM(operator)
          CALL abort

       END SELECT


       IF(rescaling) THEN
         WRITE(6,*)'No rescaling option for nid=',nid
         CALL abort
       ENDIF


    CASE DEFAULT

       WRITE(6,*)'No option coded for nid=',nid
       CALL abort

    END SELECT

 ENDDO

 ! Accumulate
 
 IF ( cdtg(1) /= -1 .OR. cmbr /= -1 ) THEN

    SELECT CASE(TRIM(operator))

    CASE('MIN')
       IF ( nacc == 0 ) THEN
         accfld  = allfld
       ELSE
         accfld  = MIN(accfld,allfld)
       ENDIF
    CASE('MAX')
       IF ( nacc == 0 ) THEN
         accfld  = allfld
       ELSE
         accfld  = MAX(accfld,allfld)
       ENDIF

    CASE('STDV')

       IF (.NOT.ALLOCATED(accfld2)) THEN
          ALLOCATE(accfld2(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
          accfld2 = 0._jprb
       ENDIF

       accfld2 = accfld2 + allfld2

    CASE DEFAULT

       accfld  = accfld  + allfld

    END SELECT
    nacc = nacc   + 1
    WRITE(6,*)' Accumulated field ',nacc

    !
    ! Give some output on SCREEN in case of the DIFF operator
    !

    SELECT CASE(TRIM(operator))

       CASE('DIFF')

          IF ( lignore_shortname ) THEN 
            WRITE(6,'(A16,1X,A2,A10,A7,A20,A40,4A14,3A10)')&
            'FANAME','| ','PID','LEV','TYPE','DESC',&
            'BIAS','RMSE','MIN','MAX','NPTS','NPTSMISS','SAMEMISS'
          ELSE
            WRITE(6,'(A16,1X,A2,A10,A7,A20,A40,4A14,3A10)')&
            'FANAME','| ','SHORTNAME','LEV','TYPE','DESC',&
            'BIAS','RMSE','MIN','MAX','NPTS','NPTSMISS','SAMEMISS'
          ENDIF

          DO i=1,nreadkey
             npts     = outgeo%nlon*outgeo%nlat
             nptsmiss = npts - COUNT(lmap(:,:,i))
        
             IF (npts /= nptsmiss) THEN
                bias     = SUM(allfld(:,:,i),lmap(:,:,i)) /                     &
                           FLOAT(npts-nptsmiss)
                rms      = SQRT (SUM(allfld(:,:,i)*allfld(:,:,i),lmap(:,:,i)) / &
                           FLOAT(npts-nptsmiss))
        
                mindiff = MINVAL(allfld(:,:,i),lmap(:,:,i))
                maxdiff = MAXVAL(allfld(:,:,i),lmap(:,:,i))
             ELSE
                bias    = missing_data
                rms     = missing_data
                mindiff = missing_data
                maxdiff = missing_data
             ENDIF

             CALL grib_text(readkey(i),arg,unit)
             WRITE(6,'(A16,1X,A2,A10,I6.3,1X,A20,A40,4en14.3e3,2I10,L10)')&
             readkey(i)%faname,'| ',                   &
             readkey(i)%shortname,                     &
             readkey(i)%level,                         &
             readkey(i)%levtype,                       &
             TRIM(arg),bias,rms,mindiff,maxdiff,       &
             npts,nptsmiss,lmapsame(i)

          ENDDO

    END SELECT

 ENDIF

 ! Clear temporary arrays

 IF (ALLOCATED(tmp)) DEALLOCATE(tmp)
 IF (ALLOCATED(ltmp)) DEALLOCATE(ltmp)

 DO id=1,nid

    !
    ! Close GRIB/FA/lfi files
    !

    SELECT CASE(TRIM(iform(id)))
     CASE('GRIB')
       CALL grib_close_file(glist(id)%unit,iret)
#ifdef ALADIN
     CASE('FA')
       CALL fairme(iret,glist(id)%unit,'KEEP')
#endif
    END SELECT

 ENDDO

 IF ( cdtg(1) /=-1 .OR. cmbr /= -1 ) THEN

    IF ( cmbr /= -1 .AND. &
         cmbr /= embr ) THEN
      cmbr = cmbr + 1 
     CYCLE TIME_LOOP
    ENDIF

    DO id=1,nid

      ll(id) = ll(id) + llinc
      IF ( ll(id) > ell(id) ) THEN
       ll(id) = sll(id)
       tdate = cdtg(id)/10000
       ttime = MOD(cdtg(id),10000)*100
       CALL adddtg(tdate,ttime,60*fcint,ndate,ntime)
       cdtg(id) = ndate*10000_jpib + ntime/100_jpib
       IF ( cdtg(id) > edtg(id) ) EXIT TIME_LOOP
      ENDIF

    ENDDO
    
 ELSE
    EXIT TIME_LOOP
 ENDIF

 ENDDO TIME_LOOP

 IF ( outkey%date == -1 .AND. found_any_file ) THEN
    ! Copy time information from the first file
    ! Skip first record if it is ASIMOF
    IF ( glist(1)%key(1)%pid == 254 .AND.  &
         glist(1)%key(1)%level == 65535 ) THEN
       outkey=glist(1)%key(2)
    ELSE
       outkey=glist(1)%key(1)
    ENDIF
 ENDIF
 outkey%nacc = nacc
 outkey%miss = nmiss


 IF ( TRIM(operator) /= 'SAL' .AND. found_any_file ) THEN

    IF ( cdtg(1) /= -1 .OR. cmbr /= -1 ) THEN

       SELECT CASE(TRIM(operator))

       CASE('STDV')
   
          accfld = SQRT(  accfld2 / FLOAT(nacc) -       &
                        ( accfld  / FLOAT(nacc) ) **2 )
   
       CASE('RMSE','RMS')
   
          accfld = SQRT(  accfld  / FLOAT(nacc) )
   
       CASE('DIFF','AVE')
        
          accfld = accfld / FLOAT(nacc)
   
          ! Calculate derived quantities
          IF ( npppkey /= 0 ) THEN
             nreadkey = nreadkey + npppkey
             CALL postprocess(nreadkey,npppkey,do_plev,allfld,1)

             ! lmap and related fields are not set for PP fields, and cannot be derived here as it is unknown which fields are used to calculate the PP fields
             ! so ignore missing values for these fields
             DO i=nreadkey-npppkey+1,nreadkey
                lmap(:,:,i) = .TRUE.
                lmapsame(i) = .TRUE.
                luse(i)     = .TRUE.
             ENDDO
             IF (.NOT. ALL(lmap)) THEN
                WRITE(6,*)'WARNING: missing values are ignored for the postprocessed fields'
             ENDIF
          ENDIF

       END SELECT 
   
       WRITE(6,*)'Number of accumulated fields:',nacc
       IF ( nmiss /= 0 ) WRITE(6,*)'Number of missing fields:',nmiss

       DO i=1,nreadkey
          WHERE( .NOT. lmap(:,:,i) ) accfld(:,:,i) = missing_data
       ENDDO
        
       SELECT CASE(TRIM(output_format))

         CASE('GRIB','GRIB1')

           CALL output_2_grib1(outkey,nreadkey,outfile,accfld)

         CASE('GRIB2')

           CALL output_2_grib2(outkey,nreadkey,outfile,accfld)

#ifdef ALADIN
         CASE('FA')

           CALL output_2_fa(outkey,nreadkey,outfile,lbiper,accfld, &
                            outgeo%nlon,outgeo%nlat, glist(1)%unit)
#endif

#ifdef USE_NETCDF
         CASE('NETCDF')

           CALL output_2_netcdf(1,outkey,nreadkey,outfile,accfld)
#endif

         CASE('SCREEN')

          SELECT CASE(TRIM(operator))

          CASE('DIFF')

           IF ( lignore_shortname ) THEN 
            WRITE(6,'(A16,1X,A2,A10,A7,A20,A40,4A14,3A10)')&
            'FANAME','| ','PID','LEV','TYPE','DESC',&
            'BIAS','RMSE','MIN','MAX','NPTS','NPTSMISS','SAMEMISS'
           ELSE
            WRITE(6,'(A16,1X,A2,A10,A7,A20,A40,4A14,3A10)')&
            'FANAME','| ','SHORTNAME','LEV','TYPE','DESC',&
            'BIAS','RMSE','MIN','MAX','NPTS','NPTSMISS','SAMEMISS'
           ENDIF

          lsame          = .TRUE.
          lprint_summary = .TRUE.
          DO i=1,nreadkey

            IF ( luse(i) ) THEN
             npts     = outgeo%nlon*outgeo%nlat
             nptsmiss = npts - COUNT(lmap(:,:,i))
        
             bias = SUM(accfld(:,:,i),lmap(:,:,i)) /                     &
                    FLOAT(npts-nptsmiss)
             rms  = SQRT (SUM(accfld(:,:,i)*accfld(:,:,i),lmap(:,:,i)) / &
                    FLOAT(npts-nptsmiss))

             mindiff = MINVAL(accfld(:,:,i),lmap(:,:,i))
             maxdiff = MAXVAL(accfld(:,:,i),lmap(:,:,i))
             lprint_summary = ( .NOT. ( demand_equal .AND. &
                                ( ABS(mindiff)< zeps .AND. &
                                  ABS(maxdiff)< zeps ) ) )

             indsfx = INDEX(readkey(i)%faname,'SFX')
             indmin = INDEX(readkey(i)%faname,'MIN')
             indmax = INDEX(readkey(i)%faname,'MAX')

             IF (.NOT.((indsfx > 0 .AND. indmax > 0) .OR. &
                       (indsfx > 0 .AND. indmin > 0))) THEN
               lsame = ( lsame .AND. lmapsame(i) .AND. &
                         ( ABS(mindiff)< zeps .AND. ABS(maxdiff)< zeps ) )
             ENDIF

            ELSE

               bias    = missing_data
               rms     = missing_data
               mindiff = missing_data
               maxdiff = missing_data
               npts    = -1
               nptsmiss= -1

            ENDIF

            IF ( lprint_summary ) THEN
             CALL grib_text(readkey(i),arg,unit)
             IF ( readkey(i)%gv == 1 .AND.  &
                  readkey(i)%t2v == 0 .AND. &
                  readkey(i)%faname /= '#' ) THEN
              WRITE(6,'(A16,1X,A2,77X,4en14.3e3,2I10,L10)')    &
              readkey(i)%faname,'| ',bias,rms,mindiff,maxdiff, &
              npts,nptsmiss,lmapsame(i)
             ELSE
              IF ( lignore_shortname ) THEN 
               WRITE(6,'(A16,1X,A2,I10,I6.3,1X,A20,A40,4en14.3e3,2I10,L10)')&
               readkey(i)%faname,'| ',                   &
               readkey(i)%pid,                           &
               readkey(i)%level,                         &
               readkey(i)%levtype,                       &
               TRIM(arg),bias,rms,mindiff,maxdiff,       &
               npts,nptsmiss,lmapsame(i)
              ELSE
               WRITE(6,'(A16,1X,A2,A10,I6.3,1X,A20,A40,4en14.3e3,2I10,L10)')&
               readkey(i)%faname,'| ',                   &
               readkey(i)%shortname,                     &
               readkey(i)%level,                         &
               readkey(i)%levtype,                       &
               TRIM(arg),bias,rms,mindiff,maxdiff,       &
               npts,nptsmiss,lmapsame(i)
              ENDIF
             ENDIF
            ENDIF

          ENDDO

          IF ( demand_equal .AND. .NOT. lsame ) THEN
             WRITE(6,*)'Files are not equal'
             IF (.NOT. ALL(lmapsame)) THEN
                WRITE(6,*)'For some fields at least the location of points with missing values differs'
             ENDIF
             CALL flush(6)
             CALL abort
          ENDIF

          CASE DEFAULT
  
             WRITE(6,*)'NO SCREEN output defined for operator ',TRIM(operator)
             CALL abort
  
          END SELECT
         CASE DEFAULT

             WRITE(6,*)'Cannot handle this output format',TRIM(output_format)
             CALL abort

       END SELECT

    ELSE
       ! Calculate derived quantities
       IF ( npppkey /= 0 ) THEN
          nreadkey = nreadkey + npppkey
          CALL postprocess(nreadkey,npppkey,do_plev,allfld,1)

          ! lmap and related fields are not set for PP fields, and cannot be derived here as it is unknown which fields are used to calculate the PP fields
          ! so ignore missing values for these fields
          DO i=nreadkey-npppkey+1,nreadkey
             lmap(:,:,i) = .TRUE.
             lmapsame(i) = .TRUE.
             luse(i)     = .TRUE.
          ENDDO
          IF (.NOT. ALL(lmap)) THEN
             WRITE(6,*)'WARNING: missing values are ignored for the postprocessed fields'
          ENDIF
       ENDIF

       ! Mask missing data
       IF ( ANY(lmap) ) THEN
          DO i=1,nreadkey
             WHERE( .NOT. lmap(:,:,i) ) allfld(:,:,i) = missing_data
          ENDDO
       ENDIF

       SELECT CASE(TRIM(output_format))
 
       CASE('GRIB','GRIB1')

          ahalf(1:glist(1)%geo%nlev+1) = glist(1)%ahalf
          bhalf(1:glist(1)%geo%nlev+1) = glist(1)%bhalf

          CALL output_2_grib1(outkey,nreadkey,outfile,allfld)

       CASE('GRIB2')

          ahalf(1:glist(1)%geo%nlev+1) = glist(1)%ahalf
          bhalf(1:glist(1)%geo%nlev+1) = glist(1)%bhalf

          CALL output_2_grib2(outkey,nreadkey,outfile,allfld)

#ifdef ALADIN
       CASE('FA')

          CALL output_2_fa(outkey,nreadkey,outfile,lbiper,allfld, &
                           outgeo%nlon,outgeo%nlat, glist(1)%unit)
#endif

#ifdef USE_NETCDF
       CASE('NETCDF')

          ahalf(1:glist(1)%geo%nlev+1) = glist(1)%ahalf
          bhalf(1:glist(1)%geo%nlev+1) = glist(1)%bhalf

          CALL output_2_netcdf(1,outkey,nreadkey,outfile,allfld)
#endif
       CASE('SCREEN')

          SELECT CASE(TRIM(operator))

          CASE('DIFF')

           IF ( lignore_shortname ) THEN 
            WRITE(6,'(A16,1X,A2,A10,A7,A20,A40,4A14,3A10)')&
            'FANAME','| ','PID','LEV','TYPE','DESC',&
            'BIAS','RMSE','MIN','MAX','NPTS','NPTSMISS','SAMEMISS'
           ELSE
            WRITE(6,'(A16,1X,A2,A10,A7,A20,A40,4A14,3A10)')&
            'FANAME','| ','SHORTNAME','LEV','TYPE','DESC',&
            'BIAS','RMSE','MIN','MAX','NPTS','NPTSMISS','SAMEMISS'
           ENDIF

          lsame          = .TRUE.
          lprint_summary = .TRUE.
          DO i=1,nreadkey

            IF ( luse(i) ) THEN
             npts     = outgeo%nlon*outgeo%nlat
             nptsmiss = npts - COUNT(lmap(:,:,i))
        
             bias = SUM(allfld(:,:,i),lmap(:,:,i)) /                     &
                    FLOAT(npts-nptsmiss)
             rms  = SQRT (SUM(allfld(:,:,i)*allfld(:,:,i),lmap(:,:,i)) / &
                    FLOAT(npts-nptsmiss))

             mindiff = MINVAL(allfld(:,:,i),lmap(:,:,i))
             maxdiff = MAXVAL(allfld(:,:,i),lmap(:,:,i))
             lprint_summary = ( .NOT. ( demand_equal .AND. &
                                ( ABS(mindiff)< zeps .AND. &
                                  ABS(maxdiff)< zeps ) ) )

             indsfx = INDEX(readkey(i)%faname,'SFX')
             indmin = INDEX(readkey(i)%faname,'MIN')
             indmax = INDEX(readkey(i)%faname,'MAX')

             IF (.NOT.((indsfx > 0 .AND. indmax > 0) .OR. &
                       (indsfx > 0 .AND. indmin > 0))) THEN
               lsame = ( lsame .AND. lmapsame(i) .AND. &
                         ( ABS(mindiff)< zeps .AND. ABS(maxdiff)< zeps ) )
             ENDIF

            ELSE

               bias    = missing_data
               rms     = missing_data
               mindiff = missing_data
               maxdiff = missing_data
               npts    = -1
               nptsmiss= -1

            ENDIF

            IF ( lprint_summary ) THEN
             CALL grib_text(readkey(i),arg,unit)
             IF ( readkey(i)%gv == 1 .AND.  &
                  readkey(i)%t2v == 0 .AND. &
                  readkey(i)%faname /= '#' ) THEN
              WRITE(6,'(A16,1X,A2,77X,4en14.3e3,2I10,L10)')    &
              readkey(i)%faname,'| ',bias,rms,mindiff,maxdiff,  &
              npts,nptsmiss,lmapsame(i)
             ELSE
              IF ( lignore_shortname ) THEN 
               WRITE(6,'(A16,1X,A2,I10,I6.3,1X,A20,A40,4en14.3e3,2I10,L10)')&
               readkey(i)%faname,'| ',                   &
               readkey(i)%pid,                           &
               readkey(i)%level,                         &
               readkey(i)%levtype,                       &
               TRIM(arg),bias,rms,mindiff,maxdiff,       &
               npts,nptsmiss,lmapsame(i)
              ELSE
               WRITE(6,'(A16,1X,A2,A10,I6.3,1X,A20,A40,4en14.3e3,2I10,L10)')&
               readkey(i)%faname,'| ',                   &
               readkey(i)%shortname,                     &
               readkey(i)%level,                         &
               readkey(i)%levtype,                       &
               TRIM(arg),bias,rms,mindiff,maxdiff,       &
                npts,nptsmiss,lmapsame(i)
              ENDIF
             ENDIF
            ENDIF

          ENDDO

          IF ( demand_equal .AND. .NOT. lsame ) THEN
             WRITE(6,*)'Files are not equal'
             IF (.NOT. ALL(lmapsame)) THEN
                WRITE(6,*)'For some fields at least the location of points with missing values differs'
             ENDIF
             CALL flush(6)
             CALL abort
          ENDIF

          CASE DEFAULT
  
             WRITE(6,*)'NO SCREEN output defined for operator ',TRIM(operator)
             CALL flush(6)
             CALL abort
  
          END SELECT
       CASE DEFAULT

             WRITE(6,*)'Cannot handle this output format ','#',TRIM(output_format),'#'
             CALL flush(6)
             CALL abort

       END SELECT

    ENDIF

 ENDIF

 !
 ! No input files found
 !

 IF ( .NOT. found_any_file ) WRITE(6,*)'No input files found!'
 

 !
 ! Clear the rest of the fields
 !

 IF (ALLOCATED(luse    )) DEALLOCATE(luse)
 IF (ALLOCATED(lmap    )) DEALLOCATE(lmap)
 IF (ALLOCATED(lmapor  )) DEALLOCATE(lmapor)
 IF (ALLOCATED(lmapsame)) DEALLOCATE(lmapsame)
 IF (ALLOCATED(fld     )) DEALLOCATE(fld)
 IF (ALLOCATED(allfld  )) DEALLOCATE(allfld)
 IF (ALLOCATED(accfld  )) DEALLOCATE(accfld)
 IF (ALLOCATED(accfld2 )) DEALLOCATE(accfld2)
 IF (ALLOCATED(allfld2 )) DEALLOCATE(allfld2)

 CALL clear_grib_api_head(glist(1))
 CALL clear_grib_api_head(glist(2))
 CALL clear_grib_api_head(glist(3))
 CALL clear_interpol
#ifdef ALADIN
 CALL clear_cadre
 CALL clear_spectral
#endif

CONTAINS

SUBROUTINE xtool_help

 IMPLICIT NONE

 CHARACTER(LEN=28) :: oformats

       oformats = 'GRIB'
#ifdef ALADIN
       oformats = TRIM(oformats) // '/FA'
#endif
#ifdef USE_NETCDF
       oformats = TRIM(oformats) // '/NETCDF'
#endif
       oformats = TRIM(oformats) // '/SCREEN'

       WRITE(6,*)
       WRITE(6,*)'                         xtool                                 '
       WRITE(6,*)
       WRITE(6,*)'Simple usage:                                                  '
       WRITE(6,*)' xtool -f1 FILE1 [ -fN FILEN ] -op OPERATOR [ -o OFILE ]       '
       WRITE(6,*)' i.e. apply OPERATOR on FILEN and output to OFILE              '
       WRITE(6,*)' operator is one of SUM/DIFF/AVE/STDV/RMS/MSE                  '
       WRITE(6,*)' 1 file : SUM/AVE/SQR                                          '
       WRITE(6,*)' 2 files: SUM/AVE/PROD/DIFF/RMSE/STDV/SAL                      '
       WRITE(6,*)' 3 files: DIFF/SAL                                             '
       WRITE(6,*)
       WRITE(6,*)'Accumulated usage:                                             '
       WRITE(6,*)' xtool -sdtg1 YYYYMMDDHH -edtg1 YYYYMMDDHH -ll1 LLL -ll2 LLL \ '
       WRITE(6,*)'       -p1 PATH1 -p2 PATH2 -fcint HH -op OPERATOR              '
       WRITE(6,*)' i.e. accumulate OPERATOR on FILE1 and FILE2 during the period '
       WRITE(6,*)' sdtg1 to edtg1 with step of fcint.                            '
       WRITE(6,*)' sdtg2/edtg2=sdtg1/edtg2 - (LL1-LL2) unless given              '
       WRITE(6,*)
       WRITE(6,*)'Time information in the path should be given as                '
       WRITE(6,*)' -p1 /data/test/fc@YYYY@@MM@@DD@@HH@+@LLL@ or something like   '
       WRITE(6,*)' -p2 /data/@YYYY@/@MM@/@DD@/@HH@/fc@YYYY@@MM@@DD@_@HH@+@LLL@   '
       WRITE(6,*)
       WRITE(6,*)'Different parameters can be compared by using the xkey         '
       WRITE(6,*)'variable in the namelist                                       '
       WRITE(6,*)
       WRITE(6,*)'Flag summary :                                                 '
       WRITE(6,*)' -h                : Print this help                           '
       WRITE(6,*)' -fN FILE          : Single file name                          '
       WRITE(6,*)' -pN PATH          : Path name                                 '
       WRITE(6,*)' -sdtgN YYYYMMDDHH[:mm] : Start date/time                      ' 
       WRITE(6,*)' -edtgN YYYYMMDDHH[:mm] : End date/time                        ' 
       WRITE(6,*)' -llN LLL[:mm]     : Forecast length to use                    '
       WRITE(6,*)' -fcint HH[:mm]    : Forecast cycle interval in hours          '
#ifdef ALADIN
       WRITE(6,*)' -iN               : format of the input file GRIB/FA/LFI      '
#endif
       WRITE(6,*)' -s                : Run silent                                '
       WRITE(6,*)' -of               : Output format ' // oformats
       WRITE(6,*)' -g                : Prints ksec/cadre/lfi info                '
       WRITE(6,*)' -p                : Use FA file without extension zone        '
#ifdef ALADIN
       WRITE(6,*)' -f                : Global FA switch                          '
       WRITE(6,*)' -l                : Global LFI switch                         '
#endif
       WRITE(6,*)' -a FILE           : Accumulation file to be read              '
       WRITE(6,*)' -n namelist       : Use namelist to set additional options    '
       WRITE(6,*)' -igd              : Set lignore_duplicates=T                  '
       WRITE(6,*)' -igs              : Set lignore_shortname=T                   '
       WRITE(6,*)' -r VALUE          : Rescale the output with a constant VALUE  '
       WRITE(6,*)' -de               : Abort if the difference between two files '
       WRITE(6,*)'                     is not within the tolerance level for all '
       WRITE(6,*)'                     fields.                                   '
       WRITE(6,*)' -to               : Tolerance level ( in order of magnitude ) '
       WRITE(6,*)'                     fore the equality comparision             '
       WRITE(6,*)

       STOP

END SUBROUTINE xtool_help

INTEGER (KIND=jpib) FUNCTION arg2dtg(arg)

 IMPLICIT NONE
 CHARACTER(LEN=*) :: arg
 INTEGER(KIND=jpib) :: p1,p2

 READ(arg(1:10),'(I10)')p1
 IF (INDEX(arg,':') > 0 ) THEN
   READ(arg(12:13),'(I2)')p2
 ELSE
  p2 = 0
 ENDIF
 arg2dtg = p1*100_jpib+p2

END FUNCTION arg2dtg

!-----------------------------------

INTEGER (KIND=jpim) FUNCTION hhmm2mm(arg)

 IMPLICIT NONE
 CHARACTER(LEN=*) :: arg
 INTEGER(KIND=jpim) :: i,j
 INTEGER(KIND=jpim) :: p1,p2

 i=INDEX(arg,':')
 j=LEN(arg)
 p1 = 0
 p2 = 0
 IF (i > 0 ) THEN
   IF ( i>1) &
   READ(arg(1:i-1),*)p1
   IF (i<j) &
   READ(arg(i+1:) ,*)p2
   hhmm2mm = p1*60+p2
 ELSE
  READ(arg(1:3),'(I3)')p1
   hhmm2mm = p1*60
 ENDIF

END FUNCTION hhmm2mm

END PROGRAM xtool
