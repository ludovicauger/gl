PROGRAM xtool

 ! 
 ! Tool for GRIB file modification
 !
 ! Read two grib files and perform operator on the fields
 ! 
 ! Output is a new gribfield with the same grib information as 
 ! the first field
 !
 ! Fields may be interpolated
 !
 ! Ulf Andrae, SMHI, 2008
 !

 USE namelist_control
 USE griblist
 USE interpol

 IMPLICIT NONE

 ! Parameters
 INTEGER, PARAMETER :: nunit = 9   ! Namelist unit

 ! External
 INTEGER :: iargc

 ! Local
 INTEGER :: numarg,i,j,id,     &
            nreadkey,npppkey,  &
            iret,icheck(2),    &
            sdtg(2),           &
            edtg(2),           &
            cdtg(2),           &
            fcint,ll(2),       &
            tdate,ttime,       &
            ndate,ntime,       &
            nacc

 REAL    :: insize,outsize

 TYPE(gribhead) :: fhead(2)
 TYPE(gribkey)  :: key

 REAL, ALLOCATABLE ::     tmp(:,:),       &
                          fld(:,:,:),     &
                       allfld(:,:,:),     &
                      allfld2(:,:,:),     &
                       accfld(:,:,:),     &
                      accfld2(:,:,:)

 CHARACTER(LEN=150) :: arg,outfile='test.grb',  &
                       path(2)
 
 LOGICAL :: do_interpol(2) = .FALSE.,    &
            print_first,same_geo

 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 !------------------------------------------------------------

 !
 ! Init
 !

 CALL init_naminterp

 icheck = 0
 print_first = .TRUE.
 sdtg  = -1 
 edtg  = -1 
 fcint = 06
 ll(1) = 06
 ll(2) = 00
 path        = '#'
 fhead% file = '#'

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 lmakemean  = .FALSE.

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

    CASE('-sdtg')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:10),'(I10)')sdtg(1)
       sdtg(2) = sdtg(1)
    CASE('-sdtg1')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:10),'(I10)')sdtg(1)
    CASE('-sdtg2')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:10),'(I10)')sdtg(2)

    CASE('-edtg')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:10),'(I10)')edtg(1)
       edtg(2) = edtg(1)
    CASE('-edtg1')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:10),'(I10)')edtg(1)
    CASE('-edtg2')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:10),'(I10)')edtg(2)

    CASE('-ll')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')ll(1)
       ll(2) = ll(1)
    CASE('-ll1')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')ll(1)
    CASE('-ll2')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')ll(2)

    CASE('-fcint')
       i = i+1
       CALL getarg(i,arg)
       READ(arg(1:3),'(I3)')fcint

    CASE('-p1')
       i = i+1
       CALL getarg(i,path(1))
    CASE('-p2')
       i = i+1
       CALL getarg(i,path(2))

    CASE('-f1')
       i = i+1
       CALL getarg(i,fhead(1)%file)
       icheck(1) = 1
    CASE('-f2')
       i = i+1
       CALL getarg(i,fhead(2)%file)
       icheck(2) = 1

    CASE('-op')
       i = i+1
       CALL getarg(i,operator)

    CASE('-o')
       i = i+1
       CALL getarg(i,outfile)

    CASE('-s')
       printlev = 0

    CASE('-g')
       lgribinfo  = .TRUE.

    CASE('-n')

       i = i+1
       CALL getarg(i,arg)
       OPEN(nunit,FILE=TRIM(arg),STATUS='OLD')
       READ(nunit,naminterp,IOSTAT=iret)
       IF (iret /= 0 ) THEN
          WRITE(6,*)'Could not open or read nameinterp ',TRIM(arg)
          WRITE(6,naminterp)
          CALL abort
       ENDIF

       IF ( printlev > 0 ) THEN
          WRITE(6,*)
          WRITE(6,*)'Using namelist :',TRIM(arg)
          WRITE(6,*)
       ENDIF

    CASE DEFAULT

       i = i+1
       WRITE(6,*)'Unknown handle',TRIM(arg)

    END SELECT

    i = i + 1

 ENDDO ARG_LOOP

 IF ( sdtg(1) == -1 ) THEN
   IF ( TRIM(fhead(1)%file) == '#' .OR. TRIM(fhead(2)%file) == '#' )  THEN
      WRITE(6,*)'Please give filename as: -f1 NAME1 -f2 NAME2'
      CALL abort
   ENDIF
 ELSE
   IF ( TRIM(path(1)) == '#' .OR. TRIM(path(2)) == '#' ) THEN
      WRITE(6,*)'Please give filepath as: -p1 PATH1 -p2 p2'
      CALL abort
   ENDIF
 ENDIF

 ! Print summary

 IF ( sdtg(1) /= -1 ) THEN
    WRITE(6,*)'Period first  file',sdtg(1),edtg(1),ll(1)
    WRITE(6,*)'Period second file',sdtg(2),edtg(2),ll(2)
    WRITE(6,*)'Forecast interval is ',fcint
    WRITE(6,*)'Path first  file:',TRIM(path(1))
    WRITE(6,*)'Path second file:',TRIM(path(2))
 ENDIF
 WRITE(6,*)'Operator is ',TRIM(operator)

 ! Set current dtg
 cdtg = sdtg

 TIME_LOOP : DO

  DO id = 1,2

    ! If this is a time loop we have to construct the filename from path
    IF ( cdtg(id) /=-1 ) THEN
       CALL check_path(cdtg(id),ll(id),path(id),fhead(id)%file)
    ENDIF
    CALL gropen(fhead(id)%unit,fhead(id)%file)

    fhead(id)%nkey = glist%nkey
    IF (.NOT. ASSOCIATED(fhead(id)%key)) ALLOCATE(fhead(id)%key(fhead(id)%nkey))
   
    DO j=1,glist%nkey
       fhead(id)%key(j) = glist%key(j)
    ENDDO

    fhead(id)%geo = glist%geo


 ENDDO

 IF ( print_first ) CALL setup_readkey(nreadkey,npppkey)
 ! Open and fill table of content for both files

 IF ( print_first ) THEN
    WRITE(6,*)'Field ',1
    CALL print_geo(fhead(1)%geo)
    WRITE(6,*)'Field ',2
    CALL print_geo(fhead(2)%geo)
    WRITE(6,*)
 ENDIF

 ! Setup geometry

 if ( outgeo%projection == -1 ) THEN
    outgeo = fhead(1)%geo
 endif

 do_interpol(1) = ( .NOT. same_geo(outgeo,fhead(1)%geo))
 do_interpol(2) = ( .NOT. same_geo(outgeo,fhead(2)%geo))

 IF ( ANY(do_interpol) .AND. print_first ) THEN
    WRITE(6,*)'Fields will be interpolated to:'
    CALL print_geo(outgeo)
    WRITE(6,*)'Interpolation order :',order
 ENDIF

 IF ( print_first ) print_first = .FALSE.

 IF (.NOT.ALLOCATED(fld)   ) ALLOCATE(   fld(outgeo%nlon,outgeo%nlat,2))
 IF (.NOT.ALLOCATED(allfld)) ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))

 IF (.NOT.ALLOCATED(accfld) .AND. cdtg(1) /= -1 ) THEN
     ALLOCATE(accfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
     accfld = 0.
     nacc   = 0
 ENDIF

 DO j=1,nreadkey

    key=readkey(j)

    DO id = 1,2

       IF ( ALLOCATED(tmp) ) DEALLOCATE(tmp)
       ALLOCATE(tmp(fhead(id)%geo%nlon,fhead(id)%geo%nlat))

       CALL soft_check_key(key,fhead(id)%key,fhead(id)%nkey)
       key=fhead(id)%key(key%pos)
       CALL mgread(fhead(id)%unit,      &
                   fhead(id)%geo%nlon,  &
                   fhead(id)%geo%nlat,  &
                   key,tmp)
   
       IF ( do_interpol(id)) THEN

          CALL clear_interpol
          demand_inside = .FALSE.

          IF ( ALLOCATED(ltmp) ) DEALLOCATE(ltmp)
          ALLOCATE(ltmp(fhead(id)%geo%nlon,fhead(id)%geo%nlat))
          ltmp = .TRUE.

          IF ( lresample ) THEN

             ! Make resolution comparison in meters
             insize  =  fhead(id)%geo%dlat
             outsize =         outgeo%dlat

             IF ( insize  < 5. ) insize  = insize * 110000.
             IF ( outsize < 5. ) outsize = outsize * 110000.

             IF ( insize > outsize ) THEN

                !
                ! Interpolation
                !

                CALL setup_interpol(fhead(id)%geo,outgeo)
                CALL setup_weights(order,outgeo,fhead(id)%geo,ltmp)

             ELSE

                !
                ! Average
                !

                CALL setup_interpol(outgeo,fhead(id)%geo)
                CALL setup_weights(order,fhead(id)%geo,outgeo,ltmp)

             ENDIF

          ELSE

             !
             ! Normal interpolation
             !

             CALL setup_interpol(fhead(id)%geo,outgeo)
             CALL setup_weights(order,outgeo,fhead(id)%geo,ltmp)

          ENDIF

          CALL interpolate(order,                            &
               fhead(id)%geo%nlon,fhead(id)%geo%nlat,tmp,    &
               outgeo%nlon,outgeo%nlat,fld(:,:,id))

       ELSE

          ! Just make a simple copy
          fld(:,:,id) = tmp          

       ENDIF

    ENDDO

    allfld(:,:,j) = missing_data

    SELECT CASE(TRIM(operator))

    !
    ! Apply selected operation on the two fields
    !
   
    CASE('STDV')
       IF (.NOT.ALLOCATED(allfld2)) ALLOCATE(allfld2(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
       WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6 .AND.   &
              ABS(fld(:,:,2)-missing_data)>1.e-6       ) &
       allfld(:,:,j)  = fld(:,:,1) - fld(:,:,2)
       allfld2(:,:,j) = (fld(:,:,1) - fld(:,:,2))**2
    CASE('RMSE','RMS')
       WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6 .AND.   &
              ABS(fld(:,:,2)-missing_data)>1.e-6       ) &
       allfld(:,:,j) = (fld(:,:,1) - fld(:,:,2))**2
    CASE('DIFF')
       WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6 .AND.   &
              ABS(fld(:,:,2)-missing_data)>1.e-6       ) &
       allfld(:,:,j) = fld(:,:,1) - fld(:,:,2)
    CASE('SUM')
       WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6 .AND.   &
              ABS(fld(:,:,2)-missing_data)>1.e-6       ) &
       allfld(:,:,j) = fld(:,:,1) + fld(:,:,2)
    CASE('AVE')
       WHERE( ABS(fld(:,:,1)-missing_data)>1.e-6 .AND.   &
              ABS(fld(:,:,2)-missing_data)>1.e-6       ) &
       allfld(:,:,j) = 0.5 * (fld(:,:,1) + fld(:,:,2))
    CASE('SAL')

    CASE DEFAULT
       WRITE(6,*)'Unknown operator',TRIM(operator)
       CALL abort
    END SELECT

 ENDDO

 ! Accumulate
 
 IF ( cdtg(1) /= -1 ) THEN

    SELECT CASE(TRIM(operator))

    CASE('STDV')

       IF (.NOT.ALLOCATED(accfld2)) THEN
          ALLOCATE(accfld2(outgeo%nlon,outgeo%nlat,nreadkey+npppkey))
          accfld2 = 0.
       ENDIF
       accfld2 = accfld2 + allfld2

    CASE DEFAULT

       accfld  = accfld  + allfld

    END SELECT
    nacc   = nacc   + 1

 ENDIF

 ! Clear temporary arrays

 IF (ALLOCATED(tmp)) DEALLOCATE(tmp)
 IF (ALLOCATED(ltmp)) DEALLOCATE(ltmp)

 DO id=1,2
    CALL pbclose(fhead(id)%unit,iret)
 ENDDO

 IF ( cdtg(1) /=-1 ) THEN

    DO id=1,2

       tdate = cdtg(id)/100
       ttime = MOD(cdtg(id),100)*10000
       CALL adddtg(tdate,ttime,3600*fcint,ndate,ntime)
       cdtg(id) = ndate*100 + ntime/10000
   
       IF ( cdtg(id) > edtg(id) ) EXIT TIME_LOOP

    ENDDO
    
 ELSE
    EXIT TIME_LOOP
 ENDIF

 ENDDO TIME_LOOP

 ! Copy time information from the first file
 ! Skip first record if it is ASIMOF
 IF ( fhead(1)%key(1)%ppp == 254 .AND.  &
      fhead(1)%key(1)%lll == 65535 ) THEN
    key=fhead(1)%key(2)
 ELSE
    key=fhead(1)%key(1)
 ENDIF

 IF ( cdtg(1) /= -1 ) THEN

    SELECT CASE(TRIM(operator))

    CASE('STDV')

      accfld = SQRT(  accfld2 / FLOAT(nacc) -       &
                    ( accfld  / FLOAT(nacc) ) **2 )

    CASE('RMSE','RMS')

      accfld = SQRT(  accfld  / FLOAT(nacc) )

    CASE('DIFF','SUM','AVE')
     
      accfld = accfld / FLOAT(nacc)

    END SELECT 

    WRITE(6,*)'Number of accumulated fields:',nacc
     
    CALL output_2_grib(key,nreadkey,outfile,accfld)

 ELSE

    CALL output_2_grib(key,nreadkey,outfile,allfld)

 ENDIF

 ! Clear the rest of the fields

 DEALLOCATE(fld,allfld)
 IF (ALLOCATED(accfld )) DEALLOCATE(accfld)
 IF (ALLOCATED(accfld2)) DEALLOCATE(accfld2)
 IF (ALLOCATED(allfld2)) DEALLOCATE(allfld2)

END PROGRAM xtool
