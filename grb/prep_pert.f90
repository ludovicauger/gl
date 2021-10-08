SUBROUTINE prep_pert(gid,pid)
 
 !
 ! Read two files and calculate the scaled difference
 !
 ! Ulf Andrae, 2014, SMHI
 ! Ole Vignes, 2015, MET Norway
 !             : accept different input grids for perturbation files

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,levels
 USE grib_api_list,    ONLY : glist,                   &
                              clear_grib_api_head,     &
                              soft_check_key, &
                              init_grib_api_key,print_grib_api_key
 USE namelist_control, ONLY : maxkey,readkey,mlevkey,slafk, &
                              pert_smooth,printlev,lpert,   &
                              ldemand_all_levels
 USE interpol,         ONLY : setup_interpol,setup_weights,interpolate, &
                              clear_interpol,demand_inside
 USE rotations,        ONLY : rotate_winds,clear_rotation
 USE grib_api, ONLY : grib_close_file,grib_index_release

 IMPLICIT NONE

 ! Input 

 INTEGER, INTENT(IN   ) :: gid
 INTEGER, INTENT(INOUT) :: pid

 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,k,           &
            kid,iret,nreadkey,npar,iorder

 REAL(KIND=jprb), ALLOCATABLE ,TARGET:: &
   field(:,:,:,:)

 REAL(KIND=jprb), POINTER :: &
   ipfield(:,:,:)

 REAL(KIND=jprb) :: oro(glist(gid)%geo%nlon,glist(gid)%geo%nlat)

 REAL(KIND=jprb), ALLOCATABLE :: ftmp(:,:),urot(:,:),vrot(:,:)

 CHARACTER (LEN=5) :: fname

 LOGICAL :: geo_diff,rot_diff,spec_diff
 LOGICAL, ALLOCATABLE :: ltmp(:,:)

 TYPE(geometry), POINTER :: geo,ingeo
 TYPE(grib_api_key) :: key

 ! ----------------------------------------------------------------

 !
 ! Define the fields to be read and perturbed
 !

 CALL init_grib_api_key(maxkey,readkey)

 readkey(1)%shortname = 'z'
 readkey(1)%level     = 1
 readkey(1)%levtype   = 'hybrid'

 ! 
 ! Get the orography from the input file
 ! to be used for interpolation
 ! 

 ingeo => glist(gid)%geo
 key = readkey(1)
 CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)

 IF ( key%pos == -1 ) THEN
  lpert = .FALSE.
  CALL init_grib_api_key(maxkey,readkey)
  RETURN
 ENDIF

 CALL gread(gid,ingeo%nlon,ingeo%nlat,key,oro)

 !
 ! Loop over the two input files
 !

 npar = 4
 mlevkey(1:npar)%shortname = (/'u','v','t','q'/)

 FILE_LOOP : DO i=1,2

   CALL init_grib_api_key(maxkey,readkey)

   readkey(1:2)%shortname = (/'z   ','lnsp'/)
   readkey(1:2)%level     = 1
   readkey(1:2)%levtype   = 'hybrid'
 
   fname = 'filex'
   WRITE(fname(5:5),'(I1.1)')i
   kid = -1
   CALL gropen(kid,fname)

   geo => glist(kid)%geo
   ALLOCATE(ftmp(geo%nlon,geo%nlat))

   ! Get the correct time and date
   CALL soft_check_key(readkey(1),glist(kid)%key,glist(kid)%nkey)
   CALL soft_check_key(readkey(2),glist(kid)%key,glist(kid)%nkey)

   WRITE(6,'(3A,I8,A1,I4.4,A1,I3.3)')'Open ',TRIM(fname), &
   ' valid at ',readkey(2)%date,'@',readkey(2)%time,'+',readkey(2)%endstep

   CALL same_geo(geo,ingeo,1.e-6_jprb,geo_diff,rot_diff,spec_diff)
   IF ( geo_diff ) THEN
     WRITE(6,*)'Input file and perturbation file is different'
     CALL print_geo(ingeo)
     CALL print_geo(geo)
     WRITE(6,*)'Perturbation file will be interpolated to input file grid'
     ALLOCATE(ltmp(geo%nlon,geo%nlat))
     ltmp = .TRUE.
     CALL clear_interpol
     ! must accept extrapolation here, should not affect output fields
     demand_inside = .FALSE.
     CALL setup_interpol(geo,ingeo)
     iorder = 3
     CALL setup_weights(iorder,ingeo,geo,ltmp)
     DEALLOCATE(ltmp)
   ENDIF
   IF ( rot_diff ) THEN
     WRITE(6,*)'Perturbation winds will be rotated to input grid'
     IF (ingeo%arakawa.ne.geo%arakawa) &
          WRITE(6,*)'WARNING: ignoring that ingeo%arakawa != geo%arakawa !'
     IF (.not.ALLOCATED(urot)) &
          ALLOCATE(urot(ingeo%nlon,ingeo%nlat),vrot(ingeo%nlon,ingeo%nlat))
     CALL clear_rotation
   ENDIF

   IF ( geo%nlev > ingeo%nlev ) THEN
      WRITE(6,*)'Case of glist(kid)%geo%nlev > glist(gid)%geo%nlev'
      WRITE(6,*)'is not implemented'
      CALL abort
   ENDIF

   jj = 2
   DO k = 1,npar
     DO j = 1,ingeo%nlev

      jj = jj + 1

      readkey(jj) = readkey(2)
      readkey(jj)%shortname = mlevkey(k)%shortname
      readkey(jj)%loptional  = ( .NOT. ldemand_all_levels )
      readkey(jj)%level     = j
      readkey(jj)%levtype   = 'hybrid'

     ENDDO
   ENDDO

   nreadkey = jj

   IF ( i == 1 ) &
   ALLOCATE(field(ingeo%nlon,ingeo%nlat,nreadkey,2))

   DO j=1,nreadkey

    IF ( readkey(j)%level <= geo%nlev ) THEN
       CALL gread(kid,geo%nlon,geo%nlat,readkey(j),ftmp)
       IF ( readkey(j)%pos == -1 .AND. .NOT. readkey(j)%loptional ) THEN
         lpert = .FALSE.
         EXIT FILE_LOOP
       ENDIF
       IF ( readkey(j)%pos == -1 ) THEN
        IF (printlev > 1 ) CALL print_grib_api_key('Skip missing:',readkey( j))
        field(:,:,j,i) = 0._jprb
       ELSE
        IF ( geo_diff ) THEN
          CALL interpolate(iorder,geo%nlon,geo%nlat,ftmp, &
               ingeo%nlon,ingeo%nlat,field(:,:,j,i))
        ELSE
           field(:,:,j,i) = ftmp(:,:)
        ENDIF
       ENDIF
    ENDIF

   ENDDO

   IF ( rot_diff ) THEN

      J_LOOP : DO j=1,nreadkey

         IF ( TRIM(readkey(j)%shortname) == 'u'      .AND.    &
              TRIM(readkey(j)%levtype)   == 'hybrid' .AND.    &
              readkey(j)%level           <= geo%nlev ) THEN

            DO jj=1,nreadkey

               IF ( TRIM(readkey(jj)%shortname) == 'v'                .AND.  &
                    readkey(jj)%levtype         == readkey(j)%levtype .AND.  &
                    readkey(jj)%level           == readkey(j)%level          ) THEN

                  CALL rotate_winds(geo,ingeo,               &
                       field(:,:, j,i), &
                       field(:,:,jj,i), &
                       urot,vrot)

                  field(:,:, j,i) = urot(:,:)
                  field(:,:,jj,i) = vrot(:,:)
                  
                  IF (printlev > 1) THEN
                     CALL print_grib_api_key('Rotate:',readkey( j))
                     CALL print_grib_api_key('Rotate:',readkey(jj))
                  ENDIF
                  
                  CYCLE J_LOOP
                  
               ENDIF
               
            ENDDO
            
            CALL print_grib_api_key('Missing v:',readkey(j))
            CALL abort
            
         ENDIF

      ENDDO J_LOOP
      CALL clear_rotation

   ENDIF

   ipfield => field(:,:,:,i)

   IF ( geo%nlev /= ingeo%nlev ) THEN
     CALL vinterp(0,nreadkey,geo%nlev,readkey,   &
              ingeo,ipfield,                     &
              glist(kid)%afull,glist(kid)%bfull, &
              glist(gid)%afull,glist(gid)%bfull, &
              oro)
   ENDIF

   CALL grib_close_file(glist(kid)%unit,iret)
   CALL grib_index_release(glist(kid)%idx)
   CALL clear_grib_api_head(glist(kid))
 
   DEALLOCATE(ftmp)

 ENDDO FILE_LOOP

 IF ( lpert ) THEN

  !
  ! Allocate the difference array and its namespace
  !

  pid = -1
  CALL allocate_grib_api_head(pid)
  ALLOCATE(glist(pid)%fld(ingeo%nlon,ingeo%nlat,1+npar*ingeo%nlev))

  !
  ! Calculate the difference
  !

  IF ( printlev > 0 ) &
  WRITE(6,*)'Perturbation scaling factor:',slafk

  DO j=1,nreadkey-1
   glist(pid)%fld(:,:,j) = &
   slafk * (field(:,:,j+1,1) - field(:,:,j+1,2))
   glist(pid)%key(j) = readkey(j+1)
   IF (printlev > 0 ) CALL print_grib_api_key('STORE:',readkey(j+1))
  ENDDO

  glist(pid)%nkey = nreadkey-1

  !
  ! Smoothen the perturbations?
  !
  IF ( pert_smooth > 0.0 ) &
  CALL smooth_field(ingeo%nlon,ingeo%nlat,nreadkey-1,pert_smooth,glist(pid)%fld)
  
 ENDIF ! lpert

 !
 ! Clear memory and arrays
 !
 IF ( ASSOCIATED(ipfield) ) NULLIFY(ipfield)
 IF ( ALLOCATED(field) ) DEALLOCATE(field)
 IF ( ALLOCATED(urot) ) DEALLOCATE(urot)
 IF ( ALLOCATED(vrot) ) DEALLOCATE(vrot)
 IF ( geo_diff ) CALL clear_interpol

 CALL init_grib_api_key(maxkey,readkey)

 RETURN

END SUBROUTINE prep_pert
