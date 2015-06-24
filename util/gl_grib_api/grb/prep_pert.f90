SUBROUTINE prep_pert(gid,pid)
 
 !
 ! Read two files and calculate the scaled difference
 !
 ! Ulf Andrae, 2014, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,     ONLY : geometry,grib_api_key,levels
 USE grib_api_list,  ONLY : glist,                   &
                            clear_grib_api_head,     &
                            soft_check_key
                       
 USE grib_api
 USE namelist_control, ONLY : maxkey,readkey,mlevkey,slafk, &
                              printlev

 IMPLICIT NONE

 ! Input 

 INTEGER, INTENT(IN   ) :: gid
 INTEGER, INTENT(INOUT) :: pid

 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,k,           &
            kid,iret,nreadkey,npar

 REAL(KIND=jprb), ALLOCATABLE ,TARGET:: &
   field(:,:,:,:)

 REAL(KIND=jprb), POINTER :: &
   ipfield(:,:,:)

 REAL(KIND=jprb) :: oro(glist(gid)%geo%nlon,glist(gid)%geo%nlat)

 CHARACTER (LEN=5) :: fname

 LOGICAL :: geo_diff,rot_diff

 TYPE(geometry), POINTER :: geo
 TYPE(grib_api_key) :: key

 ! ----------------------------------------------------------------

 !
 ! Defined the fields to be read and perturbed
 !

 readkey(1:2)%shortname = (/'z   ','lnsp'/)
 readkey(1:2)%level     = 1
 readkey(1:2)%levtype   = 'hybrid'

 npar = 4
 mlevkey(1:npar)%shortname = (/'u','v','t','q'/)

 ! 
 ! Get the orography from the output file
 ! to be used for interpolation
 ! 

 key = readkey(1)
 CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
 CALL gread(gid,glist(gid)%geo%nlon,glist(gid)%geo%nlat, &
            key,oro)

 !
 ! Loop over the two input files
 !

 DO i=1,2
 
   fname = 'filex'
   WRITE(fname(5:5),'(I1.1)')i
   kid = -1
   CALL gropen(kid,fname)

   geo => glist(kid)%geo

   CALL same_geo(geo,glist(gid)%geo,geo_diff,rot_diff)
   IF ( geo_diff ) THEN
     WRITE(6,*)'Input file and perturbation file is different'
     CALL print_geo(glist(gid)%geo)
     CALL print_geo(geo)
     CALL abort
   ENDIF

   IF ( glist(kid)%geo%nlev > glist(gid)%geo%nlev ) THEN
      WRITE(6,*)'Case of glist(kid)%geo%nlev > glist(gid)%geo%nlev'
      WRITE(6,*)'is not implemented'
      CALL abort
   ENDIF

   ! Get the correct time and date
   CALL soft_check_key(readkey(1),glist(kid)%key,glist(kid)%nkey)
   CALL soft_check_key(readkey(2),glist(kid)%key,glist(kid)%nkey)

   WRITE(6,'(3A,I8,A1,I4.4,A1,I3.3)')'Open ',TRIM(fname), &
   ' valid at ',readkey(2)%date,'@',readkey(2)%time,'+',readkey(2)%endstep

   jj = 2
   DO k = 1,npar
     DO j = 1,glist(gid)%geo%nlev

      jj = jj + 1

      readkey(jj) = readkey(2)
      readkey(jj)%shortname = mlevkey(k)%shortname
      readkey(jj)%level     = j
      readkey(jj)%levtype   = 'hybrid'

     ENDDO
   ENDDO

   nreadkey = jj

   IF ( i == 1 ) &
   ALLOCATE(field(geo%nlon,geo%nlat,nreadkey,2))

   DO j=1,nreadkey

    IF ( readkey(j)%level <= geo%nlev ) &
    CALL gread(kid,geo%nlon,geo%nlat,readkey(j), &
               field(:,:,j,i))

   ENDDO

   ipfield => field(:,:,:,i)

   IF ( geo%nlev /= glist(gid)%geo%nlev ) THEN
     CALL vinterp(0,nreadkey,geo%nlev,readkey,   &
              glist(gid)%geo,ipfield,            &
              glist(kid)%afull,glist(kid)%bfull, &
              glist(gid)%afull,glist(gid)%bfull, &
              oro)
   ENDIF

   CALL grib_close_file(glist(kid)%unit,iret)
   CALL grib_index_release(glist(kid)%idx)
   CALL clear_grib_api_head(glist(kid))
 
 ENDDO

 !
 ! Allocate the difference array and its namespace
 !

 pid = -1
 CALL allocate_grib_api_head(pid)
 ALLOCATE(glist(pid)%fld(geo%nlon,geo%nlat,1+npar*glist(gid)%geo%nlev))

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
 ! Clear memory and arrays
 !
 DEALLOCATE(field)
 NULLIFY(ipfield)

 CALL init_grib_api_key(maxkey,readkey)

 RETURN

END SUBROUTINE prep_pert
