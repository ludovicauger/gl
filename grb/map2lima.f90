SUBROUTINE map2lima(ind,npar_mlev,geo,key,fld)

 !
 ! Ulf Andrae, SMHI, 2021
 !
 ! Map and rescale input aerosols to their usage in LIMA
 !
 
 USE glkind, ONLY : jpim,jprb
 USE typez, ONLY : geometry,grib_api_key,max_map_vars
 USE namelist_control, ONLY : limap,max_lima_vars,mlevkey,printlev, &
                              outgeo,atmkey,max_atmkey
 USE konstants, ONLY : pi,lima_storage

 IMPLICIT NONE


 ! Interface
 INTEGER(KIND=jpim), INTENT(IN   ) :: npar_mlev,ind
 TYPE(geometry),     INTENT(IN   ) :: geo
 TYPE(grib_api_key), INTENT(INOUT) :: key
 REAL(KIND=jprb),    INTENT(INOUT) :: fld(geo%nlon,geo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k,l,ll
 REAL(KIND=jprb) :: scaling

 LOGICAL, SAVE :: first = .TRUE.
 INTEGER, SAVE :: nmap(max_lima_vars,200),nlima=0
 CHARACTER(LEN=3) :: ci ='###'
 CHARACTER(LEN=16) :: oldfaname

 !----------------------------------------------------------

 IF ( first ) THEN
   nlima=0
   DO i=1,max_lima_vars
     IF ( limap(i)%faname == '#' ) CYCLE
     nlima=nlima+1
     scaling = limap(i)%rho*4.0_jprb/3.0_jprb*pi          *   &
               (limap(i)%md*1e-06_jprb/2.0_jprb)**3_jpim  *   &
               EXP(9.0_jprb/2.0_jprb*LOG(limap(i)%sigma)**2_jpim)
     WRITE(6,*)' Scaling for ',limap(i)%faname,' is ',scaling
   ENDDO
   ALLOCATE(lima_storage(geo%nlon,geo%nlat,geo%nlev,nlima))
   lima_storage(:,:,:,:) = 0.0_jprb
   nmap(:,:) = 0
   first = .FALSE.
 ENDIF

 DO i=1,nlima
  IF ( ALL(key%shortname /= limap(i)%use_shortname) ) CYCLE

  DO j=1,max_map_vars
   IF ( key%shortname /= limap(i)%use_shortname(j) ) CYCLE

   lima_storage(:,:,key%level,i) = lima_storage(:,:,key%level,i) + fld(:,:) 

   nmap(i,key%level) = nmap(i,key%level) + 1
   key%lwrite=.FALSE.

   IF ( printlev > 1 ) THEN
     WRITE(6,*)'  Aggregate:',key%shortname,' for ',limap(i)%faname,key%level,ind
     WRITE(6,*)'  range:',MINVAL(lima_storage(:,:,key%level,i)),' - ', &
                          MAXVAL(lima_storage(:,:,key%level,i))
   ENDIF

  ENDDO

  IF ( COUNT(limap(i)%use_shortname /= '#' ) == nmap(i,key%level) .AND. &
       nmap(i,key%level) > 0 ) THEN

   ! Scaling as given by Yann
   scaling = limap(i)%rho*4.0_jprb/3.0_jprb*pi          *   &
             (limap(i)%md*1e-06_jprb/2.0_jprb)**3_jpim  *   &
             EXP(9.0_jprb/2.0_jprb*LOG(limap(i)%sigma)**2_jpim)

   ! Copy data to the approriate array
   fld(:,:) = lima_storage(:,:,key%level,i) / scaling

   ! Update output FA name
   oldfaname = key%faname
   WRITE(ci,'(I3.3)')key%level
   key%faname='S'//ci//TRIM(limap(i)%faname)
   IF (key%level <= outgeo%nlev ) key%lwrite=.TRUE.

   IF ( printlev > 1 ) THEN
     WRITE(6,*)'  Store ',oldfaname,' as ',key%faname,' in ', key%shortname
     WRITE(6,*)'  range:',MINVAL(fld),' - ',MAXVAL(fld)
   ENDIF

   IF ( key%level == 1 ) THEN

    ! Set correct FA names
    WRITE(6,*)limap(i)%faname,' -> ',limap(i)%use_shortname(1:nmap(i,1))
    DO j=5,npar_mlev

      IF ( key%shortname /= mlevkey(j)%shortname ) CYCLE

      ll = -1
      DO l=1,max_atmkey
        IF ( mlevkey(j)%faname == TRIM(atmkey(l)%faname) ) ll=l
      ENDDO
      IF ( ll == -1 ) THEN
        WRITE(6,*)'Stupid programmer'
        CALL abort
      ENDIF
      mlevkey(j )%faname = limap(i)%faname
       atmkey(ll)%faname = limap(i)%faname
      IF ( printlev > 1 ) THEN
        WRITE(6,*)'Update:',mlevkey(j)%shortname,mlevkey(j)%faname
      ENDIF
    ENDDO

    ! Switch off vertical interpolation for the unused fields
    DO k=1,nmap(i,1)
     DO j=5,npar_mlev
       IF ( limap(i)%use_shortname(k) /= mlevkey(j)%shortname .OR. &
                        key%shortname == mlevkey(j)%shortname ) CYCLE
       mlevkey(j)%intpm = -1 
       IF ( printlev > 1 ) THEN
         WRITE(6,*)' switch off interpolation:',mlevkey(j)%shortname,j
       ENDIF
     ENDDO
    ENDDO
   ENDIF

  ENDIF

  IF ( key%level == geo%nlev ) THEN
     WRITE(6,*)'ALL:',limap(i)%faname,key%level
     WRITE(6,*)'  range:',MINVAL(lima_storage(:,:,:,i)),' - ', &
                          MAXVAL(lima_storage(:,:,:,i))
  ENDIF
 
 ENDDO
 
END SUBROUTINE map2lima
