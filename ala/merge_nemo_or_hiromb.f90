SUBROUTINE merge_nemo_or_hiromb(infile,inmodel, &
                                intpgeo,outgeo, &
                                nreadkey,allfld,seamap, &
                                ksst,kice)

 
 !
 ! Interpolation of SST and SIC with land-sea mask
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,lgribprint,lgribinfo,soft_check_key, &
                              init_grib_api_key,print_grib_api_key
 USE interpol,         ONLY : lat,lon,demand_inside,missing_data, &
                              clear_interpol,interpolate,setup_interpol, &
                              setup_weights
 USE namelist_control, ONLY : readkey,order,climate_file, &
                              printlev,outkey,rmisval
 USE konstants,        ONLY : tzero
 USE grib_api,         ONLY : grib_close_file

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*),   INTENT(IN   ) :: infile
 CHARACTER(LEN=*),   INTENT(IN   ) :: inmodel
 INTEGER(KIND=jpim), INTENT(IN)    :: nreadkey,ksst,kice
 TYPE (geometry),    INTENT(IN)    :: intpgeo,outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 LOGICAL,            INTENT(IN)    :: seamap(intpgeo%nlon,intpgeo%nlat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,iret,mr,gid,            &
                       i0,i1,i2,i3,j1,j2,j3,nn,nmiss

 REAL(KIND=jprb)   :: fmin, fmax, fmean, fstd, fmad, ww, &
                      ocean_lat(5),ocean_lon(5)

 REAL(KIND=jprb),    ALLOCATABLE ::  addfld(:,:,:),     &
                                     rdum(:,:),         &
                                     in2fld(:,:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:), mask1(:,:), mask2(:,:)

 TYPE (grib_api_key)  :: in2key(3)
 TYPE (geometry)      :: in2geo

! LOGICAL,external :: inside


 ! ----------------------------------------------------------------

 !
 !
 ! Read additional SST field from file2
 !

 WRITE(6,*)
 WRITE(6,*)
 WRITE(6,'(4A)')'Read  ', inmodel, 'from  ', infile
 WRITE(6,*)

 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 gid = -1

 CALL gropen(gid,infile)

 ! Copy geometric information
 in2geo   = glist(gid)%geo

 WRITE(6,*)'Geometry of ', inmodel, 'files'
 CALL print_geo(in2geo)

 ! Recalculate dlat and dlon, the values in the grib file are not exact 
 in2geo%dlat = (in2geo%north - in2geo%south)/(in2geo%nlat-1)
 in2geo%dlon = (in2geo%east -   in2geo%west)/(in2geo%nlon-1)

 WRITE(6,*)'Geometry of ', inmodel, 'files with recalculated dlat and dlon'
 CALL print_geo(in2geo)

 ! Allocate and initialize fields
 ALLOCATE(in2fld(in2geo%nlon,in2geo%nlat,3),   &
          addfld(intpgeo%nlon,intpgeo%nlat,3))
 in2fld = 0._jprb

 !  Read SST and SIC
 CALL init_grib_api_key(3,in2key)

 ! SST definition
 SELECT CASE (inmodel)
  CASE('HIROMB')
   in2key(ksst)%shortname = 't'
   in2key(ksst)%levtype   = 'depthBelowSea'
   in2key(ksst)%level     = 4
   in2key(ksst)%tri       = 0
  CASE('NEMO')
   in2key(ksst)%shortname = 't'
   in2key(ksst)%levtype   = 'meanSea'
   in2key(ksst)%level     = 0
   in2key(ksst)%tri       = 0
  CASE DEFAULT
   WRITE(6,*)'Cannot handle this model:',inmodel
   CALL abort
 END SELECT
 
 ! SIC definition
 in2key(kice)%levtype   = 'meanSea'
 in2key(kice)%shortname = 'icec'
 in2key(kice)%level     = 0
 in2key(kice)%tri       = 0

 DO j = 1,2

   CALL soft_check_key(in2key(j),glist(gid)%key,glist(gid)%nkey)

   IF ( in2key(j)%pos == -1 ) THEN
     CALL print_grib_api_key('Missing:',in2key(j))
     CALL abort
   ELSE
     in2key(j) = glist(gid)%key(in2key(j)%pos)
     CALL gread(gid,in2geo%nlon,in2geo%nlat,in2key(j),in2fld(:,:,j))
   ENDIF

   IF ( j == ksst ) THEN
     ! Transform from Celsius to Kelvin
     WHERE ( ABS(in2fld(1:in2geo%nlon,1:in2geo%nlat,ksst)-rmisval)>1._jprb ) &
                 in2fld(1:in2geo%nlon,1:in2geo%nlat,ksst) = &
                 in2fld(1:in2geo%nlon,1:in2geo%nlat,ksst) + tzero
   ENDIF

   CALL calc_fld_stat(in2geo%nlon,in2geo%nlat, &
                      in2fld(:,:,ksst), &
                      rmisval,.TRUE., &
                      fmin,fmean,fmax,fstd,nmiss)
   WRITE(6,*)' Field:',in2key(j)%shortname
   WRITE(6,*)' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

 ENDDO

 CALL grib_close_file(glist(gid)%unit,iret)


 ! Define interpolation mask ltmp for from missing SST values (rmisval)
 ALLOCATE(ltmp(in2geo%nlon,in2geo%nlat))
 ltmp = ( ABS(in2fld(:,:,ksst)-rmisval) > 1._jprb )

 ! Define weights to be used when replacing incoming SST/SIC
 !  1) to exclude Skagerak
 !  2) to have a smooth transition of values in Kattegat
 ! The weight are defined on the regular HIROM/NEMO grid and interpolated to model domain

 ! Limits for use of HIROMB/NEMO
 ! No use west of 9.4E
 ! No use west of 12E and north of 57.5N
 ! Relaxation between products west of 12E, between 56.5N and 57.5N 

 in2fld(1:in2geo%nlon,1:in2geo%nlat,3) = rmisval

 i0 = NINT((9.4-in2geo%west)/in2geo%dlon)
 i1 = NINT((12.-in2geo%west)/in2geo%dlon)
 i2 = NINT((13.-in2geo%west)/in2geo%dlon)
 i3 = NINT((15.-in2geo%west)/in2geo%dlon)
 j1 = NINT((56.5-in2geo%south)/in2geo%dlat)
 j2 = NINT((57.5-in2geo%south)/in2geo%dlat)
 j3 = NINT((60.0-in2geo%south)/in2geo%dlat)

 DO j = 1,in2geo%nlat
   DO i=1,i0
      in2fld(i,j,3) = 0._jprb
   ENDDO
 ENDDO

 DO j = 1,j1-1
   DO i=i0+1,in2geo%nlon
      in2fld(i,j,3) = 1._jprb
   ENDDO
 ENDDO

 DO j = j1,j2
   ww = FLOAT(j2-j)/FLOAT(j2-j1)
   DO i=i0+1,i2
     in2fld(i,j,3) = ww
   ENDDO
   DO i=i2+1,in2geo%nlon
      in2fld(i,j,3) = 1._jprb
   ENDDO
 ENDDO

 DO j = j2+1,j3
   DO i=i0+1,i1
     in2fld(i,j,3) = 0._jprb
   ENDDO
   DO i=i1+1,in2geo%nlon
     in2fld(i,j,3) = 1._jprb
   ENDDO
 ENDDO

 DO j = j3+1,in2geo%nlat
   DO i=i0+1,i3
     in2fld(i,j,3) = 0._jprb
   ENDDO
   DO i=i3+1,in2geo%nlon
     in2fld(i,j,3) = 1._jprb
   ENDDO
 ENDDO


 !
 ! Interpolation from input domain to model domain 
 !

 CALL clear_interpol
 CALL setup_interpol(in2geo,intpgeo)

 ! Setup the interpolation weights
 ltmp = ( ABS(in2fld(:,:,ksst)-rmisval) > 1._jprb )
 CALL setup_weights(order,intpgeo,in2geo,ltmp)

 DO j = 1,3

   IF ( j == 3 ) THEN
    ! Case 3 is the transition weights and should be 
    ! interpolated without the land sea mask
    CALL clear_interpol
    CALL setup_interpol(in2geo,intpgeo)
    ltmp = .TRUE.
    demand_inside = .FALSE.
    CALL setup_weights(order,intpgeo,in2geo,ltmp)
   ENDIF

   IF (printlev > 1 .AND. j < 3 ) CALL print_grib_api_key('Interpolate:',in2key(j))
   addfld(:,:,j) = missing_data
   CALL interpolate(order, in2geo%nlon, in2geo%nlat,in2fld(:,:,j), &                     
                    intpgeo%nlon,intpgeo%nlat,             &
                    addfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

   fmin  = MINVAL(addfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
   fmax  = MAXVAL(addfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
   fmean = SUM(addfld(1:intpgeo%nlon,1:intpgeo%nlat,j))/  &
                     FLOAT(intpgeo%nlon*intpgeo%nlat)
   WRITE(6,*)'After interpolate, of SST2/SIC2 to addfld =', j
   WRITE(6,*)' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

 ENDDO

 !
 ! Mask out all points outside the ocean model area
 ! This is to avoid uncessecary extrapolation
 !

 CALL clear_interpol
 CALL setup_interpol(intpgeo,intpgeo)
 
 ocean_lat=(/in2geo%south,in2geo%south,in2geo%north,in2geo%north,in2geo%south/)
 ocean_lon=(/in2geo%west,in2geo%east,in2geo%east,in2geo%west,in2geo%west/)
 DEALLOCATE(ltmp)
 ALLOCATE(ltmp(intpgeo%nlon,intpgeo%nlat))

 ltmp = seamap
 
  DO j=1,intpgeo%nlat
   DO i=1,intpgeo%nlon
    ltmp(i,j) = ( inside(lon(i,j),lat(i,j),ocean_lon,ocean_lat,5) .AND. seamap(i,j) )
   ENDDO
  ENDDO

 ALLOCATE(mask1(intpgeo%nlon,intpgeo%nlat))
 ALLOCATE(mask2(intpgeo%nlon,intpgeo%nlat))
 ALLOCATE(rdum(intpgeo%nlon,intpgeo%nlat))

 mr = -1
 DO j=1,2

   WRITE(6,*)'Fill missing data for ',in2key(j)%shortname

   ! Mask 1 tells you where you have your missing data
   ! Mask 2 tells which data you can use when searching

   mask1 = .TRUE.
   mask2 = .FALSE.
   WHERE( ABS(addfld(:,:,j)-missing_data) < 1._jprb .AND. ltmp )
     mask1 = .FALSE.
   ENDWHERE
   WHERE( ABS(addfld(:,:,j)-missing_data) > 1._jprb )
     mask2 = .TRUE.
   ENDWHERE

   CALL fill_missing(intpgeo%nlon,intpgeo%nlat,mr,                             &
                   mask1,mask2,addfld(:,:,j),   &
                   rdum,.FALSE.,1.0_jprb,.FALSE.,0)

   WHERE( .NOT. seamap )
     addfld(:,:,j) = missing_data
   ENDWHERE

   CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
                      addfld(:,:,j), &
                      missing_data,.TRUE.,fmin,fmean,fmax,fstd,nmiss)

   WRITE(6,*)'After filling missing data'
   WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

 ENDDO

 DEALLOCATE(mask1,mask2,rdum)
  

 !
 ! Mix and calculate mean absolute difference between local and input field
 !

 DO k=1,2

  fmad = 0._jprb
  nn   = 0

  DO j = 1,intpgeo%nlat
   DO i = 1,intpgeo%nlon
     ww = addfld(i,j,3)
     IF ( seamap(i,j) .AND.  ww > 0._jprb ) THEN 
          fmad = fmad + ABS(addfld(i,j,k) -  allfld(i,j,k))
          nn   = nn + 1
          allfld(i,j,k) = addfld(i,j,k)*ww +  allfld(i,j,k) * (1._jprb - ww)
     ENDIF
   ENDDO
  ENDDO
  fmad = fmad/nn
  WRITE(6,*)' Mean Absolute Difference between for ', &
   in2key(k)%shortname,' (in', nn, 'points):', fmad

  fmin  = MINVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,k))
  fmax  = MAXVAL(allfld(1:intpgeo%nlon,1:intpgeo%nlat,k))
  fmean =    SUM(allfld(1:intpgeo%nlon,1:intpgeo%nlat,k))/  &
                    FLOAT(intpgeo%nlon*intpgeo%nlat)
  WRITE(6,*)'After repl. with '
  WRITE(6,*)' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

 ENDDO

 RETURN

CONTAINS
! -----------------------------------------------
! -----------------------------------------------
! -----------------------------------------------
      Function Inside(a,b,x,y,n)

      use glkind, only : jprb
!     This function returns a value of true if the point
!     a,b lies within the polygon defined by vertices
!     x(n),y(n) and a value of false othervise. The
!     first and last elements of the vectors x and y
!     must be identical (x(1)=x(n), y(1)=y(n)).
!
!     The boundary is excluded from the polygon
!
!     Author: Carl Fortelius
!     Date:   13. JAN. 1997
!
      implicit none
      integer n,i,nle,nge
      real(kind=jprb) :: a, b, x(n), y(n), yc
      Logical inside

      inside=.false.

      nle=0
      nge=0
      Do i=2,n
      If ( (x(i-1).le.a) .neqv. (x(i).le.a)) then
        yc = y(i-1) + (y(i)-y(i-1))/(x(i)-x(i-1))*(a-x(i-1))
        if(yc.le. b) nle=nle+1
        if(yc.ge. b) nge=nge+1
      End if
      End do

      inside=  (mod(nle,2).ne.0) .and.(mod(nge,2).ne.0)

      End Function Inside

END SUBROUTINE merge_nemo_or_hiromb
