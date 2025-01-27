SUBROUTINE fill_geo(gid)

 !
 ! Extract geographical information from three different messages
 ! to be able to deterimine the staggering
 !
 ! Ulf Andrae, SMHI, 2010
 !

 USE glkind,           ONLY : jprb
 USE typez,            ONLY : geometry, init_geo
 USE grib_api_list,    ONLY : glist
 USE grib_api, ONLY : grib_new_from_index,grib_get,grib_release

 IMPLICIT NONE

 INTEGER, INTENT(IN) :: gid

 INTEGER :: i,idx,ind(3),igr,ierr, &
            scani_pos,scanj_pos, &
            scani_neg,scanj_neg

 TYPE(geometry), POINTER :: geo

 !------------------------------------------

 IF ( .NOT. glist(gid)%key_filled ) THEN
   WRITE(6,*)'fill_toc has not ben called'
   CALL abort
 ENDIF

 ! Init help array and index
 ind = (/glist(gid)%u_ind,  &
         glist(gid)%v_ind,  &
         glist(gid)%o_ind/)

 idx = glist(gid)%idx 

 !
 ! Loop over U/V/OTHER to fill geographical information
 !
 DO i=1,3

    SELECT CASE(i)
     
    CASE(1)
        geo => glist(gid)%geo_u
        CALL init_geo(geo)
        IF ( glist(gid)%u_ind == 0 ) CYCLE
    CASE(2)
        geo => glist(gid)%geo_v
        CALL init_geo(geo)
        IF ( glist(gid)%v_ind == 0 ) CYCLE
    CASE(3)
        IF ( glist(gid)%o_ind == 0 ) THEN
          WRITE(6,*)'No arbitrary field found' 
          CALL abort
        ENDIF
        geo => glist(gid)%geo
    CASE DEFAULT
       WRITE(6,*)'No such option coded in fill_geo'
       CALL abort
    END SELECT

    CALL select_grib_field(gid,ind(i))
    CALL grib_new_from_index(idx,igr)

    ! Get (sub)center and process
    CALL grib_get(igr,'centre'                     ,geo%center   )
    CALL grib_get(igr,'subCentre'                  ,geo%subcenter)
    CALL grib_get(igr,'generatingProcessIdentifier',geo%process  )

    !
    ! Get grid type, scanning direction and corner points
    !
    CALL grib_get(igr,'gridType' ,geo%gridtype,ierr)

    CALL grib_get(igr,'iScansNegatively',scani_neg,ierr)
    IF ( ierr == 0 ) THEN
      IF ( scani_neg == 1 ) THEN
        scani_pos = 0
      ELSE
        scani_pos = 1
      ENDIF
    ELSE
      CALL grib_get(igr,'iScansPositively',scani_pos,ierr)
      IF ( ierr /= 0 ) THEN
        WRITE(6,*)'Could not determine i scanning direction'
        CALL abort
      ENDIF
      IF ( scani_pos == 1 ) THEN
        scani_neg = 0
      ELSE
        scani_neg = 1
      ENDIF
    ENDIF

    CALL grib_get(igr,'jScansPositively',scanj_pos,ierr)
    IF ( ierr /= 0 ) THEN
       CALL grib_get(igr,'jScansNegatively',scanj_neg,ierr)
       IF ( ierr /= 0 ) THEN
         WRITE(6,*)'Could not determine j scanning direction'
         CALL abort
       ENDIF
       IF ( scanj_neg == 0 ) THEN
            scanj_pos = 1
       ELSE
            scanj_pos = 0
       ENDIF
    ENDIF

    geo%scanj_pos = scanj_pos
    geo%scani_pos = scani_pos
    geo%scani_neg = scani_neg
    
    IF ( scani_pos == 1 ) THEN
       CALL grib_get(igr,'longitudeOfFirstGridPointInDegrees',geo%west )
       CALL grib_get(igr,'longitudeOfLastGridPointInDegrees' ,geo%east,ierr)
       IF ( ierr /= 0 ) geo%east = 0.0_jprb
    ELSE
       CALL grib_get(igr,'longitudeOfFirstGridPointInDegrees',geo%east )
       CALL grib_get(igr,'longitudeOfLastGridPointInDegrees' ,geo%west,ierr)
       IF ( ierr /= 0 ) geo%west = 0.0_jprb
    ENDIF
    IF ( scanj_pos == 1 ) THEN
       CALL grib_get(igr,'latitudeOfFirstGridPointInDegrees' ,geo%south)
       CALL grib_get(igr,'latitudeOfLastGridPointInDegrees'  ,geo%north,ierr)
       IF ( ierr /= 0 ) geo%north = 0.0_jprb
    ELSE
       CALL grib_get(igr,'latitudeOfFirstGridPointInDegrees' ,geo%north)
       CALL grib_get(igr,'latitudeOfLastGridPointInDegrees'  ,geo%south,ierr)
       IF ( ierr /= 0 ) geo%south = 0.0_jprb
    ENDIF
   
    ! Get the number of points
    CALL grib_get(igr,'Ni'                                ,geo%nlon,ierr)
    IF ( ierr /= 0 ) &
    CALL grib_get(igr,'Nx'                                ,geo%nlon)
    CALL grib_get(igr,'Nj'                                ,geo%nlat,ierr)
    IF ( ierr /= 0 ) &
    CALL grib_get(igr,'Ny'                                ,geo%nlon)

    SELECT CASE(TRIM(geo%gridtype))

    CASE('regular_ll')

      CALL grib_get(igr,'iDirectionIncrementInDegrees'      ,geo%dlon )
      CALL grib_get(igr,'jDirectionIncrementInDegrees'      ,geo%dlat )
      geo%polon =   0.0_jprb
      geo%polat = -90.0_jprb

    CASE('rotated_ll')

      CALL grib_get(igr,'iDirectionIncrementInDegrees'      ,geo%dlon )
      CALL grib_get(igr,'jDirectionIncrementInDegrees'      ,geo%dlat )
      
      CALL grib_get(igr,'latitudeOfSouthernPoleInDegrees'   ,geo%polat)
      CALL grib_get(igr,'longitudeOfSouthernPoleInDegrees'  ,geo%polon)

      IF ( geo%polon  <  -180._jprb ) geo%polon = geo%polon + 360._jprb
      IF ( geo%polon >=   180._jprb ) geo%polon = geo%polon - 360._jprb

    CASE('polar_stereographic')

      CALL grib_get(igr,'LoVInDegrees',geo%projlon, ierr )
      IF( ierr /= 0 ) CALL grib_get(igr,'orientationOfTheGridInDegrees',geo%projlon )
      CALL grib_get(igr,'Latin1InDegrees',geo%projlat, ierr )
      IF( ierr /= 0 ) CALL grib_get(igr,'LaDInDegrees',geo%projlat )
      CALL grib_get(igr,'DiInMetres',geo%dlon, ierr )
      IF( ierr /= 0 ) CALL grib_get(igr,'DxInMetres',geo%dlon )
      CALL grib_get(igr,'DjInMetres',geo%dlat, ierr )
      IF( ierr /= 0 ) CALL grib_get(igr,'DyInMetres',geo%dlat )

    CASE('lambert','lambert_lam')

      CALL grib_get(igr,'LoVInDegrees',geo%projlon )
      IF ( geo%projlon > 180._jprb ) geo%projlon = geo%projlon - 360._jprb
      CALL grib_get(igr,'Latin1InDegrees',geo%projlat )
      CALL grib_get(igr,'Latin2InDegrees',geo%projlat2 )
      CALL grib_get(igr,'DiInMetres',geo%dlon,ierr )
      IF ( ierr /= 0 ) CALL grib_get(igr,'DxInMetres',geo%dlon)
      CALL grib_get(igr,'DjInMetres',geo%dlat,ierr)
      IF ( ierr /= 0 ) CALL grib_get(igr,'DyInMetres',geo%dlat)

      IF (geo%gridtype == 'lambert_lam' ) geo%gridtype = 'lambert'

    CASE DEFAULT

       WRITE(6,*)'Cannot handle this projection',TRIM(geo%gridtype)
       CALL abort

    END SELECT

    ! Make sure we are inside [-180,180]
    IF ( geo%west <  -180._jprb ) geo%west = geo%west + 360._jprb
    IF ( geo%west >=  180._jprb ) geo%west = geo%west - 360._jprb
    IF ( geo%east <= -180._jprb ) geo%east = geo%east + 360._jprb
    IF ( geo%east >   180._jprb ) geo%east = geo%east - 360._jprb

    CALL grib_release(igr)
    geo%do_geo = .FALSE.

 ENDDO

 CALL check_geo(geo)

 ! Clear memory

 NULLIFY(geo)

 RETURN

END SUBROUTINE fill_geo
