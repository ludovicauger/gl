SUBROUTINE print_geo(geo)

    USE glkind,           ONLY : jprb
    USE typez,            ONLY : geometry

    IMPLICIT NONE 

    TYPE(geometry), INTENT(IN) :: geo

    WRITE(6,*)
    IF ( geo%center + geo%subcenter + geo%process /= -3 ) &
    WRITE(6,*)'Data comes from:',geo%center ,geo%subcenter,geo%process
    WRITE(6,*)'Projection     : ',geo%gridtype
    IF ( geo%gridtype_output /= "#" ) THEN
      WRITE(6,*)'Output proj    : ',geo%gridtype_output
    ENDIF
    WRITE(6,*)'Nlon,Nlat,Nlev :', &
    geo%nlon,geo%nlat,geo%nlev     
    WRITE(6,*)'South,West     :', &
    geo%south,geo%west 
    WRITE(6,*)'North,East     :', &
    geo%north,geo%east 
    IF ( geo%lonc < 998._jprb .AND. geo%latc < 998._jprb ) &
    WRITE(6,*)'Latc,Lonc      :', &
    geo%latc,geo%lonc
    WRITE(6,*)'Dlon,Dlat      :', &
    geo%dlon,geo%dlat    

    SELECT CASE (geo%gridtype)

    CASE('regular_ll','rotated_ll')
       WRITE(6,*)'Polon,Polat    :', &
       geo%polon,geo%polat    

    CASE('lambert')
       WRITE(6,*)'Projlon,Projlat(1,2)    :', &
       geo%projlon,geo%projlat,geo%projlat2    

    CASE('polar_stereographic')
       WRITE(6,*)'Projlon,Projlat    :', &
       geo%projlon,geo%projlat

    CASE('rotated_mercator')
       WRITE(6,*)'Lonc, Latc, Beta    :', &
       geo%lonc,geo%latc,geo%projlon

    END SELECT

       IF ( geo%nlon_e /=-1 .OR. &
            geo%nlat_e /=-1 .OR. &
            geo%nlon_i /=-1 .OR. &
            geo%nlat_i /=-1 .OR. &
            geo%truncx /=0  .OR. &
            geo%truncy /=0         ) THEN

          ! This is a FA file
          WRITE(6,*)'E - zone   (x,y) ',geo%nlon_e,geo%nlat_e
          WRITE(6,*)'I - zone   (x,y) ',geo%nlon_i,geo%nlat_i
          WRITE(6,*)'Truncation (x,y) ',geo%truncx,geo%truncy

          SELECT CASE(geo%cie)
          CASE (-1) ; WRITE(6,*)'Data is C+I+E gridpoint'
          CASE ( 0) ; WRITE(6,*)'Data is C+I   gridpoint'
          CASE ( 1) ; WRITE(6,*)'Data is C+I+E spectral/gridpoint'
          CASE DEFAULT
             WRITE(6,*)'Can not handle cie == ',geo%cie
             CALL abort

          END SELECT

       ENDIF

    IF ( geo%arakawa /= '#' ) WRITE(6,*)'Grid staggering is of type arakawa:',geo%arakawa

    WRITE(6,*)

    RETURN
END SUBROUTINE print_geo
