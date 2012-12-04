SUBROUTINE bounds(outgeo,lon_bnds,lat_bnds)
 
 !
 ! Calculates vertices for every gridpoint.
 ! Used as bounds for Lambert Conformal grid in
 ! output2netcdf.F90
 !
 ! David Lindstedt, 2012, SMHI
 !

 ! Modules
 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry

 IMPLICIT NONE

 ! Input/output
 TYPE (geometry), INTENT(INOUT) :: outgeo
 REAL(kind=jprb), INTENT(OUT)   :: lon_bnds(4,outgeo%nlon,outgeo%nlat)
 REAL(kind=jprb), INTENT(OUT)   :: lat_bnds(4,outgeo%nlon,outgeo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: i,j
 REAL(KIND=jprb)    :: proj_lonc,proj_latc
 REAL(KIND=jprb)    :: x0,y0
 REAL(KIND=jprb)    :: x0_vert,y0_vert
 REAL(KIND=jprb)    :: lcc_lat_vert(outgeo%nlon+1,outgeo%nlat+1)
 REAL(KIND=jprb)    :: lcc_lon_vert(outgeo%nlon+1,outgeo%nlat+1)
 REAL(KIND=jprb)    :: lat_vert(outgeo%nlon+1,outgeo%nlat+1)
 REAL(KIND=jprb)    :: lon_vert(outgeo%nlon+1,outgeo%nlat+1)

 ! ----------------------------------------------------------------

x0=0
y0=0

 ! First grid point southwest
 CALL reglambert2(outgeo%west,outgeo%south,           &
                  x0,y0,1,1,                          &
                  outgeo%projlon,outgeo%projlat,      &
                  outgeo%projlat2,1)

 ! vertices lies half a grid point south west of the first grid point
 y0_vert=y0-outgeo%dlat/2
 x0_vert=x0-outgeo%dlon/2

 lcc_lat_vert(:,:)=0
 lcc_lon_vert(:,:)=0
 ! vertices in LCC coordinates
 DO j=1,outgeo%nlat+1
    DO i=1,outgeo%nlon+1
       lcc_lat_vert(i,j) = y0_vert + (j-1)*outgeo%dlat
       lcc_lon_vert(i,j) = x0_vert + (i-1)*outgeo%dlon
    ENDDO
 ENDDO

 ! convert vertices to geographical coordinates
 CALL reglambert2(lon_vert,lat_vert,lcc_lon_vert,           &
                  lcc_lat_vert,outgeo%nlon+1,outgeo%nlat+1, &
                  outgeo%projlon,outgeo%projlat,            &
                  outgeo%projlat2,-1)

 ! save all 4 vertices for every grid point (counter clock wise)
 DO j=1, outgeo%nlat
    DO i=1, outgeo%nlon
       lat_bnds(:,i,j) = (/ lat_vert(i,j), lat_vert(i+1,j), lat_vert(i+1,j+1), lat_vert(i,j+1) /)
       lon_bnds(:,i,j) = (/ lon_vert(i,j), lon_vert(i+1,j), lon_vert(i+1,j+1), lon_vert(i,j+1) /)
    ENDDO
 ENDDO

END SUBROUTINE bounds
