SUBROUTINE icing2(par_ind,nreadkey,readkey,geo,allfld,icingind)

 ! 
 ! Calculate maximum icing index based on icegrowth on a cylinder
 ! using all cloud species, ice_growth and icingind are calculated in icing3
 !
 ! Esbjorn Olsson SMHI, nov 2013
 ! Ulf Andrae SMHI, Sep 2021, outsource main calculations
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE konstants,        ONLY : zz,pi

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),      INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),          INTENT(IN   ) :: geo
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)
 REAL(KIND=jprb),         INTENT(IN)    :: icingind(geo%nlon,geo%nlat,geo%nlev)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk,lev1,lev2,j,ii
 INTEGER(KIND=jpim) :: levs(3)

 REAL(KIND=jprb) :: xthick,diffs(-1:1),heights(3)

 REAL(KIND=jprb), POINTER :: icingind_layer(:,:) => NULL()

 !
 ! ---------------------------------------------------------------------------
 !

 icingind_layer => allfld(:,:,par_ind)

 xthick = 500._JPRB/pi*atan(readkey(par_ind)%level/300._JPRB)
 heights(1) = readkey(par_ind)%level-xthick
 heights(2) = readkey(par_ind)%level
 heights(3) = readkey(par_ind)%level+xthick

 levs=0
 DO i=1,3
  DO j=1,geo%nlev
   levs(i)=j
   IF ( zz(1,1,j) <= heights(i) ) EXIT
  ENDDO
 
  levs(i)=MAX(2,levs(i))
  levs(i)=MIN(levs(i),geo%nlev-1)

  DO ii=-1,1
   diffs(ii) = SUM(ABS(zz(:,:,levs(i)+ii)-heights(i)))
  ENDDO

  levs(i) = TRANSFER(MINLOC(diffs),i)+levs(i)-2
 
 ENDDO

 lev1=levs(1)
 lev2=levs(3)

 icingind_layer(:,:) = 0._jprb

!$omp parallel do private(jy,jx,jk)
 DO jk = lev2,lev1
   DO jy = 1,geo%nlat
     DO jx = 1,geo%nlon
       IF (icingind(jx,jy,jk) > 3.5_jprb     .AND. &
           icingind_layer(jx,jy) < 3.5_jprb) THEN
           icingind_layer(jx,jy) = 4._jprb
       ELSEIF (icingind(jx,jy,jk) > 2.5_jprb .AND. &
           icingind_layer(jx,jy) < 2.5_jprb) THEN
           icingind_layer(jx,jy) = 3._jprb
       ELSEIF (icingind(jx,jy,jk) > 1.5_jprb .AND. &
           icingind_layer(jx,jy) < 1.5_jprb) THEN
           icingind_layer(jx,jy) = 2._jprb
       ELSEIF (icingind(jx,jy,jk) > 0.5_jprb .AND. &
           icingind_layer(jx,jy) < 0.5_jprb) THEN
           icingind_layer(jx,jy) = 1._jprb
       ENDIF
     ENDDO
   ENDDO
 ENDDO
!$omp end parallel do

 NULLIFY(icingind_layer)

 RETURN

END SUBROUTINE icing2
