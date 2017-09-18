SUBROUTINE zero_deg_isotherm(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate height i meters of the highest zero degree isotherm
 !
 ! Esbjörn Olsson, SMHI, sep 2015

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key
 USE konstants,        ONLY : tzero,pf=>pfull,zz,lprep_helpers

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: pa, pb, pp, wa, wb, tint, zint

 REAL(KIND=jprb)    :: &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                       zdi(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 IF(lprep_helpers) CALL prep_pressure(nreadkey,allfld)

 !
 WRITE(*,*)'in to zero_deg_isotherm, ppp= ',readkey(par_ind)%ppp

 key%ttt = 109
 key%tri = 000

 DO i=25,geo%nlev

    key%lll = i

    key%ppp = 011
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 DO jy = 1,geo%nlat

    DO jx = 1,geo%nlon

       zdi(jx,jy) = -9._jprb

       jk = 25

       DO WHILE(t(jx,jy,jk) < tzero )
          jk = jk + 1
          IF ( jk > geo%nlev ) EXIT
       ENDDO

       IF(jk <= geo%nlev)THEN

          pb = pf(jx,jy,jk)
          pa = pf(jx,jy,jk-1)

          pp = pa
          tint = t(jx,jy,jk-1)

          DO WHILE (pp < pb .AND. tint < tzero)

             pp = pp + 100._jprb
             wa = (pb-pp)/(pb-pa)
             wb = 1._jprb-wa
             tint = wa*t(jx,jy,jk-1)+wb*t(jx,jy,jk)             
             zint = wa*zz(jx,jy,jk-1)+wb*zz(jx,jy,jk)             

          ENDDO

          zdi(jx,jy) = zint

       ENDIF

    ENDDO

 ENDDO

 IF(readkey(par_ind)%ppp == 189)THEN
    
    allfld(:,:,par_ind) = zdi(:,:)

 ENDIF

 WRITE(6,*)'END zero_deg_'

 RETURN

END SUBROUTINE zero_deg_isotherm
