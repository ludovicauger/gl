SUBROUTINE get_column_integral(ppp,nreadkey,readkey,geo,allfld,col)

 ! 
 ! Calculate column integral values of any hydrometeor.
 ! The result is given out as parameter col
 ! Adopted from column_integral.F90
 !
 ! ppp is the variable code for hydrometeor (given by user)
 !
 ! Sami Niemela, FMI, 2012

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key,maxkey
 USE konstants, ONLY : gravit

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: ppp,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(IN) :: allfld(geo%nlon,geo%nlat,nreadkey)
 REAL(KIND=jprb),    INTENT(OUT):: col(geo%nlon,geo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: dafull, dbfull

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                     param(geo%nlon,geo%nlat,geo%nlev),     &
                        dp(geo%nlon,geo%nlat,geo%nlev)

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 ! get model level hyrometeor
 key%ggg = 253
 key%ttt = 109
 key%tri = 000

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = ppp
    CALL soft_check_key(key,readkey,nreadkey)
    param(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 !
 ! Copy surface pressure
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
 key%tri = 000
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    dafull = (glist%ahalf(jk+1) - glist%ahalf(jk))
    dbfull = (glist%bhalf(jk+1) - glist%bhalf(jk))
    dp(:,:,jk) = (dafull+dbfull*ps(:,:))/gravit
 enddo
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       col(jx,jy)=0._jprb

       do jk = 1,geo%nlev
          col(jx,jy) = col(jx,jy)+max(param(jx,jy,jk)*dp(jx,jy,jk),0._jprb)
       enddo

    enddo

 enddo

 RETURN

END SUBROUTINE get_column_integral

