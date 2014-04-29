SUBROUTINE icing(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate maximum icing index (from Meted icing module),
 ! if temperature below 0 degr C and:
 !    Liquid Water Content < 0.1 g/m^3: trace (index 1)
 !    Liquid Water Content 0.1 - 0.6 g/m^3: light (index 2)
 !    Liquid Water Content 0.6 - 1.2 g/m^3: moderate (index 3)
 !    Liquid Water Content > 1.2 g/m^3: severe (index 4)
 !
 ! Sander Tijm, KNMI, April 2012

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key,maxkey
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: afull, bfull

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                       lwc(geo%nlon,geo%nlat,geo%nlev),     &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                      fact(geo%nlon,geo%nlat,geo%nlev),     &
                       rho(geo%nlon,geo%nlat,geo%nlev),     &
                  icingind(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 !
 ! ---------------------------------------------------------------------------
 !

 key%ttt = 109
 key%tri = 000

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = 76
    CALL soft_check_key(key,readkey,nreadkey)
    lwc(:,:,i) = allfld(:,:,key%pos)

    key%ppp = 181
    CALL soft_check_key(key,readkey,nreadkey)
    lwc(:,:,i) = lwc(:,:,i) + allfld(:,:,key%pos)

    key%ppp = 11
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)
    fact(:,:,i)=min(1._jprb,max(0._jprb,1._jprb+(270.15_jprb-t(:,:,i))/3._jprb))

 ENDDO

 !
 ! Copy surface pressure
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    afull = (glist%ahalf(jk+1) + glist%ahalf(jk))/2._jprb
    bfull = (glist%bhalf(jk+1) + glist%bhalf(jk))/2._jprb
    rho(:,:,jk) = (afull+bfull*ps(:,:))/(t(:,:,jk) * 287._jprb)
 enddo

 lwc(:,:,:) = lwc(:,:,:) * rho(:,:,:) * 1000._jprb * fact(:,:,:)
 icingind(:,:) = 0._jprb

 do jk = 1,geo%nlev
 
    do jy = 1,geo%nlat

       do jx = 1,geo%nlon

          if (t(jx,jy,jk).lt.273.15) then
             if (lwc(jx,jy,jk).gt.0.01 .and. icingind(jx,jy).lt.0.5_jprb) then
                icingind(jx,jy) = 1._jprb
             endif
             if (lwc(jx,jy,jk).gt.0.11 .and. icingind(jx,jy).lt.1.5_jprb) then
                icingind(jx,jy) = 2._jprb
             endif
             if (lwc(jx,jy,jk).gt.0.61 .and. icingind(jx,jy).lt.2.5_jprb) then
                icingind(jx,jy) = 3._jprb
             endif
             if (lwc(jx,jy,jk).gt.1.2 .and. icingind(jx,jy).lt.3.5_jprb) then
                icingind(jx,jy) = 4._jprb
             endif
          endif
       enddo

    enddo

 enddo

 where ( icingind < 0.5_jprb )
  icingind = rmisval
 endwhere

 allfld(:,:,par_ind) = icingind(:,:)

 RETURN

END SUBROUTINE icing
