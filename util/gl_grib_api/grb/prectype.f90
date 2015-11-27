SUBROUTINE prectype(gid,par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate precipitation type using instantaneous rain, snow and graupel intensities,
 ! model level rain, snow and graupel values and surface temperature.
 !
 ! Output:
 ! drizzle          = 0
 ! rain             = 1
 ! sleet            = 2 
 ! snow             = 3 
 ! freezing drizzle = 4 
 ! freezing rain    = 5 
 ! graupel          = 6 
 ! hail             = 7 
 !
 ! Sami Niemela, FMI, 2012
 ! Sander Tijm, KNMI, 2012
 ! 
 ! Tuning of thresholds based on observations, Sami Niemela, FMI, 2015

 USE glkind, ONLY: jpim,jprb
 USE typez, ONLY : geometry,grib_api_key
 USE grib_api_list, ONLY : glist,soft_check_key
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey,gid
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: jx,jy,jk,n8

 INTEGER(KIND=jpim) :: base_ind(geo%nlon,geo%nlat),top_ind(geo%nlon,geo%nlat)

 ! Local 1D
 REAL(KIND=jprb)    :: afull,bfull,zdiff,zdry

 ! Local 2D
 REAL(KIND=jprb)    :: insr(geo%nlon,geo%nlat),              &
                       inss(geo%nlon,geo%nlat),              &
                       insg(geo%nlon,geo%nlat),              &
                       instot(geo%nlon,geo%nlat),            &
                       vintg(geo%nlon,geo%nlat),             &
                       t2m(geo%nlon,geo%nlat),               &
                       ptype(geo%nlon,geo%nlat),             &
                       negsg(geo%nlon,geo%nlat),             &
                       ps(geo%nlon,geo%nlat),                &
                       base(geo%nlon,geo%nlat),              &
                       top(geo%nlon,geo%nlat),               &
                       depth(geo%nlon,geo%nlat),             &
                       avgcov(geo%nlon,geo%nlat)


 ! Local 3D
 REAL(KIND=jprb)    :: cov(geo%nlev,geo%nlon,geo%nlat),      &
                       t(geo%nlev,geo%nlon,geo%nlat),        &
                       pf(geo%nlev,geo%nlon,geo%nlat),       &
                       zz(geo%nlev,geo%nlon,geo%nlat)

 LOGICAL :: ldrizzle(geo%nlon,geo%nlat), &
            lrain(geo%nlon,geo%nlat),    &
            lsnow(geo%nlon,geo%nlat),    &
            lgraupel(geo%nlon,geo%nlat)

 REAL(KIND=jprb) :: rthres, sthres, gthres, sgthres,        &
                    pthres, hthres, fthres, dthres,         &
                    stcover, drycover, drydepth, basethres, &
                    depththres, layer

 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 ! set up threshold constants
 ! 
 rthres  = 0.80_jprb  ! threshold (%) for rain
 sgthres = 0.80_jprb  ! threshold (%) for snow+graupel
 sthres  = 0.025_jprb ! threshold (%) for snow
 gthres  = 0.975_jprb ! threshold (%) for graupel
 pthres  = 0.1_jprb   ! threshold for total intensity (mm/h)
 hthres  = 16._jprb   ! threshold for vint graupel (kg/m2) 
 fthres  = 0.025_jprb ! threshold (%) rain/total in case of freezing rain
 dthres  = 0.3_jprb   ! threshold for total intensity (mm/h) in case of drizzle

 stcover    = 0.5_jprb   ! minimum cloud cover in stratus
 drycover   = 0.4_jprb   ! maximum average cloud cover in dry layer above stratus
 drydepth   = 1500._jprb ! minimum depth (m) of the dry layer above stratus
 basethres  = 300._jprb  ! maximum cloud base (m) for drizzling stratus
 depththres = 500._jprb  ! minumum cloud depth (m) for drizzling stratus
 layer      = 2000._jprb ! maximum height (m) from surface to search stratus top

 write(*,*)'in to precipitation type, shortname= ',readkey(par_ind)%shortname

 afull  = 0._jprb
 bfull  = 0._jprb
 zdiff  = 0._jprb
 zdry   = 0._jprb

 instot(:,:) = 0._jprb
 insr(:,:)   = 0._jprb
 inss(:,:)   = 0._jprb
 insg(:,:)   = 0._jprb
 ps(:,:)     = 0._jprb
 base(:,:)   = -9._jprb
 top(:,:)    = -9._jprb
 depth(:,:)  = 0._jprb
 avgcov(:,:) = 1._jprb

 base_ind(:,:)   = -9_jpim
 top_ind(:,:)    = -9_jpim

 cov(:,:,:)  = 0._jprb
 t(:,:,:)    = 0._jprb
 pf(:,:,:)   = 0._jprb
 zz(:,:,:)   = 0._jprb

 vintg(:,:) = 0._jprb

 ldrizzle(:,:) = .FALSE.
 lrain(:,:) = .FALSE.
 lsnow(:,:) = .FALSE.
 lgraupel(:,:) = .FALSE.

 !
 ! Copy surface temperature, and instantaneous precipitation intensities
 ! Rescale intensities kg/m2/s --> kg/m2/h (mm/h)
 !

 key%shortname = 't'
 key%level     = 2
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey)
 t2m = allfld(:,:,key%pos)

 key%shortname = 'pres'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 key%shortname = 'rain'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0  
 CALL soft_check_key(key,readkey,nreadkey)
 insr = allfld(:,:,key%pos)
 insr = 3600._jprb*max(insr,0._jprb)

 key%shortname = 'snow'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0  
 CALL soft_check_key(key,readkey,nreadkey)
 inss = allfld(:,:,key%pos)
 inss = 3600._jprb*MAX(inss,0._jprb)

 key%shortname = 'grpl'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0  
 CALL soft_check_key(key,readkey,nreadkey)
 insg = allfld(:,:,key%pos)
 insg = 3600._jprb*MAX(insg,0._jprb)

 instot = insr + inss + insg

 ! 
 ! Get hybrid level variables (tcc,t)
 !
 key%levtype = 'hybrid'
 key%tri     = 0

 DO jk=1,geo%nlev

    key%level     = jk

    key%shortname = 'tcc'
    CALL soft_check_key(key,readkey,nreadkey)
    cov(jk,:,:) = allfld(:,:,key%pos)

    key%shortname = 't'
    CALL soft_check_key(key,readkey,nreadkey)
    t(jk,:,:) = allfld(:,:,key%pos)

 ENDDO

 ! 
 ! Get vertical column values (kg/m2) for graupel to be used in hail diagnostics
 !

 CALL get_column_integral(gid,'grpl',nreadkey,readkey,geo,allfld,vintg)
 
 ! 
 ! Calclulate pf, cloud base and depth of stratus in meters-
 ! If stratus is found, calculate the average cloudiness above it
 ! 

 do jk = 1,geo%nlev
    afull = 0.5_jprb*(glist(gid)%ahalf(jk) + glist(gid)%ahalf(jk+1))
    bfull = 0.5_jprb*(glist(gid)%bhalf(jk) + glist(gid)%bhalf(jk+1))
    pf(jk,:,:) = afull+bfull*ps(:,:)
 enddo

 do jy = 1,geo%nlat
    do jx = 1,geo%nlon

       jk = geo%nlev
       call thick(ps(jx,jy),t(jk,jx,jy),   &
            pf(jk,jx,jy),t(jk,jx,jy),pf(jk,jx,jy),zdiff)
       zz(jk,jx,jy) = zdiff

       do jk = geo%nlev-1,1,-1
          call thick(pf(jk+1,jx,jy),t(jk+1,jx,jy),    &
               pf(jk,jx,jy),t(jk,jx,jy),pf(jk,jx,jy),zdiff)
          zz(jk,jx,jy) = zz(jk+1,jx,jy) + zdiff
       enddo

      ! Search cloud base height
      jk = geo%nlev
      do while(base(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             cov(jk,jx,jy) = max(cov(jk,jx,jy),0._jprb)
             n8 = nint(8._jprb*cov(jk,jx,jy))
             if(cov(jk,jx,jy) .ge. stcover ) then
                base(jx,jy) = zz(jk,jx,jy)
                base_ind(jx,jy) = jk
             end if
             jk = jk - 1
      enddo
      ! Search cloud top height (starting from the base)
      ! Search is limited to "layer" height
      jk = base_ind(jx,jy)-1
      if ( jk .gt. 0 ) then
        do while(top(jx,jy) .lt. 0._jprb .and. jk .ge. 1 .and. zz(jk,jx,jy) .le. layer )
               cov(jk,jx,jy) = max(cov(jk,jx,jy),0._jprb)
               if( cov(jk,jx,jy) .lt. stcover) then
                  top(jx,jy) = zz(jk+1,jx,jy)
                  top_ind(jx,jy) = jk+1
               end if
               jk = jk - 1
        enddo
      end if
      ! Calculate avg cloud cover within drydepth deep layer above the stratus 
      jk = top_ind(jx,jy)
      if ( jk .gt. 0 ) then
       zdry   = 0._jprb
       avgcov(jx,jy)= 0._jprb
       do while(zdry .lt. drydepth .and. jk .ge. 1)
              cov(jk,jx,jy) = max(cov(jk,jx,jy),0._jprb)
              avgcov(jx,jy) =  avgcov(jx,jy)+cov(jk,jx,jy)
              zdry = zz(jk,jx,jy)-top(jx,jy)
              jk = jk - 1
       enddo
       avgcov(jx,jy) = avgcov(jx,jy) / (top_ind(jx,jy)-jk)  
      end if

    enddo
 enddo

 ! Calculate depth of stratus
 WHERE ( base >= 0._jprb .AND. top >= 0._jprb )
  depth=top-base
 END WHERE

 ! 
 ! Construct rain, drizzle, snow and graupel masks
 !
 
 WHERE (instot == 0._jprb)
  instot=-99._jprb
 ENDWHERE

 negsg=inss+insg
 WHERE (negsg == 0._jprb)
  negsg=-99._jprb
 ENDWHERE

 WHERE ( instot >= pthres .AND. insr/instot >= rthres ) 
  lrain = .TRUE.
 END WHERE
 WHERE ( instot >= pthres .AND. instot <= dthres .AND. &
         base <= basethres .AND. depth >= depththres .AND. &
         avgcov <= drycover  )  
  ldrizzle = .TRUE.
 END WHERE
 WHERE ( instot >= pthres .AND. (inss+insg)/instot >= sgthres .AND. inss/negsg >= sthres ) 
  lsnow = .TRUE.
 END WHERE
 WHERE ( instot >= pthres .AND. (inss+insg)/instot >= sgthres .AND. insg/negsg >= gthres ) 
  lgraupel = .TRUE.
 END WHERE

 ! 
 ptype(:,:) = rmisval

 WHERE ( lsnow ) 
  ptype = 3._jprb
 END WHERE
 WHERE ( lgraupel ) 
  ptype = 6._jprb
 END WHERE
 WHERE ( lrain .AND. .NOT. ldrizzle ) 
  ptype = 1._jprb
 END WHERE
 WHERE ( lrain .AND. ldrizzle ) 
  ptype = 0._jprb
 END WHERE
 WHERE ( instot >= pthres .AND. .NOT. lrain .AND. .NOT. lsnow .AND. .NOT. lgraupel ) 
  ptype = 2._jprb
 END WHERE

 ! Freezing rain/drizzle overrides all the above selections
 WHERE ( instot >= pthres .AND. insr/instot >= fthres .AND. t2m < 273.15_jprb .AND. .NOT. ldrizzle ) 
  ptype = 5._jprb
 END WHERE
 WHERE ( instot >= pthres .AND. insr/instot >= fthres .AND. t2m < 273.15_jprb .AND. ldrizzle ) 
  ptype = 4._jprb
 END WHERE

 ! Hail overrides all the above selections
 WHERE ( instot >= pthres .AND. vintg >= hthres ) 
  ptype = 7._jprb
 END WHERE


 if(readkey(par_ind)%shortname == 'prtp')then
    allfld(:,:,par_ind) = ptype(:,:)
 endif

 RETURN

END SUBROUTINE prectype
