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
 REAL(KIND=jprb)    :: insr(geo%nlon,geo%nlat),              &
                       inss(geo%nlon,geo%nlat),              &
                       insg(geo%nlon,geo%nlat),              &
                       instot(geo%nlon,geo%nlat),            &
                       vintr(geo%nlon,geo%nlat),             &
                       vints(geo%nlon,geo%nlat),             &
                       vintg(geo%nlon,geo%nlat),             &
                       vinttot(geo%nlon,geo%nlat),           &
                       ts(geo%nlon,geo%nlat),                &
                       ptype(geo%nlon,geo%nlat),             &
                       negsg(geo%nlon,geo%nlat)

 LOGICAL :: ldrizzle(geo%nlon,geo%nlat), &
            lrain(geo%nlon,geo%nlat),    &
            lsnow(geo%nlon,geo%nlat),    &
            lgraupel(geo%nlon,geo%nlat)

 REAL(KIND=jprb) :: rthres, sthres, gthres, sgthres, &
                    pthres, hthres, fthres, dthres, &
                    vintthres, vintfrac

 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 ! set up threshold constants
 ! 
 rthres  = 0.85_jprb  ! threshold (%) for rain
 sgthres = 0.9_jprb   ! threshold (%) for snow+graupel
 sthres  = 0.4_jprb   ! threshold (%) for snow
 gthres  = 0.95_jprb  ! threshold (%) for graupel
 pthres  = 0.1_jprb   ! threshold for total intensity (mm/h)
 hthres  = 16._jprb   ! threshold for vint graupel (kg/m2) 
 fthres  = 0.05_jprb  ! threshold (%) rain/total in case of freezing rain
 dthres  = 0.3_jprb   ! threshold for total intensity (mm/h) in case of drizzle
 vintthres = 0.3_jprb  ! threshold for vint total (kg/m2) in case of drizzle 
 vintfrac  = 0.8_jprb  ! threshold (%) for vint_rain/vint_total in case of drizzle 

 write(*,*)'in to precipitation type, shortname= ',readkey(par_ind)%shortname

 instot(:,:) = 0._jprb
 insr(:,:) = 0._jprb
 inss(:,:) = 0._jprb
 insg(:,:) = 0._jprb

 vintr(:,:) = 0._jprb
 vints(:,:) = 0._jprb
 vintg(:,:) = 0._jprb
 vinttot(:,:) = 0._jprb

 ldrizzle(:,:) = .FALSE.
 lrain(:,:) = .FALSE.
 lsnow(:,:) = .FALSE.
 lgraupel(:,:) = .FALSE.

 !
 ! Copy surface temperature, and instantaneous precipitation intensities
 ! Rescale intensities kg/m2/s --> kg/m2/h (mm/h)
 !

 key%shortname = 't'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
 key%tri       = 0
 CALL soft_check_key(key,readkey,nreadkey)
 ts = allfld(:,:,key%pos)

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
 ! Get vertical column values (kg/m2) for each precipitating hydrometeor
 !

 CALL get_column_integral(gid,'rain',nreadkey,readkey,geo,allfld,vintr)
 CALL get_column_integral(gid,'snow',nreadkey,readkey,geo,allfld,vints)
 CALL get_column_integral(gid,'grpl',nreadkey,readkey,geo,allfld,vintg)
 
 vinttot = vintr + vints + vintg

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

 WHERE(vinttot == 0._jprb)
  vinttot = -99._jprb
 ENDWHERE

 WHERE ( instot >= pthres .AND. insr/instot >= rthres ) 
  lrain = .TRUE.
 END WHERE
 WHERE ( instot >= pthres .AND. instot <= dthres .AND. & 
         vintr/vinttot >= vintfrac .AND. vinttot <= vintthres )  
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
 WHERE ( instot >= pthres .AND. insr/instot >= fthres .AND. ts < 273.15_jprb .AND. .NOT. ldrizzle ) 
  ptype = 5._jprb
 END WHERE
 WHERE ( instot >= pthres .AND. insr/instot >= fthres .AND. ts < 273.15_jprb .AND. ldrizzle ) 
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
