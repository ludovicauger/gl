SUBROUTINE prep_visibility(par_ind,nreadkey,readkey,geo,allfld)

 !
 ! Extract data for visibility calculations
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key,maxkey

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 INTEGER(KIND=jpim) :: jk
 REAL(KIND=jprb) :: afull, bfull
 TYPE(gribkey)  :: key

 REAL(KIND=jprb) ::  &
      cw(geo%nlon,geo%nlat), &
    rain(geo%nlon,geo%nlat), &
    snow(geo%nlon,geo%nlat), &
   graup(geo%nlon,geo%nlat), &
       t(geo%nlon,geo%nlat), &
      pf(geo%nlon,geo%nlat), &
     vis(geo%nlon,geo%nlat)

 !

 write(*,*)'in to visibility, ppp= ',readkey(par_ind)%ppp

 ! 
 ! Get lowest model level parameters
 ! 

 key%ttt = 109
 key%lll = geo%nlev
 key%tri = 000

 key%ppp = 76
 CALL soft_check_key(key,readkey,nreadkey)
 cw(:,:) = allfld(:,:,key%pos)

 key%ppp = 181
 CALL soft_check_key(key,readkey,nreadkey)
 rain(:,:) = allfld(:,:,key%pos)

 key%ppp = 184
 CALL soft_check_key(key,readkey,nreadkey)
 snow(:,:) = allfld(:,:,key%pos)

 key%ppp = 201
 CALL soft_check_key(key,readkey,nreadkey)
 graup(:,:) = allfld(:,:,key%pos)

 key%ppp = 11
 CALL soft_check_key(key,readkey,nreadkey)
 t(:,:) = allfld(:,:,key%pos)

 !
 ! Copy surface pressure
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 pf = allfld(:,:,key%pos)

 jk = geo%nlev
 afull = 0.5_jprb*(glist%ahalf(jk) + glist%ahalf(jk+1))
 bfull = 0.5_jprb*(glist%bhalf(jk) + glist%bhalf(jk+1))
 pf(:,:) = afull+bfull*pf(:,:)

 CALL visibility(geo%nlon,geo%nlat, &
      cw,rain,snow,graup,t,pf,vis)

 IF(readkey(par_ind)%ppp == 20) allfld(:,:,par_ind) = vis(:,:)

 RETURN

END SUBROUTINE prep_visibility

SUBROUTINE visibility(nlon,nlat,cw,rain,snow,graup,t,pf,vis)

 ! Here the visibility is calculated from the cloud water (parameter 76),
 ! the concentration of rain water (62) and the concentration
 ! of snow (79) at  the lowest model level.
 !
 ! The formula that is used to calculate the visibility is coming from
 ! Petersen and Nielsen, 2000: Diagnosis of visibility in DMI-HIRLAM
 ! VIS (in km) = -ln(0.02)/extinction
 ! extinction = 144.7*C0.88 for cloud water (C in grams/m3)
 ! extinction = 1.1*C0.75 for rain
 ! extinction = 10.4*C0.78 for snow
 ! extinction = 2.4*C0.78 for graupel (my own invention, not present in
 ! Petersen and Nielsen, 2000, Kunkel, 1984, based on the fact
 ! that graupel falls appr. 4 times as fast as snow)
 !
 ! Here the visibility is calculated in metres, hence the multiplication
 ! with 1000.
 !
 !
 ! Original, Sander Tijm, KNMI, 2012
 ! Modifications and gl-implementation, Sami Niemela, FMI, 2012

 USE glkind, ONLY: jpim,jprb
 USE konstants, ONLY : rair

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim) :: nlon,nlat
 REAL(KIND=jprb),    INTENT(INOUT) :: &
     cw(nlon,nlat),           &
   rain(nlon,nlat),           &
   snow(nlon,nlat),           &
  graup(nlon,nlat),           &
      t(nlon,nlat),           &
     pf(nlon,nlat)

 REAL(KIND=jprb),    INTENT(OUT) :: &
    vis(nlon,nlat)

 ! Local

 REAL(KIND=jprb)    ::  ec(nlon,nlat),          &
                        er(nlon,nlat),          &
                        es(nlon,nlat),          &
                        eg(nlon,nlat)


 
 ! ---------------------------------------------------------------------------

 !
 ! From mixing ratios (kg/kg) to g/m3
 ! 
    cw = max(cw,0._jprb)
  rain = max(rain,0._jprb)
  snow = max(snow,0._jprb)
 graup = max(graup,0._jprb)

 cw    = 1000._jprb*cw*pf/(rair*t)
 rain  = 1000._jprb*rain*pf/(rair*t)
 snow  = 1000._jprb*snow*pf/(rair*t)
 graup = 1000._jprb*graup*pf/(rair*t)

 ! 
 ! Calculate visibility (m). Contribution to extinction coefficient from
 !
 ! - cloud water
 ! - rain  
 ! - snow
 ! - graupel
 ! - "clean air" (0.013 1/km serve as safety)
 ! 

 vis(:,:) = -99._jprb

 ec(:,:) = 144.7_jprb*cw(:,:)**0.88_jprb
 er(:,:) = 1.1_jprb*rain(:,:)**0.75_jprb
 es(:,:) = 10.4_jprb*snow(:,:)**0.78_jprb
 eg(:,:) = 2.4_jprb*graup(:,:)**0.78_jprb

 vis(:,:) = -1000._jprb*log(0.02_jprb)/(ec(:,:)+er(:,:)+es(:,:)+eg(:,:)+0.013_jprb)

 RETURN

END SUBROUTINE visibility
