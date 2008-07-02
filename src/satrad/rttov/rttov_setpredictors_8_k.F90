!
Subroutine rttov_setpredictors_8_k( &
      & nchannels,     &! in
      & nprofiles,     &! in
      & nlevels,       &! in
      & angles,        &! in
      & lprofiles,     &! in
      & prof,          &! in
      & prof_k,        &! inout
      & coef,          &! in
      & aux,           &! in
      & predictors,    &! in
      & predictors_k,  &! inout
      & raytracing,    &!
      & raytracing_k )  ! inout 
  ! Description
  ! RTTOV-9 Model
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2005, EUMETSAT, All Rights Reserved.
  !
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       22/06/2005  initial (P Brunel)
  !                        based on version 1.4 (29/03/05) of AD code
  !  1.1       07/12/2005  Add surface humidity (R. Saunders) 
  !  1.2       03/03/2006  Marco Matricardi (ECMWF):
  !           --           Introduced altitude dependent local zenith angle 
  !  1.3       16/08/2006  Merged with v87 Roger Saunders
  !  1.4       12/02/2007  Removed polarisation (R Saunders)
  !  1.5       14/03/2007  Corrected CO2 profile logic (R Saunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
      & gravity      ,&
      & sensor_id_mw ,&
      & use_q2m 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
      & rttov_coef     ,&
      & profile_Type   ,&
      & geometry_Type  ,&
      & profile_aux    ,&
      & predictors_Type,&
      & raytracing_type  

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels                 ! Number of levels 
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices

  Type(profile_Type), Target,   Intent(in)     :: prof(nprofiles)
  Type(profile_Type), Target,   Intent(inout)  :: prof_k(nchannels)
  Type(geometry_Type),Target,   Intent(in)     :: angles(nprofiles)
  Type(predictors_Type),Target, Intent(in)     :: predictors
  Type(predictors_Type),Target, Intent(inout)  :: predictors_k
  Type(raytracing_type),Target, Intent(in)     :: raytracing
  Type(raytracing_type),Target, Intent(inout)  :: raytracing_k
  Type(profile_aux) ,  Target,  Intent(in)     :: aux(nprofiles)    ! auxillary profiles info.
  Type(rttov_coef),    Intent(in)    :: coef

!INTF

  !local variables:
  Integer(Kind=jpim) :: level
  Integer(Kind=jpim) :: i          ! channel indice
  Integer(Kind=jpim) :: j          ! profile indice
  Integer(Kind=jpim) :: iv2, iv3

  ! user profile
  Real(Kind=Jprb) :: t(nlevels, nprofiles)
  Real(Kind=Jprb) :: w(nlevels, nprofiles)
  Real(Kind=Jprb) :: o(nlevels, nprofiles)
  Real(Kind=Jprb) :: co2(nlevels, nprofiles)

  ! reference profile
  Real(Kind=Jprb) :: tr(nlevels, nprofiles)
  Real(Kind=Jprb) :: wr(nlevels, nprofiles)
  Real(Kind=Jprb) :: or(nlevels, nprofiles)
  Real(Kind=Jprb) :: wwr(nlevels, nprofiles)

  ! user - reference
  Real(Kind=Jprb) :: dt(nlevels, nprofiles)
  Real(Kind=Jprb) :: dtabs(nlevels, nprofiles)

  ! pressure weighted
  Real(Kind=Jprb) :: tw(nlevels, nprofiles)
  Real(Kind=jprb) :: ww(nlevels, nprofiles)
  Real(Kind=jprb) :: ow(nlevels, nprofiles)

  ! intermediate variables
  Real(Kind=Jprb) :: sum1,sum2
  Real(Kind=Jprb) :: deltac(nlevels)
  Real(Kind=Jprb) :: sum2_ww(nlevels, nprofiles)
  Real(Kind=Jprb) :: sum2_wwr(nlevels, nprofiles)
  Real(Kind=Jprb) :: sum2_ow(nlevels, nprofiles)
  Real(Kind=Jprb) :: sum2_twr(nlevels, nprofiles)
  Real(Kind=Jprb) :: sum2_co2w(nlevels, nprofiles)
  Real(Kind=Jprb) :: tr_sq(nlevels, nprofiles)
  Real(Kind=Jprb) :: tr_sqrt(nlevels, nprofiles)
  Real(Kind=Jprb) :: tr_4(nlevels, nprofiles)
  Real(Kind=jprb) :: sec_wrwr(nlevels, nprofiles)
  Real(Kind=jprb) :: sec_wr(nlevels, nprofiles)

  ! K variables
  Real(Kind=Jprb) :: t_k(nlevels, nchannels)
  Real(Kind=Jprb) :: w_k(nlevels, nchannels)
  Real(Kind=Jprb) :: o_k(nlevels, nchannels)
  Real(Kind=Jprb) :: co2_k(nlevels, nchannels)

  Real(Kind=Jprb) :: tr_k(nlevels, nchannels)
  Real(Kind=Jprb) :: wr_k(nlevels, nchannels)
  Real(Kind=Jprb) :: or_k(nlevels, nchannels)
  Real(Kind=Jprb) :: wwr_k(nlevels, nchannels)
  Real(Kind=Jprb) :: co2r_k(nlevels, nchannels)
  Real(Kind=Jprb) :: twr_k(nlevels, nchannels)

  Real(Kind=Jprb) :: dt_k(nlevels, nchannels)
  Real(Kind=Jprb) :: dto_k(nlevels, nchannels)

  Real(Kind=Jprb) :: tw_k(nlevels, nchannels)
  Real(Kind=Jprb) :: ww_k(nlevels, nchannels)
  Real(Kind=Jprb) :: ow_k(nlevels, nchannels)
  Real(Kind=Jprb) :: co2w_k(nlevels, nchannels)

  Real(Kind=Jprb) :: sec_or_k(nlevels, nchannels)
  Real(Kind=Jprb) :: sec_wr_k(nlevels, nchannels)
  Real(Kind=Jprb) :: sec_wrwr_k(nlevels, nchannels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !-------------------------------------------------------------------------------
  ! Recompute Direct variables
  !-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_K',0_jpim,ZHOOK_HANDLE)
  Do j = 1, nprofiles

     !1) Profile layer quantities
     !-------------------------------------------------------------------------------
     t(1, j) = prof(j)% t(1)
     t(2 : prof(j)% nlevels, j) = ( prof(j)% t(1 : prof(j)% nlevels-1) + &
             & prof(j)% t(2 : prof(j)% nlevels  ) ) / 2._JPRB 

     w(1, j) = prof(j)% q(1)
     w(2 : prof(j)% nlevels, j) = ( prof(j)% q(1 : prof(j)% nlevels-1) + &
             & prof(j)% q(2 : prof(j)% nlevels  ) ) / 2._JPRB 
     ! include surface humidity
     If( use_q2m )Then
       iv3 = aux(j) % nearestlev_surf - 1
       iv2 = aux(j) % nearestlev_surf
       If ( iv2 <= coef % nlevels) Then
         w(iv2,j) = (prof(j)% s2m % q  + prof(j)% q(iv3)) / 2._jprb  
       Endif
     Endif
     !
     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
        o(1, j) = prof(j)% o3(1)
        o(2 : prof(j)% nlevels, j) = ( prof(j)% o3(1 : prof(j)% nlevels-1) + &
                & prof(j)% o3(2 : prof(j)% nlevels  ) ) / 2._JPRB 
     Else
        o( : , j ) = 0._JPRB
     Endif

     If ( prof(j)% co2_Data .And. coef % nco2 > 0 ) Then
        co2(1, j) = prof(j)% co2(1)
        co2(2 : prof(j)% nlevels, j) = ( prof(j)% co2(1 : prof(j)% nlevels-1) + &
                & prof(j)% co2(2 : prof(j)% nlevels  ) ) / 2._JPRB 
     Endif
     !------------------------------------------------------------------------------
     !2) calculate deviations from reference profile (layers)
     !------------------------------------------------------------------------------
     dt(:, j)  = t(:,j) - coef % tstar(:)
     dtabs(:,j) = Abs(dt(:,j))
     !------------------------------------------------------------------------------
     !3) calculate (profile / reference profile) ratios; tr wr or
     ! if no input O3 profile, set to reference value (or =1)
     !------------------------------------------------------------------------------
     tr(:,j) = t(:,j) / coef % tstar(:)
     tr_sq(:,j) = tr(:,j) * tr(:,j)
     tr_4(:,j) = tr_sq(:,j) * tr_sq(:,j)
     tr_sqrt(:,j) = Sqrt(tr(:,j))
     wr(:,j) = w(:,j) / coef % wstar(:)
     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
      or(:,j) = o(:,j) / coef % ostar(:)
     else
      or(:,j) = 1._JPRB
     endif
     !-------------------------------------------------------------------
     ! 4. calculate profile / reference profile sums: tw wwr
     !--------------------------------------------------------------------
     tw(1,j) = 0._JPRB
     Do level = 2 , prof(j)% nlevels
        tw( level, j) = tw( level-1, j) + coef % dpp( level ) * tr ( level -1, j)
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j)% nlevels
        sum1 = sum1 + coef % dpp( level ) *      w       ( level, j)  *  t ( level, j)
        sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
        sum2_wwr ( level, j) = sum2
        wwr(level, j) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j)% nlevels
        sum1 = sum1 + coef % dpp( level ) *      w       ( level, j)
        sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
        sum2_ww( level, j) = sum2
        ww(level, j )=sum1/sum2
     End Do

     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
        sum1 = 0._JPRB
        sum2 = 0._JPRB
        Do level = 1, prof(j)% nlevels
           sum1 = sum1 + coef % dpp( level ) *      o       ( level, j)
           sum2 = sum2 + coef % dpp( level ) * coef % ostar ( level )
           sum2_ow( level, j) = sum2
           ow(level, j )=sum1/sum2
        End Do
     Else
       sum2_ow( :, j) =  0._JPRB
       ow(:,j) = 1._JPRB
     Endif

     If ( prof(j)% co2_Data .And. coef % nco2 > 0 ) Then
        sum1 = 0._JPRB
        sum2 = 0._JPRB
        Do level = 1, prof(j)% nlevels
           sum1 = sum1 + coef % dpp( level ) *     co2        ( level, j)
           sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
           sum2_co2w ( level, j) = sum2
        End Do
        sum1 = 0._JPRB
        sum2 = 0._JPRB
        sum2_twr ( 1, j) =  0._JPRB
        Do level = 2, prof(j)% nlevels
           sum1 = sum1 + coef % dpp( level ) *     t        ( level-1, j)
           sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level-1 )
           sum2_twr ( level, j) =  sum2
        End Do
     Else
       sum2_co2w(:,j) = 0._JPRB
       sum2_twr(:,j)  = 0._JPRB
     Endif

  End Do

  !-------------------------------------------------------------------------
  ! K code
  !-------------------------------------------------------------------------
  w_k(:,:)       = 0._JPRB
  wr_k(:,:)      = 0._JPRB
  ww_k(:,:)      = 0._JPRB
  wwr_k(:,:)     = 0._JPRB
  sec_wr_k(:,:)  = 0._JPRB
  sec_wrwr_k(:,:)= 0._JPRB
  dt_k(:,:)      = 0._JPRB
  t_k(:,:)       = 0._JPRB
  tr_k(:,:)      = 0._JPRB
  tw_k(:,:)      = 0._JPRB

  !5.6 CO2
  !-------
  If ( coef % nco2 > 0 ) Then
     co2r_k(:,:)    = 0._JPRB
     co2w_k(:,:)    = 0._JPRB
     twr_k(:,:)     = 0._JPRB
     co2_k(:,:)     = 0._JPRB

     Do i = 1, nchannels
        j = lprofiles( i )
        If ( prof(j)% co2_Data ) Then
         Do level = 1,prof_k(i) % nlevels
           twr_k(level,i) = twr_k(level,i)+predictors_k % co2(10,level,i)*raytracing%pathsat(level,j)*tr_sqrt(level,j)
           tr_k(level,i) = tr_k(level,i) + predictors_k % co2(10,level,i) * 0.5_JPRB * &
                 & predictors% co2(7,level,j)/tr_sqrt(level,j) 
           twr_k(level,i) = twr_k(level,i) + predictors_k % co2(9,level,i)*3 * raytracing%pathsat(level,j) * &
                 & predictors% co2(9,level,j) &
                  & /  predictors% co2(7,level,j) 
           co2w_k(level,i) = co2w_k(level,i) + 2 * raytracing%pathsat(level,j) * predictors_k % co2(8,level,i) *  &
                 & Sqrt(predictors% co2(8,level,j)) 
           twr_k(level,i)  = twr_k(level,i) + predictors_k % co2(7,level,i) * raytracing%pathsat(level,j)
           predictors_k % co2(6,level,i) = 0._JPRB
           tr_k(level,i) = tr_k(level,i) + predictors_k % co2(5,level,i)
           tr_k(level,i) = tr_k(level,i) + 2 * predictors_k % co2(4,level,i) *predictors% co2(3,level,j)
           tr_k(level,i) = tr_k(level,i) + predictors_k % co2(3,level,i) * raytracing%pathsat(level,j)
           tr_k(level,i) = tr_k(level,i) + 2 * predictors_k % co2(2,level,i) * predictors% co2(5,level,j)
           co2r_k(level,i) = co2r_k(level,i) + predictors_k % co2(1,level,i) * raytracing%pathsat(level,j)
         End Do ! levels
        Endif ! CO2 data
     End Do ! channels
  End If ! coefs CO2

  !5.5 cloud
  !---------
  If ( coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:) / (4.3429_JPRB * gravity)

     Do i = 1, nchannels
        j = lprofiles( j )
        If ( prof(j)% clw_Data ) Then
         Do level = 1,prof_k(i) % nlevels
           prof_k(i)%clw(1:prof_k(i) % nlevels-1) = prof_k(i)%clw(1:prof_k(i) % nlevels-1) +&
                 & 0.5_JPRB * predictors_k % clw(2:prof_k(i) % nlevels,i) *&
                 & deltac(2:prof_k(i) % nlevels) * angles(j)%seczen 
           predictors_k % clw(2:prof_k(i) % nlevels,i) = 0.5_JPRB*predictors_k%clw(2:prof_k(i)% nlevels,i)
           prof_k(i)%clw(:) = prof_k(i)%clw(:)  + predictors_k % clw(:,i) * deltac(:) * angles(j)%seczen
         End Do ! levels
        End If
     End Do
  End If

  !5.4 ozone
  !---------
  If ( coef % nozone > 0 ) Then
     o_k(:,:)      = 0._JPRB
     or_k(:,:)     = 0._JPRB
     wr_k(:,:)     = 0._JPRB
     ow_k(:,:)     = 0._JPRB
     dto_k(:,:)    = 0._JPRB
     sec_or_k(:,:) = 0._JPRB

     Do i = 1, nchannels
        j = lprofiles( i )
        ! One can pack all ow_k lines in one longer statement
        ! same for sec_or_k and dto_k
         Do level = 1,prof_k(i) % nlevels
          ow_k(level,i) = ow_k(level,i)+predictors_k % ozone(11,level,i)*2 * raytracing%pathsat(level,j)* &
                         & predictors% ozone(10,level,j)  
          raytracing_k%pathsat(level,i) =raytracing_k%pathsat(level,i)+predictors_k % ozone(11,level,i)*  &
                         & 2 *ow(level,j) * predictors% ozone(10,level,j)  
          ow_k(level,i) = ow_k(level,i) + predictors_k % ozone(10,level,i)*raytracing%pathsat(level,j)
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k%ozone(10,level,i)* &
                         & ow(level,j) 
          or_k(level,i)= or_k(level,i) + predictors_k % ozone(9,level,i)*SQRT(raytracing%pathsat(level,j) * &
                          & ow(level,j))*raytracing%pathsat(level,j) 
          ow_k(level,i) = ow_k(level,i) + predictors_k % ozone(9,level,i)*predictors% ozone(1,level,j)*0.5 * &
                          & raytracing%pathsat(level,j)/SQRT(raytracing%pathsat(level,j)*ow(level,j)) 
          raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(9,level,i)*  &
                          & 1.5*or(level,j) * SQRT(predictors% ozone(10,level,j)) 
          or_k(level,i)=or_k(level,i) + predictors_k % ozone(8,level,i)*predictors% ozone(10,level,j)
          ow_k(level,i)=ow_k(level,i) + predictors_k % ozone(8,level,i)*raytracing%pathsat(level,j)*or(level,j)
          raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(8,level,i)* &
                          & or(level,j)*ow(level,j) 
          or_k(level,i)=or_k(level,i) + predictors_k % ozone(7,level,i)*1.5*predictors% ozone(2,level,j) / &
                          & ow(level,j)  
          ow_k(level,i) = ow_k(level,i)  - predictors_k % ozone(7,level,i)*predictors% ozone(7,level,j)/ &
                          & ow(level,j)  
          raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(7,level,i)*   &
                            & 0.5*or(level,j)**1.5/ (raytracing%pathsat(level,j)**0.5*ow(level,j)) 
          or_k(level,i)=or_k(level,i) + predictors_k % ozone(6,level,i)*2*predictors% ozone(1,level,j)* &
                            & ow(level,j)  
          ow_k(level,i) = ow_k(level,i) + predictors_k % ozone(6,level,i)*predictors% ozone(4,level,j)/  &
                            & raytracing%pathsat(level,j) 
          raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(6,level,i)*&
                            & or(level,j)**2*ow(level,j) 
          sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(5,level,i)*0.5_JPRB * &
                   & predictors% ozone(3,level,j)/( predictors% ozone(1,level,j) *predictors% ozone(2,level,j)) 
          dto_k(level,i)=dto_k(level,i)+predictors_k % ozone(5,level,i)*predictors% ozone(2,level,j) 
          sec_or_k(level,i)=sec_or_k(level,i)+ predictors_k % ozone(4,level,i)*2*predictors% ozone(1,level,j)
          sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(3,level,i)* predictors% ozone(3,level,j)/ &
                  & predictors% ozone(1,level,j) 
          dto_k(level,i)=dto_k(level,i)+predictors_k % ozone(3,level,i)*predictors% ozone(1,level,j)
          sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(2,level,i)*0.5_JPRB/ &
                  & predictors% ozone(2,level,j) 
          sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(1,level,i)
          or_k(level,i)=or_k(level,i)+sec_or_k(level,i) *raytracing%pathsat(level,j)
          raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+sec_or_k(level,i)*or(level,j)
         End Do  ! Levels
     End Do ! channels
  Endif ! Coef O3

  !5.3 Water Vapour Continuum based on RTIASI
  !------------------------------------------
  If ( coef % nwvcont > 0 ) Then
     Do i = 1, nchannels
       j = lprofiles(i)
       Do level = 1,prof_k(i) % nlevels
        sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % wvcont(4,level,i) / tr_sq(level,j)
        tr_k(level,i) = tr_k(level,i) - 2 * predictors_k % wvcont(4,level,i)* &
              & predictors% watervapour(7,level,j) / (tr_sq(level,j) * tr(level,j)) 
        sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % wvcont(3,level,i) / tr(level,j)
        tr_k(level,i) = tr_k(level,i) - predictors_k % wvcont(3,level,i) * &
              & predictors% watervapour(7,level,j) / tr_sq(level,j) 
        sec_wrwr_k(level,i) = sec_wrwr_k(level,i) + predictors_k % wvcont(2,level,i) / tr_4(level,j)
        tr_k(level,i) = tr_k(level,i) - 4 * predictors_k % wvcont(2,level,i) * &
              & predictors% wvcont(1,level,j) / tr_4(level,j) 
        sec_wrwr_k(level,i) = sec_wrwr_k(level,i) + predictors_k % wvcont(1,level,i) / tr(level,j)
        tr_k(level,i) = tr_k(level,i) - predictors_k % wvcont(1,level,i) * &
              & predictors% wvcont(1,level,j) / tr(level,j) 
       Enddo
     End Do ! channels
  Endif ! Coefs WV Cont
  !
  !5.2 water vapour based on RTIASI
  !--------------------------------
  Do i = 1, nchannels
     j = lprofiles( i )
       Do level = 1,prof_k(i) % nlevels
        sec_wr(level,j) = raytracing%pathsat(level,j) * wr(level,j)
        sec_wrwr(level,j) = sec_wr(level,j) * wr(level,j)
        raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k%watervapour(12,level,i)* &
         & 0.5_JPRB/Sqrt(raytracing%pathsat(level,j))*(wr(level,j)**1.5_JPRB / wwr(level,j)) 
        wr_k(level,i)=wr_k(level,i)+predictors_k%watervapour(12,level,i)*sqrt(raytracing%pathsat(level,j))*&
         & 1.5_JPRB*wr(level,j)**0.5/wwr(level,j) 
        wwr_k(level,i)=wwr_k(level,i)-predictors_k%watervapour(12,level,i)*sqrt(raytracing%pathsat(level,j))*&
         & wr(level,j)**1.5/wwr(level,j)**2 
        sec_wrwr_k(level,i)=sec_wrwr_k(level,i)+predictors_k % watervapour(11,level,i)/wwr(level,j)
        wwr_k(level,i)=wwr_k(level,i)-predictors_k % watervapour(11,level,i)*sec_wrwr(level,j)/wwr(level,j)**2
        dt_k(level,i) = dt_k(level,i) + predictors_k%watervapour(10,level,i)*predictors% watervapour(5,level,j) 
        sec_wr_k(level,i) = sec_wr_k(level,i) + 0.5_JPRB * predictors_k % watervapour(10,level,i) *&
         & dt(level,j) / predictors% watervapour(5,level,j)  
        sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % watervapour(9,level,i) *  &
         & dtabs(level,j) * dt(level,j) 
        dt_k(level,i) = dt_k(level,i) + 2._JPRB * predictors_k % watervapour(9,level,i)* &
         & predictors% watervapour(7,level,j) * dtabs(level,j)  
        sec_wr_k(level,i) = sec_wr_k(level,i) + 3._JPRB * predictors_k % watervapour(8,level,i) *  &
         & predictors% watervapour(1,level,j)  
        sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % watervapour(7,level,i)
        sec_wr_k(level,i) = sec_wr_k(level,i) + 0.25_JPRB * predictors_k % watervapour(6,level,i) / &
         & predictors% watervapour(6,level,j)**3  
        sec_wr_k(level,i) = sec_wr_k(level,i) + 0.5_JPRB * predictors_k % watervapour(5,level,i) / &
         & predictors% watervapour(5,level,j)  
        dt_k(level,i) = dt_k(level,i) + predictors_k % watervapour(4,level,i) * predictors% watervapour(7,level,j) 
        sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % watervapour(4,level,i) * dt(level,j)
        ww_k(level,i)=ww_k(level,i)+predictors_k %  watervapour(3,level,i)*2 * predictors% watervapour(2,level,j)* &
         & raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % watervapour(3,level,i)*  &
         & 2*predictors% watervapour(2,level,j) *ww(level,j) 
        ww_k(level,i)=ww_k(level,i)+predictors_k % watervapour(2,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % watervapour(2,level,i)* &
         & ww(level,j) 
        sec_wr_k(level,i) = sec_wr_k(level,i) + 2._JPRB * predictors_k % watervapour(1,level,i) *  &
         & predictors% watervapour(7,level,j)  
        sec_wr_k(level,i) = sec_wr_k(level,i) + sec_wrwr_k(level,i)*wr(level,j)
        wr_k(level,i)=wr_k(level,i)+sec_wrwr_k(level,i)*predictors%watervapour(7,level,j)
        wr_k(level,i)=wr_k(level,i)+ sec_wr_k(level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+sec_wr_k(level,i)*wr(level,j)
       End Do ! levels
  End Do ! channels

  !5.1 mixed gases
  !---------------

  Do i = 1, nchannels
     j = lprofiles( i )
 ! X10
      raytracing_k % pathsat(2:prof_k(i) % nlevels, i)=raytracing_k % pathsat(2:prof_k(i) % nlevels, i)+ &
        & predictors_k % mixedgas(10,2:prof_k(i) % nlevels,i)*0.5_JPRB   *tw(2:prof_k(i) % nlevels,j)**0.25_JPRB   / &
                                           & predictors% mixedgas(9,2:prof_k(i) % nlevels,j) 
     tw_k(2:prof_k(i) % nlevels,i)=tw_k(2:prof_k(i) % nlevels,i)+predictors_k % mixedgas(10,2:prof_k(i) % nlevels,i)  * &
                  & 0.25_JPRB*predictors% mixedgas(9,2:prof_k(i) %nlevels,j)/tw(2:prof_k(i) % nlevels,j)**0.75 
  End Do

  Do i = 1, nchannels
     j = lprofiles( i )
     Do level = 1,prof_k(i) % nlevels
  ! X9
      raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(9,level,i)*&
        & 0.5_JPRB/predictors% mixedgas(9,level,j) 
  ! X8
      raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(8,level,i)*&
       & tw(level,j)/tr(level,j) 
      tw_k(level,i)=tw_k(level,i)+predictors_k % mixedgas(8,level,i)*raytracing % pathsat(level,j)/tr(level,j)
      tr_k(level,i)=tr_k(level,i)-predictors_k % mixedgas(8,level,i)*tw(level,j)*raytracing%pathsat(level,j)/ &
       & tr(level,j)**2._JPRB 
  ! X7
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k%mixedgas(7,level,i)*tw(level,j)
      tw_k(level,i)=tw_k(level,i)+predictors_k % mixedgas(7,level,i)*raytracing % pathsat(level,j)
  ! X6
      tr_k(level,i) = tr_k(level,i)+predictors_k % mixedgas(6,level,i)*2*predictors% mixedgas(5,level,j)
  ! X5
      tr_k(level,i) = tr_k(level,i)+ predictors_k % mixedgas(5,level,i) 
  ! X4
      tr_k(level,i) = tr_k(level,i)+ predictors_k % mixedgas(4,level,i)*2*predictors% mixedgas(3,level,j) 
      raytracing_k % pathsat(level,i)= raytracing_k % pathsat(level,i)+predictors_k % mixedgas(4,level,i)*  &
      & predictors% mixedgas(5,level,j)**2 
  ! X3
      tr_k(level,i) = tr_k(level,i) + predictors_k % mixedgas(3,level,i)*raytracing % pathsat(level,j)
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k%mixedgas(3,level,i)*tr(level,j)
  ! X2
     raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(2,level,i)*  &
      & 2*raytracing % pathsat(level,j) 
  ! X1
     raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(1,level,i)
    End Do ! levels
  End Do ! channels

  Do i = 1, nchannels
     j = lprofiles( i )
     !-------------------------------------------------------------------
     !   calc K of profile/reference sums
     !-------------------------------------------------------------------
     If ( prof(j)% co2_Data .And. coef % nco2 > 0 ) Then
        sum1 = 0._JPRB
        Do level = prof_k(i) % nlevels, 1 , -1
           sum1 = sum1 + co2w_k(level, i) / sum2_co2w(level, j)
           co2_k( level, i) = co2_k( level, i) + sum1 * coef % dpp( level )
        End Do
        sum1 = 0._JPRB
        Do level = prof_k(i) % nlevels , 2, -1
           sum1 = sum1 + twr_k(level,i) / sum2_twr(level,j)
           t_k( level-1, i) = t_k( level-1, i) + sum1 * coef % dpp( level )
        End Do
     Else
        t_k(:,i) = 0._JPRB
        co2_k(:,i) = 0._JPRB
     Endif
     !
     sum1 = 0._JPRB
     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
        Do level = prof_k(i) % nlevels, 1, -1
           sum1 = sum1 + ow_k ( level, i) / sum2_ow(level, j)
           o_k( level, i) = o_k( level, i) + sum1 * coef % dpp( level )
        End Do
     Else
        o_k(:,i) = 0._JPRB
     Endif
     !
     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1, -1
        sum1 = sum1 + wwr_k ( level, i) / sum2_wwr(level, j)
        w_k( level, i) = w_k( level, i) + sum1 * coef % dpp( level ) * t( level, j)
        t_k( level, i) = t_k( level, i) + sum1 * coef % dpp( level ) * w( level, j)
     End Do
     !
     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1, -1
        sum1 = sum1 + ww_k ( level, i) / sum2_ww(level, j)
        w_k( level, i) = w_k( level, i) + sum1 * coef % dpp( level )
     End Do

     Do level = prof_k(i) % nlevels, 2, -1
        tw_k( level-1, i) = tw_k( level-1, i) + tw_k( level, i)
        tr_k( level-1, i) = tr_k( level-1, i) + tw_k( level, i) *&
              & coef % dpp( level ) 
     End Do
     !-------------------------------------------------------------------
     !   calc adjoint of profile deviations
     !-------------------------------------------------------------------
     If ( prof(j)% co2_Data .And. coef % nco2 > 0 ) Then
        co2_k(:,i) = co2_k(:,i) + co2r_k(:,i) / coef % co2star(:)
     Endif

     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
        o_k(:,i) = o_k(:,i) + or_k(:,i) / coef % ostar(:)
     Endif

     w_k(:,i) = w_k(:,i) + wr_k(:,i) / coef % wstar(:)

     t_k(:,i) = t_k(:,i) + tr_k(:,i) / coef % tstar(:)


     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
        t_k(:,i) = t_k(:,i) + dto_k(:,i)
     Endif

     t_k(:,i) = t_k(:,i) + dt_k(:,i)
     !-------------------------------------------------------------------
     !   calc adjoint of profile layer means
     !-------------------------------------------------------------------
     If ( prof(j)% co2_Data .And. coef % nco2 > 0 ) Then
        prof_k(i) % co2(1 : prof_k(i) % nlevels-1) = prof_k(i) % co2(1 : prof_k(i) % nlevels-1) +&
              & 0.5_JPRB *co2_k(2 : prof_k(i) % nlevels, i) 
        prof_k(i) % co2(2 : prof_k(i) % nlevels)   = prof_k(i) % co2(2 : prof_k(i) % nlevels) +&
              & 0.5_JPRB *co2_k(2 : prof_k(i) % nlevels, i) 
        prof_k(i) % co2(1) = prof_k(i) % co2(1) + co2_k(1,i)
     Endif

     If ( prof(j)% ozone_Data .And. coef % nozone > 0 ) Then
        prof_k(i) % o3(1 : prof_k(i) % nlevels-1) = prof_k(i) % o3(1 : prof_k(i) % nlevels-1) +&
              & 0.5_JPRB *o_k(2 : prof_k(i) % nlevels, i) 
        prof_k(i) % o3(2 : prof_k(i) % nlevels)   = prof_k(i) % o3(2 : prof_k(i) % nlevels) +&
              & 0.5_JPRB *o_k(2 : prof_k(i) % nlevels, i) 
        prof_k(i) % o3(1) = prof_k(i) % o3(1) + o_k(1,i)
     Endif

     ! include K surface humidity
     If ( use_q2m )Then
       prof_k(i) % s2m % q = prof_k(i) % s2m % q + 0.5_JPRB *w_k(iv2,i)
       prof_k(i) % q(iv3) = prof_k(i) % q(iv3) + 0.5_JPRB *w_k(iv2,i)
       prof_k(i) % q(1 : iv3-1) = prof_k(i) % q(1 : iv3-1) +&
           & 0.5_JPRB *w_k(2 : iv3, i) 
       prof_k(i) % q(2 : iv3)   = prof_k(i) % q(2 : iv3) +&
           & 0.5_JPRB *w_k(2 : iv3, i) 
     Else
       prof_k(i) % q(1 : prof_k(i) % nlevels-1) = prof_k(i) % q(1 : prof_k(i) % nlevels-1) +&
           & 0.5_JPRB *w_k(2 : prof_k(i) % nlevels, i) 
       prof_k(i) % q(2 : prof_k(i) % nlevels)   = prof_k(i) % q(2 : prof_k(i) % nlevels) +&
           & 0.5_JPRB *w_k(2 : prof_k(i) % nlevels, i) 
     Endif
     prof_k(i) % q(1) = prof_k(i) % q(1) + w_k(1,i)

     prof_k(i) % t(1 : prof_k(i) % nlevels-1) = prof_k(i) % t(1 : prof_k(i) % nlevels-1) +&
           & 0.5_JPRB *t_k(2 : prof_k(i) % nlevels, i) 
     prof_k(i) % t(2 : prof_k(i) % nlevels)   = prof_k(i) % t(2 : prof_k(i) % nlevels) +&
           & 0.5_JPRB *t_k(2 : prof_k(i) % nlevels, i) 
     prof_k(i) % t(1) = prof_k(i) % t(1) + t_k(1,i)

  End Do ! channels
IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_setpredictors_8_k
