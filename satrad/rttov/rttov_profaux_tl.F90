Subroutine rttov_profaux_tl( &
      & addclouds, &! in
      & prof,      &! in
      & prof_tl,   &! in
      & coef,      &! in
      & aux,       &! in
      & aux_tl)     ! out 
  !
  ! Description:
  ! TL of rttov_profaux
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
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    07/10/2004  Added history
  !  1.1    29/03/2005  Add end of header comment (J. Cameron)
  !  1.2    04/02/2008  lgradp option for TL/AD of pressure levels (N. Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:

  Use rttov_const, Only : &
        & sensor_id_mw,     &! sensor id number for MW
        & sensor_id_po,     &! sensor id number for Polarimetric
        & dcoeff,           &! debye coefficients
        & lgradp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux 

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  !subroutine arguments:
  Logical,             Intent(in)    :: addclouds
  Type(profile_Type),  Intent(in)  :: prof
  Type(profile_Type),  Intent(in)  :: prof_tl
  Type(rttov_coef)  ,  Intent(in)  :: coef
  Type(profile_aux) ,  Intent(in)  :: aux
  Type(profile_aux) ,  Intent(inout) :: aux_tl

!INTF

  ! local
  Integer(Kind=jpim) :: lev
  Real(Kind=jprb)    :: dp(prof % nlevels)
  Real(Kind=jprb)    :: dp_tl(prof % nlevels)
  Real(Kind=jprb)    :: v            ! temperature ratio
  Real(Kind=jprb)    :: v_tl         ! temperature ratio
  Real(Kind=jprb)                          :: amcfarq, bmcfarq, cmcfarq, zmcfarq,zmcfarq_tl
  Real(Kind=jprb)                          :: zlwgkg, ziwgkg, ztempc,ztempc_tl
  Real(Kind=jprb)                          :: zradipou_upp, zradipou_low
  Real(Kind=jprb)                          :: bwyser,bwyser_tl, nft
  Real(Kind=jprb), Parameter               :: rtt   = 273.15_JPRB
  Real(Kind=jprb), Parameter               :: rtou_upp=-20._JPRB
  Real(Kind=jprb), Parameter               :: rtou_low=-60._JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !-----------------------------------------
  ! TL for cloud top and surface levels
  !-----------------------------------------

  dp(1) = prof % p(1)
  dp(2:prof % nlevels) &
         & = prof % p(2:prof % nlevels) &
	 & - prof % p(1:prof % nlevels-1)
  If ( lgradp  )Then
    dp_tl(1) = prof_tl % p(1)
    dp_tl(2:prof % nlevels) &
         & = prof_tl % p(2:prof % nlevels) &
	 & - prof_tl % p(1:prof % nlevels-1)
  EndIf

  !nearest level above surface
IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_TL',0_jpim,ZHOOK_HANDLE)
  If ( lgradp ) Then
    aux_tl % pfraction_surf  = &
      &    (prof_tl % p(aux % nearestlev_surf) - prof_tl % s2m % p)/&
      &    dp(aux % nearestlev_surf) &
      &   - (prof % p(aux % nearestlev_surf) - prof % s2m % p)/ &
      &    dp(aux % nearestlev_surf)**2 * dp_tl(aux % nearestlev_surf)
  Else
    aux_tl % pfraction_surf  =&
         & - prof_tl % s2m % p / dp(aux % nearestlev_surf) 
  EndIf

  If( coef % id_sensor /= sensor_id_mw .and. coef % id_sensor /= sensor_id_po ) Then
     !nearest level above cloud top
     If ( lgradp ) Then
       aux_tl % pfraction_ctp  =&
         &    (prof_tl % p(aux % nearestlev_ctp) - prof_tl % ctp)/&
         &     dp(aux % nearestlev_ctp)  &
         &     - (prof % p(aux % nearestlev_ctp) - prof % ctp)&
         & / dp(aux % nearestlev_ctp)**2 * dp_tl(aux % nearestlev_ctp)
     Else
       aux_tl % pfraction_ctp  =&
            & - prof_tl % ctp / dp(aux % nearestlev_ctp) 
     EndIf
       
     aux_tl % cfraction = prof_tl%cfraction
  Else
     ! for micro waves do not consider clouds in the RTTOV basis routines
     aux_tl % pfraction_ctp  = 0._JPRB
     aux_tl % cfraction      = 0._JPRB
  Endif

  !--------------------------------------------------
  ! TL for debye terms for pewrmittivity calculations
  !--------------------------------------------------

  ! Description:
  !   To calculate individual debye terms for temperature
  !   at each level. There are five debye terms. These
  !   will be used in fastem and opdep to calculate
  !   permittivity which is required for surface emissivity
  !   and cloud modelling
  !
  ! Method:
  !   The model is a hybrid of LIEBE MPM 1993 and the PIOM laboratory
  !   measurements reported by ELLISON et al. 1999.

  If ( prof % clw_Data ) Then
     Do lev = coef % mwcldtop, prof % nlevels
        v    = 300.0_JPRB  / prof % t(lev) - 1.0_JPRB
        v_tl = -300.0_JPRB * prof_tl % t(lev) / prof % t(lev)**2
        aux_tl % debye_prof(1,lev) = - dcoeff(2) * v_tl +&
               & 2 * dcoeff(3) * v_tl * v 
        aux_tl % debye_prof(2,lev) = dcoeff(4) * aux_tl % debye_prof(1,lev)
        aux_tl % debye_prof(3,lev) = dcoeff(5) * v_tl
        aux_tl % debye_prof(4,lev) = dcoeff(7) * aux_tl % debye_prof(3,lev)
        aux_tl % debye_prof(5,lev) = 0._JPRB
     Enddo

  Endif

!--------------------------------------------------------------
! TL for ice  water content into effective generalized diameter
!--------------------------------------------------------------


  if(addclouds)then
    ! Calculate upper and lower limits for Ou-Liou effective size
    !
    zradipou_upp=326.3_JPRB + rtou_upp*(12.42_JPRB + rtou_upp*(0.197_JPRB + rtou_upp*0.0012_JPRB))
    zradipou_low=326.3_JPRB + rtou_low*(12.42_JPRB + rtou_low*(0.197_JPRB + rtou_low*0.0012_JPRB))
    !
    ! and convert these to the "generalized" effective size used here (using McFarquhar et al 2003 equation),
    ! not forgetting the factor of 2 to convert from McFarquhar's radius to a diameter
    !
    zradipou_upp=-1.56_JPRB + zradipou_upp*(0.388_JPRB + zradipou_upp*0.00051_JPRB)
    zradipou_upp=2.0_JPRB*zradipou_upp
    zradipou_low=-1.56_JPRB + zradipou_low*(0.388_JPRB + zradipou_low*0.00051_JPRB)
    zradipou_low=2.0_JPRB*zradipou_low

    do lev=1,prof % nlevels
      if(prof % cloud(6,lev)/=0._jprb)then
        if(prof % idg ==1)then

          !Scheme by Ou and Liou, 1995, Atmos. Res., 35, 127-138.

             ztempc    = prof%t(lev) - rtt
             ztempc_tl = prof_tl%t(lev)

             aux_tl%fac1_dg(lev)= ztempc_tl                                                  * &
                & (12.42_JPRB + 2._JPRB*0.197_JPRB*ztempc+3._JPRB*0.0012_JPRB*ztempc*ztempc) 

             aux_tl%fac2_dg(lev)=0.388_JPRB*aux_tl%fac1_dg(lev) + 0.00051_JPRB*2             * &
                                 & aux%fac1_dg(lev)*aux_tl%fac1_dg(lev) 

             aux_tl%fac3_dg(lev)=2.0_JPRB*aux_tl%fac2_dg(lev)

             !
             ! Take Ou-Liou scheme as being valid only between 20C and 60C
             !
             If (aux%fac3_dg(lev) < zradipou_low .or. aux%fac3_dg(lev) > zradipou_upp)then
               aux_tl%dg(lev) = 0._JPRB
             else
               aux_tl%dg(lev) = aux_tl%fac3_dg(lev)
             endif


        else if(prof % idg ==2)then

          !Scheme by Wyser et al. (see McFarquhar et al. (2003))

             bwyser    =-2.0_JPRB
             bwyser_tl = 0._JPRB

             If (prof%t(lev) < 273._JPRB) Then
               bwyser=bwyser+(0.001_JPRB*((273._JPRB-prof%t(lev))**1.5_JPRB)           * &
                      & Log10(prof%cloud(6,lev)/50._JPRB)) 

               bwyser_tl = - 0.001_JPRB*1.5_JPRB*((273._JPRB-prof%t(lev))**0.5_JPRB)   * &
                             & prof_tl%t(lev)*Log10(prof%cloud(6,lev)/50._JPRB)          +  &
                             & 0.001_JPRB*((273._JPRB-prof%t(lev))**1.5_JPRB)            * &
                             & prof_tl%cloud(6,lev)                                      / &
                             & prof%cloud(6,lev) / log(10._JPRB) 
             Endif

             aux_tl%fac1_dg(lev)=( 203.3_JPRB + 2*bwyser*37.91_JPRB                    + &
                                 & 3*bwyser*bwyser*2.3696_JPRB ) *bwyser_tl 

             nft=(sqrt(3._JPRB)+4._JPRB)/(3._JPRB*sqrt(3._JPRB))

             aux_tl%fac2_dg(lev)=aux_tl%fac1_dg(lev)/nft

             aux_tl%dg(lev)=2._JPRB*4._JPRB*aux_tl%fac2_dg(lev)*sqrt(3._JPRB)/9._JPRB


        else if(prof % idg ==3)then

          !Scheme by Boudala et al., 2002, Int. J. Climatol., 22, 1267-1284.

             ztempc   =prof%t(lev)-rtt
             ztempc_tl=prof_tl%t(lev)

             aux_tl%dg(lev)=53.005_JPRB*0.06_JPRB*(prof%cloud(6,lev)**(0.06_JPRB-1))   * &
                            & prof_tl%cloud(6,lev)*exp(0.013_JPRB*ztempc)                + &
                            & 53.005_JPRB*((prof%cloud(6,lev))**0.06_JPRB)*0.013_JPRB    * &
                            & ztempc_tl*exp(0.013_JPRB*ztempc) 


        else if(prof % idg ==4)then

          ! Scheme by McFarquhar et al. (2003)

             amcfarq=1.78449_JPRB
             bmcfarq=0.281301_JPRB
             cmcfarq=0.0177166_JPRB

             zmcfarq   = prof%cloud(6,lev) 
             zmcfarq_tl= prof_tl%cloud(6,lev)

             aux_tl%fac1_dg(lev)= 10.0_JPRB**(amcfarq+bmcfarq*Log10(zmcfarq)+cmcfarq   * &
                                  & Log10(zmcfarq)*Log10(zmcfarq) )                      * &
                                  & ( bmcfarq + 2._JPRB*cmcfarq*Log10(zmcfarq) )         / &
                                  & zmcfarq * zmcfarq_tl 
             aux_tl%dg(lev)=2.0_JPRB*aux_tl%fac1_dg(lev)


        endif
      else
        aux_tl%dg(lev)=0._jprb
      endif
    enddo
  endif
IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_TL',1_jpim,ZHOOK_HANDLE)



End Subroutine rttov_profaux_tl
