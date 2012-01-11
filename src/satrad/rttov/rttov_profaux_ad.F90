Subroutine rttov_profaux_ad( &
      & addclouds, &! in
      & prof,      &! in
      & prof_ad,   &! inout
      & coef,      &! in
      & aux,       &! in
      & aux_ad)     ! inout 
  !
  ! Description:
  ! AD of rttov_profaux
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
  !  1.0    07/10/2004 Added history
  !  1.1    29/03/2005 Add end of header comment (J. Cameron)
  !  1.2    04/02/2008 lgradp option for TL/AD of pressure levels (N. Bormann)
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
  Type(profile_Type),  Intent(in)   :: prof
  Type(profile_Type),  Intent(inout):: prof_ad
  Type(rttov_coef)  ,  Intent(in)   :: coef
  Type(profile_aux) ,  Intent(in)   :: aux
  Type(profile_aux) ,  Intent(inout):: aux_ad

!INTF

  ! local
  Integer(Kind=jpim) :: lev
  Real(Kind=jprb)    :: dp(prof % nlevels)
  Real(Kind=jprb)    :: dp_ad(prof % nlevels)
  Real(Kind=jprb)    :: v            ! temperature ratio
  Real(Kind=jprb)    :: v_ad         ! temperature ratio

  Real(Kind=jprb)                          :: amcfarq, bmcfarq, cmcfarq, zmcfarq,zmcfarq_ad
  Real(Kind=jprb)                          :: zlwgkg, ziwgkg, ztempc,ztempc_ad
  Real(Kind=jprb)                          :: zradipou_upp, zradipou_low
  Real(Kind=jprb)                          :: bwyser,bwyser_ad, nft
  Real(Kind=jprb), Parameter               :: rtt   = 273.15_JPRB
  Real(Kind=jprb), Parameter               :: rtou_upp=-20._JPRB
  Real(Kind=jprb), Parameter               :: rtou_low=-60._JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_AD',0_jpim,ZHOOK_HANDLE)
  zmcfarq_ad=0._jprb
  ztempc_ad =0._jprb
  bwyser_ad =0._jprb
  dp_ad = 0._jprb

!-----------------------------------------------------------------------------------------
! AD for ice water content into effective generalized diameter
!-----------------------------------------------------------------------------------------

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

    do lev=prof % nlevels,1,-1
      if(prof % cloud(6,lev)/=0._jprb)then
        if(prof % idg ==1)then

          !Scheme by Ou and Liou, 1995, Atmos. Res., 35, 127-138.

          ztempc    = prof%t(lev) - rtt

          !
          ! Take Ou-Liou scheme as being valid only between 20C and 60C
          !
          If (aux%fac3_dg(lev) < zradipou_low .or. aux%fac3_dg(lev) > zradipou_upp)then
            aux_ad%dg(lev) = 0._JPRB
          else
            aux_ad%fac3_dg(lev)=aux_ad%fac3_dg(lev)+aux_ad%dg(lev)
          endif

          aux_ad%fac2_dg(lev)=aux_ad%fac2_dg(lev)+2.0_JPRB*aux_ad%fac3_dg(lev)

          aux_ad%fac1_dg(lev)=aux_ad%fac1_dg(lev)+0.388_JPRB* aux_ad%fac2_dg(lev)

          aux_ad%fac1_dg(lev)=aux_ad%fac1_dg(lev)+aux_ad%fac2_dg(lev)*0.00051_JPRB*2     * &
                                   & aux%fac1_dg(lev) 

          ztempc_ad=ztempc_ad+aux_ad%fac1_dg(lev)                                        * &
                  & (12.42_JPRB + 2._JPRB*0.197_JPRB*ztempc+3._JPRB*0.0012_JPRB*ztempc*ztempc) 

          prof_ad%t(lev)=prof_ad%t(lev)+ztempc_ad

          ztempc_ad=0._jprb

        else if(prof % idg ==2)then

          !Scheme by Wyser et al. (see McFarquhar et al. (2003))

          bwyser    =-2.0_JPRB

          If (prof%t(lev) < 273._JPRB) Then
               bwyser=bwyser+(0.001_JPRB*((273._JPRB-prof%t(lev))**1.5_JPRB)           * &
                      & Log10(prof%cloud(6,lev)/50._JPRB)) 
          Endif

          nft=(sqrt(3._JPRB)+4._JPRB)/(3._JPRB*sqrt(3._JPRB))

          aux_ad%fac2_dg(lev)=aux_ad%fac2_dg(lev)+aux_ad%dg(lev)*2._JPRB*4._JPRB       * &
                              & sqrt(3._JPRB)/9._JPRB 

          aux_ad%fac1_dg(lev)=aux_ad%fac1_dg(lev)+aux_ad%fac2_dg(lev)/nft

          bwyser_ad=bwyser_ad+aux_ad%fac1_dg(lev)*( 203.3_JPRB + 2*bwyser*37.91_JPRB   + &
                                 & 3*bwyser*bwyser*2.3696_JPRB ) 

          If (prof%t(lev) < 273._JPRB) Then
             prof_ad%t(lev)= prof_ad%t(lev)-bwyser_ad*0.001_JPRB*1.5_JPRB              * &
                             & ((273._JPRB-prof%t(lev))**0.5_JPRB)                       * &
                             & Log10(prof%cloud(6,lev)/50._JPRB) 

             prof_ad%cloud(6,lev)=prof_ad%cloud(6,lev)+bwyser_ad*0.001_JPRB            * &
                             & ((273._JPRB-prof%t(lev))**1.5_JPRB)                       / &
                             & prof%cloud(6,lev) / log(10._JPRB) 


          Endif

          bwyser_ad=0._JPRB

        else if(prof % idg ==3)then
          !Scheme by Boudala et al., 2002, Int. J. Climatol., 22, 1267-1284.

          ztempc   =prof%t(lev)-rtt

          prof_ad%cloud(6,lev)=prof_ad%cloud(6,lev)+aux_ad%dg(lev)*53.005_JPRB         * &
                               & (prof%cloud(6,lev)**(0.06_JPRB-1))                      * &
                               & exp(0.013_JPRB*ztempc)*0.06_JPRB 

          ztempc_ad=ztempc_ad+aux_ad%dg(lev)*53.005_JPRB                               * &
                    & ((prof%cloud(6,lev))**0.06_JPRB)*0.013_JPRB                        * &
                    & exp(0.013_JPRB*ztempc) 

          prof_ad%t(lev)=prof_ad%t(lev)+ztempc_ad

          ztempc_ad=0._JPRB

        else if(prof % idg ==4)then
          ! Scheme by McFarquhar et al. (2003)


          amcfarq=1.78449_JPRB
          bmcfarq=0.281301_JPRB
          cmcfarq=0.0177166_JPRB

          zmcfarq   = prof%cloud(6,lev)

          aux_ad%fac1_dg(lev)=aux_ad%fac1_dg(lev)+aux_ad%dg(lev)*2.0_JPRB

          zmcfarq_ad=zmcfarq_ad+aux_ad%fac1_dg(lev)*10.0_JPRB**(amcfarq+bmcfarq        * &
                                & Log10(zmcfarq)+cmcfarq                                 * &
                                & Log10(zmcfarq)*Log10(zmcfarq) )                        * &
                                & ( bmcfarq + 2._JPRB*cmcfarq*Log10(zmcfarq) )           / &
                                & zmcfarq 

          prof_ad%cloud(6,lev)=prof_ad%cloud(6,lev)+zmcfarq_ad

          zmcfarq_ad=0._jprb

        endif
      else
        aux_ad%dg(lev)=0._jprb
      endif
    enddo
  endif

  !--------------------------------------------------
  ! AD for debye terms for pewrmittivity calculations
  !--------------------------------------------------

  If ( prof % clw_Data ) Then
     Do lev = prof % nlevels, coef % mwcldtop, -1
        v    = 300.0_JPRB  / prof % t(lev) - 1.0_JPRB

        aux_ad % debye_prof(3,lev) = aux_ad % debye_prof(3,lev) +&
               & aux_ad % debye_prof(4,lev) * dcoeff(7) 

        v_ad = aux_ad % debye_prof(3,lev) * dcoeff(5)

        aux_ad % debye_prof(1,lev) = aux_ad % debye_prof(1,lev)  +&
               & aux_ad % debye_prof(2,lev) * dcoeff(4) 

        v_ad = v_ad + aux_ad % debye_prof(1,lev) *&
               & (- dcoeff(2) + 2 * dcoeff(3) * v) 

        prof_ad % t(lev) = prof_ad % t(lev) + v_ad *&
               & (-300.0_JPRB  / prof % t(lev)**2) 

     Enddo
     !aux_ad % debye_prof(:,:) = 0.
  Endif

  !-----------------------------------------
  ! AD for cloud top and surface levels
  !-----------------------------------------

  dp(1) = prof % p(1)
  dp(2:prof % nlevels) &
         & = prof % p(2:prof % nlevels) &
	 & - prof % p(1:prof % nlevels-1)

  If( coef % id_sensor /= sensor_id_mw .and. coef % id_sensor /= sensor_id_po) Then
     !nearest level above cloud top
     prof_ad%cfraction = prof_ad%cfraction + aux_ad % cfraction

     prof_ad % ctp = prof_ad % ctp - aux_ad % pfraction_ctp /&
            & dp(aux % nearestlev_ctp) 
     If ( lgradp ) Then
       prof_ad % p(aux % nearestlev_ctp) = prof_ad % p(aux % nearestlev_ctp) +&
         &  aux_ad % pfraction_ctp / dp(aux % nearestlev_ctp) 

       dp_ad(aux % nearestlev_ctp) = dp_ad(aux % nearestlev_ctp) - &
         & (prof % p(aux % nearestlev_ctp) - prof % ctp)/ &
         & dp(aux % nearestlev_ctp)**2 * aux_ad % pfraction_ctp
     EndIf
  !Else
     ! for micro waves do not consider clouds in the RTTOV basis routines
  Endif

  !nearest level above surface
  prof_ad % s2m % p = prof_ad % s2m % p - aux_ad % pfraction_surf /&
         & dp(aux % nearestlev_surf) 
  If ( lgradp ) Then
    prof_ad % p(aux % nearestlev_surf) = prof_ad % p(aux % nearestlev_surf) +&
      &  aux_ad % pfraction_surf / dp(aux % nearestlev_surf) 

    dp_ad(aux % nearestlev_surf) = dp_ad(aux % nearestlev_surf) - &
      & (prof % p(aux % nearestlev_surf) - prof % s2m % p)/ &
      & dp(aux % nearestlev_surf)**2 * aux_ad % pfraction_surf

    prof_ad % p(2:prof % nlevels) = prof_ad % p(2:prof % nlevels) &
        + dp_ad(2:prof % nlevels)
    prof_ad % p(1:prof % nlevels-1) = prof_ad % p(1:prof % nlevels-1) &
        - dp_ad(2:prof % nlevels)
    prof_ad % p(1) = prof_ad % p(1) + dp_ad(1)

  EndIf

IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_AD',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_profaux_ad
