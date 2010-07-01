!
Subroutine rttov_profaux( &
      & addclouds, &! in
      & prof,      &! in
      & coef,      &! in
      & aux)        ! inout 
  !
  ! Description:
  ! Calculates some variables related to the input profile.
  ! variables are nearest surface level, nearest cloud top level
  ! and Debye terms for MW
  ! The reason of having a separate structure for these
  ! variables is that the input profiles should be "read only"
  ! in RTTOV context.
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
  !  1.0       01/12/2002  New F90 code with structures (P Brunel A Smith)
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
        & sensor_id_po,     &! sensor id number for polarimetric
        & dcoeff             ! debye coefficients 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux 


  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Logical,             Intent(in)    :: addclouds
  Type(profile_Type),  Intent(in)    :: prof  ! profile
  Type(rttov_coef)  ,  Intent(in)    :: coef  ! coefficients
  Type(profile_aux) ,  Intent(inout) :: aux   ! auxilary profile info

!INTF

  !local
  Integer(Kind=jpim) :: lev,i
  Real(Kind=jprb)    :: dp(prof % nlevels)
  Real(Kind=jprb)    :: v    ! temperature ratio
  Real(Kind=jprb)                          :: amcfarq, bmcfarq, cmcfarq, zmcfarq
  Real(Kind=jprb)                          :: zlwgkg, ziwgkg, ztempc
  Real(Kind=jprb)                          :: zradipou_upp, zradipou_low
  Real(Kind=jprb)                          :: bwyser, nft
  Real(Kind=jprb), Parameter               :: rtt   = 273.15_JPRB
  Real(Kind=jprb), Parameter               :: rtou_upp=-20._JPRB
  Real(Kind=jprb), Parameter               :: rtou_low=-60._JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !- End of header --------------------------------------------------------

  !-----------------------------------------
  ! determine cloud top and surface levels
  !-----------------------------------------

 dp(1) = prof % p(1)
  dp(2:prof % nlevels) &
         & = prof % p(2:prof % nlevels) &
	 & - prof % p(1:prof % nlevels-1)

  !nearest level above surface
IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX',0_jpim,ZHOOK_HANDLE)
  Do lev = prof % nlevels - 1, 1, -1
     If ( prof % s2m % p >  prof % p( lev ) ) Exit
  End Do
  aux % nearestlev_surf = lev + 1
  aux % pfraction_surf  = &
       & (prof % p(aux % nearestlev_surf) - prof % s2m % p)&
        & / dp(aux % nearestlev_surf)

  If( coef % id_sensor /= sensor_id_mw .and. coef % id_sensor /= sensor_id_po ) Then
     !nearest level above cloud top
     Do lev = prof % nlevels-1, 1, -1
        If ( prof % ctp > prof % p(lev) ) Exit
     End Do
     aux % nearestlev_ctp = lev+1
     aux % pfraction_ctp  =&
           & (prof % p(aux % nearestlev_ctp) - prof % ctp)&
           & / dp(aux % nearestlev_ctp)
     aux % cfraction = prof%cfraction
  Else
     ! for micro waves do not consider clouds in the RTTOV basis routines
     aux % nearestlev_ctp = prof % nlevels-1
     aux % pfraction_ctp  = 0._JPRB
     aux % cfraction      = 0._JPRB

    !---------------------------------------------
    ! debye terms for pewrmittivity calculations
    !---------------------------------------------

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
          v = 300.0_JPRB / prof % t(lev) - 1.0_JPRB
          aux % debye_prof(1,lev) = dcoeff(1) - dcoeff(2) * v + dcoeff(3) * v*v
          aux % debye_prof(2,lev) = dcoeff(4) * aux % debye_prof(1,lev)
          aux % debye_prof(3,lev) = dcoeff(5) * v + dcoeff(6)
          aux % debye_prof(4,lev) = dcoeff(7) * aux % debye_prof(3,lev)
          aux % debye_prof(5,lev) = dcoeff(8)
       Enddo
    Endif
  Endif


!-----------------------------------------------------------------------------------------
! If ice clouds, convert ice water content into effective generalized diameter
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
 
    do lev=1,prof % nlevels
      if(prof % cloud(6,lev)/=0._jprb)then
        if(prof % idg ==1)then

          !Scheme by Ou and Liou, 1995, Atmos. Res., 35, 127-138.

          ztempc          = prof%t(lev) - rtt
          aux%fac1_dg(lev)= 326.3_JPRB + ztempc                                        * &
                            & (12.42_JPRB + ztempc*(0.197_JPRB + ztempc*0.0012_JPRB)) 
          aux%fac2_dg(lev)= -1.56_JPRB + aux%fac1_dg(lev)                              * &
                            & (0.388_JPRB + aux%fac1_dg(lev)*0.00051_JPRB) 
          aux%fac3_dg(lev)= 2.0_JPRB*aux%fac2_dg(lev)

          !
          ! Take Ou-Liou scheme as being valid only between -20C and -60C
          !
          aux%dg(lev)=max(aux%fac3_dg(lev),zradipou_low)
          aux%dg(lev)=min(aux%fac3_dg(lev),zradipou_upp)

        else if(prof % idg ==2)then

          !Scheme by Wyser et al. (see McFarquhar et al. (2003)) 

          bwyser=-2.0_JPRB

          if (prof%t(lev) < 273._JPRB)then
             bwyser = bwyser                                                           + &
                      & (0.001_JPRB*((273._JPRB-prof%t(lev))**1.5_JPRB)                  * &
                      & Log10(prof%cloud(6,lev)/50._JPRB)) 
          endif

          aux%fac1_dg(lev)=377.4_JPRB + bwyser*(203.3_JPRB + bwyser                    * &
                           & (37.91_JPRB + bwyser*2.3696_JPRB))  
          nft=(sqrt(3._JPRB)+4._JPRB)/(3._JPRB*sqrt(3._JPRB))
          aux%fac2_dg(lev) = aux%fac1_dg(lev)/nft 
          aux%dg(lev)      = 2._JPRB*4._JPRB*aux%fac2_dg(lev)*sqrt(3._JPRB)/9._JPRB 

        else if(prof % idg ==3)then

          !Scheme by Boudala et al., 2002, Int. J. Climatol., 22, 1267-1284.

          ztempc=prof%t(lev)-rtt
          aux%dg(lev)=53.005_JPRB*((prof%cloud(6,lev))**0.06_JPRB)*exp(0.013_JPRB*ztempc)

        else if(prof % idg ==4)then

          ! Scheme by McFarquhar et al. (2003)

          amcfarq=1.78449_JPRB
          bmcfarq=0.281301_JPRB
          cmcfarq=0.0177166_JPRB
          zmcfarq=prof%cloud(6,lev) 

          aux%fac1_dg(lev)=10.0_JPRB**(amcfarq+(bmcfarq*Log10(zmcfarq))                + &
                           & (cmcfarq*Log10(zmcfarq)*Log10(zmcfarq))) 
          aux%dg(lev)=2.0_JPRB*aux%fac1_dg(lev) 
        endif
      else
        aux%dg(lev)=0._jprb
      endif
    enddo
  endif
IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX',1_jpim,ZHOOK_HANDLE)




End Subroutine rttov_profaux
