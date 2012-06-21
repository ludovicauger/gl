Subroutine rttov_profaux_k( &
      & addclouds,     &! in
      & nchannels,     &! in
      & nprofiles,     &! in
      & lprofiles,     &! in
      & profiles,      &! in
      & profiles_k,    &! inout
      & coef,          &! in
      & aux_prof,      &! in
      & aux_prof_k   )  ! inout 
  !
  ! Description:
  ! K of rttov_profaux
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
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       22/06/2005  initial (P Brunel)
  !                        based on version 1.0 (07/10/04) of AD code
  !  1.1       12/02/2007  Removed polarisation index (R Saunders)
  !  1.2       04/02/2008 lgradp option for TL/AD of pressure levels (N Bormann)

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
  Logical,               Intent(in)    :: addclouds
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices

  Type(profile_Type),    Target, Intent(in)     :: profiles(nprofiles)
  Type(profile_Type),    Target, Intent(inout)  :: profiles_k(nchannels)
  Type(profile_aux),     Target, Intent(in)     :: aux_prof(nprofiles)
  Type(profile_aux),     Target, Intent(inout)  :: aux_prof_k(nchannels)
  Type(rttov_coef),              Intent(in)     :: coef

!INTF

  !local variables:
  Type(profile_Type),  Pointer  :: prof
  Type(profile_Type),  Pointer  :: prof_k
  Type(profile_aux) ,  Pointer  :: aux
  Type(profile_aux) ,  Pointer  :: aux_k

  Real(Kind=jprb) :: dp(profiles(1) % nlevels)
  Real(Kind=jprb) :: dp_k(profiles(1) % nlevels)

  Integer(Kind=jpim) :: lev
  Integer(Kind=jpim) :: i
  Integer(Kind=jpim) :: j

  Real(Kind=jprb)    :: v            ! temperature ratio
  Real(Kind=jprb)    :: v_k         ! temperature ratio

  Real(Kind=jprb)                          :: amcfarq, bmcfarq, cmcfarq, zmcfarq,zmcfarq_k
  Real(Kind=jprb)                          :: zlwgkg, ziwgkg, ztempc,ztempc_k
  Real(Kind=jprb)                          :: zradipou_upp, zradipou_low
  Real(Kind=jprb)                          :: bwyser,bwyser_k, nft
  Real(Kind=jprb), Parameter               :: rtt   = 273.15_JPRB
  Real(Kind=jprb), Parameter               :: rtou_upp=-20._JPRB
  Real(Kind=jprb), Parameter               :: rtou_low=-60._JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !- End of header --------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_K',0_jpim,ZHOOK_HANDLE)
  nullify ( prof )
  nullify ( prof_k )
  nullify ( aux )
  nullify ( aux_k )

  zmcfarq_k=0._jprb
  ztempc_k =0._jprb
  bwyser_k =0._jprb

!------------------------------------------------------------
! K for ice water content into effective generalized diameter
!------------------------------------------------------------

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

     Do i = 1, nchannels
       j = lprofiles( i )

       prof   => profiles(j)
       aux    => aux_prof(j)
       prof_k => profiles_k(i)
       aux_k  => aux_prof_k(i)

      do lev=prof % nlevels,1,-1
        if(prof % cloud(6,lev)/=0._jprb)then
          if(prof % idg ==1)then

            !Scheme by Ou and Liou, 1995, Atmos. Res., 35, 127-138.

            ztempc    = prof%t(lev) - rtt

            !
            ! Take Ou-Liou scheme as being valid only between 20C and 60C
            !
            If (aux%fac3_dg(lev) < zradipou_low .or. aux%fac3_dg(lev) > zradipou_upp)then
              aux_k%dg(lev) = 0._JPRB
            else
              aux_k%fac3_dg(lev)=aux_k%fac3_dg(lev)+aux_k%dg(lev)
            endif

            aux_k%fac2_dg(lev)=aux_k%fac2_dg(lev)+2.0_JPRB*aux_k%fac3_dg(lev)

            aux_k%fac1_dg(lev)=aux_k%fac1_dg(lev)+0.388_JPRB* aux_k%fac2_dg(lev)

            aux_k%fac1_dg(lev)=aux_k%fac1_dg(lev)+aux_k%fac2_dg(lev)*0.00051_JPRB*2     * &
                                   & aux%fac1_dg(lev) 

            ztempc_k=ztempc_k+aux_k%fac1_dg(lev)                                        * &
                    & (12.42_JPRB + 2._JPRB*0.197_JPRB*ztempc+3._JPRB*0.0012_JPRB*ztempc*ztempc) 

            prof_k%t(lev)=prof_k%t(lev)+ztempc_k

            ztempc_k=0._jprb

          else if(prof % idg ==2)then

            !Scheme by Wyser et al. (see McFarquhar et al. (2003))

            bwyser    =-2.0_JPRB

            If (prof%t(lev) < 273._JPRB) Then
                 bwyser=bwyser+(0.001_JPRB*((273._JPRB-prof%t(lev))**1.5_JPRB)           * &
                        & Log10(prof%cloud(6,lev)/50._JPRB)) 
            Endif

            nft=(sqrt(3._JPRB)+4._JPRB)/(3._JPRB*sqrt(3._JPRB))

            aux_k%fac2_dg(lev)=aux_k%fac2_dg(lev)+aux_k%dg(lev)*2._JPRB*4._JPRB       * &
                                & sqrt(3._JPRB)/9._JPRB 

            aux_k%fac1_dg(lev)=aux_k%fac1_dg(lev)+aux_k%fac2_dg(lev)/nft

            bwyser_k=bwyser_k+aux_k%fac1_dg(lev)*( 203.3_JPRB + 2*bwyser*37.91_JPRB   + &
                                   & 3*bwyser*bwyser*2.3696_JPRB ) 

            If (prof%t(lev) < 273._JPRB) Then
               prof_k%t(lev)= prof_k%t(lev)-bwyser_k*0.001_JPRB*1.5_JPRB              * &
                               & ((273._JPRB-prof%t(lev))**0.5_JPRB)                       * &
                               & Log10(prof%cloud(6,lev)/50._JPRB) 

               prof_k%cloud(6,lev)=prof_k%cloud(6,lev)+bwyser_k*0.001_JPRB            * &
                               & ((273._JPRB-prof%t(lev))**1.5_JPRB)                       / &
                               & prof%cloud(6,lev) / log(10._JPRB) 


            Endif

            bwyser_k=0._JPRB

          else if(prof % idg ==3)then

            !Scheme by Boudala et al., 2002, Int. J. Climatol., 22, 1267-1284.

            ztempc   =prof%t(lev)-rtt

            prof_k%cloud(6,lev)=prof_k%cloud(6,lev)+aux_k%dg(lev)*53.005_JPRB         * &
                                 & (prof%cloud(6,lev)**(0.06_JPRB-1))                      * &
                                 & exp(0.013_JPRB*ztempc)*0.06_JPRB 

            ztempc_k=ztempc_k+aux_k%dg(lev)*53.005_JPRB                               * &
                      & ((prof%cloud(6,lev))**0.06_JPRB)*0.013_JPRB                        * &
                      & exp(0.013_JPRB*ztempc) 

            prof_k%t(lev)=prof_k%t(lev)+ztempc_k

            ztempc_k=0._JPRB

          else if(prof % idg ==4)then
            ! Scheme by McFarquhar et al. (2003)


            amcfarq=1.78449_JPRB
            bmcfarq=0.281301_JPRB
            cmcfarq=0.0177166_JPRB

            zmcfarq   = prof%cloud(6,lev)

            aux_k%fac1_dg(lev)=aux_k%fac1_dg(lev)+aux_k%dg(lev)*2.0_JPRB

            zmcfarq_k=zmcfarq_k+aux_k%fac1_dg(lev)*10.0_JPRB**(amcfarq+bmcfarq        * &
                                  & Log10(zmcfarq)+cmcfarq                                 * &
                                  & Log10(zmcfarq)*Log10(zmcfarq) )                        * &
                                  & ( bmcfarq + 2._JPRB*cmcfarq*Log10(zmcfarq) )           / &
                                  & zmcfarq 

            prof_k%cloud(6,lev)=prof_k%cloud(6,lev)+zmcfarq_k

            zmcfarq_k=0._jprb

          endif
        else
          aux_k%dg(lev)=0._jprb
        endif
      enddo
    enddo
  endif

  !-------------------------------------------------
  ! K for debye terms for pewrmittivity calculations
  !-------------------------------------------------

  Do i = 1, nchannels
     j = lprofiles( i )

     prof   => profiles(j)
     aux    => aux_prof(j)
     prof_k => profiles_k(i)
     aux_k  => aux_prof_k(i)
     if (lgradp)dp_k = 0._jprb

     If ( prof % clw_Data ) Then
        Do lev = prof % nlevels, coef % mwcldtop, -1
           v    = 300.0_JPRB  / prof % t(lev) - 1.0_JPRB

           aux_k % debye_prof(3,lev) = aux_k % debye_prof(3,lev) +&
                 & aux_k % debye_prof(4,lev) * dcoeff(7) 

           v_k = aux_k % debye_prof(3,lev) * dcoeff(5)

           aux_k % debye_prof(1,lev) = aux_k % debye_prof(1,lev)  +&
                 & aux_k % debye_prof(2,lev) * dcoeff(4) 

           v_k = v_k + aux_k % debye_prof(1,lev) *&
                 & (- dcoeff(2) + 2 * dcoeff(3) * v) 

           prof_k % t(lev) = prof_k % t(lev) + v_k *&
                 & (-300.0_JPRB  / prof % t(lev)**2) 

        Enddo
        !aux_k % debye_prof(:,:) = 0.
     Endif

  !-----------------------------------
  ! K for cloud top and surface levels
  !-----------------------------------
  dp(1) = prof % p(1)
  dp(2:prof % nlevels) &
         & = prof % p(2:prof % nlevels) &
	 & - prof % p(1:prof % nlevels-1)

  If( coef % id_sensor /= sensor_id_mw .and. coef % id_sensor /= sensor_id_po) Then
     !nearest level above cloud top
     prof_k%cfraction = prof_k%cfraction + aux_k % cfraction

     prof_k % ctp = prof_k % ctp - aux_k % pfraction_ctp /&
            & dp(aux % nearestlev_ctp) 
     If ( lgradp ) Then
       prof_k % p(aux % nearestlev_ctp) = prof_k % p(aux % nearestlev_ctp) +&
         &  aux_k % pfraction_ctp / dp(aux % nearestlev_ctp) 

       dp_k(aux % nearestlev_ctp) = dp_k(aux % nearestlev_ctp) - &
         & (prof % p(aux % nearestlev_ctp) - prof % ctp)/ &
         & dp(aux % nearestlev_ctp)**2 * aux_k % pfraction_ctp
     EndIf
  !Else
     ! for micro waves do not consider clouds in the RTTOV basis routines
  Endif

  !nearest level above surface
  prof_k % s2m % p = prof_k % s2m % p - aux_k % pfraction_surf /&
         & dp(aux % nearestlev_surf) 
  If ( lgradp ) Then
    prof_k % p(aux % nearestlev_surf) = prof_k % p(aux % nearestlev_surf) +&
      &  aux_k % pfraction_surf / dp(aux % nearestlev_surf) 

    dp_k(aux % nearestlev_surf) = dp_k(aux % nearestlev_surf) - &
      & (prof % p(aux % nearestlev_surf) - prof % s2m % p)/ &
      & dp(aux % nearestlev_surf)**2 * aux_k % pfraction_surf

    prof_k % p(2:prof % nlevels) = prof_k % p(2:prof % nlevels) &
        + dp_k(2:prof % nlevels)
    prof_k % p(1:prof % nlevels-1) = prof_k % p(1:prof % nlevels-1) &
        - dp_k(2:prof % nlevels)
    prof_k % p(1) = prof_k % p(1) + dp_k(1)

  EndIf
  Enddo   ! Channels loop

  nullify ( prof )
  nullify ( prof_k )
  nullify ( aux )
  nullify ( aux_k )

IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_profaux_k
