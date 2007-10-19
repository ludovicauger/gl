!
Subroutine rttov_integrate_skin( &
     & addcloud,      &! in
     & addcosmic,     &! in
     & nfrequencies,  &! in
     & nchannels,     &! in
     & nbtout,        &! in
     & nprofiles,     &! in
     & angles,        &! in
     & channels,      &! in
     & polarisations, &! in
     & lprofiles,     &! in
     & emissivity,    &! in
     & reflectivity,  &! in
     & transmission,  &! in
     & profiles,      &! in
     & aux_prof,      &! in
     & coef,          &! in
     & rad,           &! inout
     & auxrad,        &! inout 
     & pcopy_var        ) ! inout 
  ! Description:
  ! To perform integration of radiative transfer equation
  ! in rttov suite, calculating radiances and brightness temperature.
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
  ! Eyre J.R. 1991 A fast radiative transfer model for satellite sounding 
  ! systems.  ECMWF Research Dept. Tech. Memo. 176 (available from the 
  ! librarian at ECMWF).
  !
  ! Saunders R.W., M. Matricardi and P. Brunel 1999 An Improved Fast Radiative 
  ! Transfer Model for Assimilation of Satellite Radiance Observations. 
  ! QJRMS, 125, 1407-1425. 
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !          25/06/91.    Original code.  J.R.EYRE    *ECMWF* 
  !          21/08/00.    Emissivity and reflectivity handled separately. Steve English  
  !          31/01/01.    More cloud computations. F. Chevallier
  !          23/03/01     New coef. format, new channel numbers (P. Brunel)
  !          31/01/01.    More cloud computations. F. Chevallier
  !          28/09/01     Cosmic background temp added G.Deblonde
  !          18/01/2002   Thread safe (D.Salmond)
  !  1.0     01/12/2002   New F90 code with structures (P Brunel A Smith) 
  !  1.1     02/01/2003   Added comments (R Saunders)
  !  1.2     06/05/2003   Init rad%downcld to 0 in section 1 (P  Brunel)
  !  1.3     26/09/2003   Modified to allow for multiple polarisations (S English)
  !          03/09/2004   Mods. for Vectorisation (D Salmond ECMWF & B Carruthers, Cray)
  !          09/05/2007    the code has been adapted to estimate the land emissivity at microwave frequencies (F. Karbou , N. Bormann)
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_const, only :   &
       & sensor_id_mw,&
       & inst_id_amsua
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
       
  Use rttov_types, Only : &
       & rttov_coef     ,&
       & geometry_Type  ,&
       & profile_Type   ,&
       & profile_aux    ,&
       & transmission_Type  ,&
       & radiance_Type  ,&
       & radiance_aux 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_calcbt.h"
#include "rttov_calcrad_skin.h"
#include "rttov_calcbt_skin.h"

  !subroutine arguments:
  Logical,             Intent(in)    :: addcloud    ! switch for cloud computations
  Logical,             Intent(in)    :: addcosmic   ! switch for adding cosmic background
  Integer(Kind=jpim),  Intent(in)    :: nbtout          ! Number of BTs returned 
  Integer(Kind=jpim),  Intent(in)    :: nfrequencies            ! Number of frequencies
  Integer(Kind=jpim),  Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),  Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),  Intent(in)    :: channels(nfrequencies)     ! Channel indices
  Integer(Kind=jpim),  Intent(in)    :: polarisations(nchannels,3) ! Channel indices
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nfrequencies)    ! Profiles indices
  Real(Kind=jprb),     Intent(in)    :: emissivity(nchannels)   ! surface emmissivity 
  Real(Kind=jprb),     Intent(in)    :: reflectivity(nchannels) ! surface reflectivity 
  Real(Kind=jprb),     Intent(inout)    :: pcopy_var(nchannels,20) ! surface reflectivity 
  Type(geometry_Type), Intent(in)    :: angles(nprofiles)  ! geometry angles
  Type(rttov_coef),    Intent(in)    :: coef                    ! Coefficients
  Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles) ! Profiles
  Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof(nprofiles) ! auxillary profiles info.
  Type(transmission_Type), Intent(in):: transmission               ! transmittances and single-layer od
  Type(radiance_Type), Intent(inout) :: rad    ! radiances (mw/cm-1/ster/sq.m) and BTs
  Type(radiance_aux),  Intent(inout) :: auxrad ! auxillary radiances 
  !

  !local constants:
  Real(Kind=jprb), Parameter :: min_tau = 1.0e-8_JPRB

  !local variables:
  Real(Kind=jprb) :: rad_tmp(nchannels, coef % nlevels)
  Real(Kind=jprb) :: meanrad_up
  Real(Kind=jprb) :: meanrad_down
  Integer(Kind=jpim) :: i,j,lev,freq,ii,indice, indicev

  Real(Kind=jprb) :: cfraction(nchannels)        ! cloud fraction
  Real(Kind=jprb) :: tb_obs(nchannels)        ! cloud fraction
  Real(Kind=jprb) :: rad_obs(nchannels)        ! cloud fraction    

  Real(Kind=jprb) :: rad_down_cloud(coef % nlevels, nchannels)  ! layer downwelling radiance
  Real(Kind=jprb) :: stype(nchannels)        ! 
  Real(Kind=jprb) :: stemp(nchannels)        ! 
  Real(Kind=jprb)    :: tsk(nchannels)
  Real(Kind=jprb)    :: tskbt(nchannels)
  Real(Kind=jprb)    :: ee,trans,rup,rdn,rtb,rts,rco,sstype
  Real(Kind=jprb)    :: ss1,ss2,ss,em1,em2,em,bats_veg,em23
  REAL(KIND=JPRB), DIMENSION(21) :: zfact31,zfact50,zfact89

  Type(profile_aux),   Pointer   :: aux ! pointer on auxillary radiances
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header ------------------------------------------------------
  ! initialise radiance structure cloud flag
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_SKIN',0,ZHOOK_HANDLE)
  rad % lcloud = addcloud

  !----------------------------
  !1. calculate layer radiances
  !----------------------------

  tsk(:)=0.0
  tskbt(:)=0.0
  ee=0.0
  trans=0.0
  rup=0.0
  rdn=0.0
  rts=0.0
  rtb=0.0
  rco=0.0
  ss1=0.0
  ss2=0.0
  ss=0.0
  em1=0.0
  em2=0.0
  em=0.0
  em23=0.0
  tb_obs(:)=0.0
  rad_obs(:)=0.0
  stype(:)=-1.0
  bats_veg=0.0

  tb_obs(:) = pcopy_var(:,1)

  Call rttov_calcrad_skin( &
       & addcosmic,    &!in
       & nchannels,    &!in
       & nfrequencies, &!in
       & nprofiles,    &!in
       & channels,     &!in
       & polarisations,&!in
       & lprofiles,    &!in
       & profiles,     &!in
       & coef,         &!in
       & auxrad%cosmic,   &!out
       & auxrad%skin,     &!out
       & auxrad%surfair,  &!out
       & auxrad%layer,    &
       & stemp,           &
       & tb_obs,          &
       & rad_obs,         &
       & stype    ) !out 

  pcopy_var(:,2)=auxrad%skin(:)
  pcopy_var(:,3)=auxrad%cosmic(:)
  pcopy_var(:,4)= rad_obs(:) 
  pcopy_var(:,5)= stype(:) 
  
  If ( addcloud ) Then
     rad_down_cloud(:,:) = 0._JPRB
     rad % downcld(:,:)  = 0._JPRB
  Endif

  !2.1 layer above top pressure level
  !----------------------------------
  auxrad%up(1,:)   = auxrad%layer(1,:) * ( 1.0_JPRB-transmission % tau_layer(1,:) )
  auxrad%down(1,:) = auxrad%up(1,:) / transmission % tau_layer(1,:)

  !-------------------------------------
  !2. calculate atmospheric contribution
  !-------------------------------------

     !2.2 layers between standard pressure levels
     !-------------------------------------------

  Do lev = 2, coef % nlevels

!dir$ concurrent
     Do i = 1, nchannels
        meanrad_up = 0.5_JPRB * ( auxrad%layer(lev,i)+auxrad%layer(lev-1,i) ) * &
             & ( transmission % tau_layer(lev-1,i) - transmission % tau_layer(lev,i) ) 
        auxrad%up(lev,i) = auxrad%up(lev-1,i) + meanrad_up

        If ( transmission % tau_layer(lev,i) > min_tau ) Then
           rad_tmp(i, lev) = meanrad_up / ( transmission % tau_layer(lev,i) * transmission % tau_layer(lev-1,i) )
        Else
           rad_tmp(i, lev) = 0.0_JPRB
        End If
        auxrad%down(lev,i) = auxrad%down(lev-1,i) + rad_tmp(i, lev)

     end do

  end do


  Do i = 1, nchannels

     freq=polarisations(i,2)
     aux  => aux_prof( lprofiles(freq) )
     cfraction(i)       = aux%cfraction

     Do lev = 2, coef % nlevels

        If ( addcloud .And. lev < aux % nearestlev_surf) Then
           Do j = 1, lev-1
              rad_down_cloud(j,i) = rad_down_cloud(j,i) + rad_tmp(i, lev)
           End Do
        End If

     End Do

  End Do

!dir$ concurrent
  Do i = 1, nchannels

     freq=polarisations(i,2)
     aux  => aux_prof( lprofiles(freq) )

     !2.3 near-surface layer
     !----------------------
     ! add upward and downward parts

     lev = aux % nearestlev_surf - 1

     If ( aux % pfraction_surf < 0.0_JPRB ) lev = lev + 1
     meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) ) * &
          & ( transmission % tau_layer(lev,i) - transmission % tau_surf(i) ) 
     If ( transmission % tau_surf(i) > min_tau ) Then
        rad_tmp(i, lev) = meanrad_up / ( transmission % tau_layer(lev,i) * transmission % tau_surf(i) )
     Else
        rad_tmp(i, lev) = 0.0_JPRB
     End If
     meanrad_down = auxrad%down(lev,i) + rad_tmp(i, lev)
     meanrad_up = auxrad%up(lev,i) + meanrad_up
     rad % clear(i) = meanrad_up + &
          & meanrad_down * reflectivity(i) * transmission % tau_surf(i) * transmission % tau_surf(i) 

     pcopy_var(i,6)= meanrad_down * transmission % tau_surf(i)
     pcopy_var(i,7)= meanrad_up 
     pcopy_var(i,8)= transmission % tau_surf(i)

     ! clear sky radiance without reflection term
     ! without surface contribution at this line
     rad % upclear(i) = meanrad_up

     ! clear sky downwelling radiance
     rad % dnclear(i) = &
          & meanrad_down * transmission % tau_surf(i) 

     ! reflected clear sky downwelling radiance
     rad % reflclear(i) = &
          & rad % dnclear(i) * ( reflectivity(i) ) * transmission % tau_surf(i)  

     auxrad%up(aux % nearestlev_surf,i) = meanrad_up

  End Do

  If ( addcloud ) Then

     Do i = 1, nchannels

        Do j = 1, lev
           rad_down_cloud(j,i) = (rad_down_cloud(j,i) + rad_tmp(i, lev)) * transmission % tau_surf(i)
        End Do

     End Do

  End If

  !-----------------------
  !3. surface contribution
  !-----------------------
  
  rad % clear(:) = rad % clear(:) +&
        & emissivity(:) * transmission % tau_surf(:) * auxrad%skin(:) 

  ! clear sky radiance without reflection term
  rad % upclear(:) = rad % upclear(:) +&
        & emissivity(:) * transmission % tau_surf(:) * auxrad%skin(:) 

  !--------------------------------
  !4. cosmic temperature correction
  !--------------------------------

  !calculate planck function corresponding to tcosmic=2.7k
  !deblonde tcosmic for microwave sensors only

  If ( addcosmic ) Then
     rad % clear(:) = rad % clear(:) + &
          & reflectivity(:) * auxrad%cosmic(:) * transmission % tau_surf(:) * transmission % tau_surf(:) 
  Endif


  !----------------------------------------
  !5. calculate cloudy (overcast) radiances
  !----------------------------------------

  !---------------
  !5.1 Upward part
  !---------------
  ! (levels, channels)
  ! overcast radiance at given cloud top 
  rad % overcast(:,:) = auxrad%up(:,:) + auxrad%layer(:,:) * transmission % tau_layer(:,:)

  Do i = 1, nchannels

     freq=polarisations(i,2)
     aux  => aux_prof( lprofiles(freq) )

     lev = aux % nearestlev_surf
     rad % overcast(lev,i) = auxrad%up(lev,i) + transmission % tau_surf(i) * auxrad%skin(i)

     !-----------------
     !5.2 Downward part
     !-----------------

     !(takes reflection and upward clear-sky transmission into account)

!     If ( addcloud ) Then
!!dir$ concurrent
!        Do j = 1,lev-1
!           If ( transmission % tau_layer(j,i) > min_tau ) &
!                !contribution to radiance of downward 
!                ! cloud emission at given cloud top  
!           & rad % downcld(j,i) = &
!                & ( rad_down_cloud(j,i) + &
!                  & auxrad%layer(j,i) * transmission % tau_surf(i)/transmission % tau_layer(j,i) ) &
!                & * transmission % tau_surf(i) * (reflectivity(i)) 
!        End Do
!        ! No specific action for transmission % tau_layer(j,i) <= min_tau or
!        ! levels between aux % nearestlev_surf and nlevels
!        ! because the array rad % downcld has already 
!        ! been init. to 0 in section 1
!     End If

     !--------------------------------------------
     !5.3 Interpolate to given cloud-top pressures
     !--------------------------------------------

     lev = aux % nearestlev_ctp
     rad%cloudy(i) = rad % overcast(lev,i) * (1.0_JPRB-aux % pfraction_ctp) + &
          & rad % overcast(lev-1,i) * (aux % pfraction_ctp) 

  End Do

  !---------------------------
  !6. calculate total radiance
  !---------------------------
  
  rad % total(:) = rad%clear(:) + cfraction(:) * ( rad%cloudy(:) - rad%clear(:) )

  If ( addcloud ) Then
     auxrad%down_cloud(:,:) = rad_down_cloud(:,:)
  End If

  !---------------------------
  !7. Surface emissivity/skin temperature calculations
  !---------------------------

  Do j=1, nchannels
     ee=emissivity(j)
     trans= pcopy_var(j,8)
     rup =  pcopy_var(j,7)
     rdn =  pcopy_var(j,6)
     rco =  pcopy_var(j,3)
     sstype = pcopy_var(j,5)
     rts  = pcopy_var(j,2)
     rtb  = pcopy_var(j,4)

     if ((trans.gt.0.5)) then 
           ss1=(rtb-((1-ee)*trans*rdn)-rup-((1-ee)*trans*trans*rco))
           ss2=ee*trans
           em1=rtb-rup-rdn*trans-(rco*trans*trans)
           em2=(rts-rdn-(rco*trans))*trans
           if (em2.ne.0) then
              em=em1/em2
           else
              em=-555.05
           endif
           if (ss2.ne.0) then
              ss=ss1/ss2
           else
              ss=-555.05
           endif
     else
       ss=-555.05
       em=-555.05
     endif
     if (em.gt.1) em=0.99
     pcopy_var(j,9)=ss
     pcopy_var(j,10)=em
     pcopy_var(j,11)=ee
     pcopy_var(j,16)=trans
  enddo

  tsk(:)=pcopy_var(:,9)

  Call rttov_calcbt_skin( &
       & nfrequencies,  &! in
       & nchannels,  &! in
       & channels,   &! in
       & polarisations, &! in
       & coef,       &! in
       & tsk,        &
       & tskbt) ! inout 
 
  do  j=1, nchannels
    if ((tskbt(j).gt.0).and.(tskbt(j).lt.360)) then
       pcopy_var(j,9)=tskbt(j)
    else
       pcopy_var(j,9)=-555.05
    endif
  enddo                                                                                                                                                     
                                                                                                       
!* =============
! calcul de dtb/dts
! dtb/dts=emissivity*transmission
! ici je récuppère Tup

 tskbt(:)=0.0
 do j=1, nchannels
    rup =  pcopy_var(j,7)
    tsk(j)=rup
 enddo
 Call rttov_calcbt_skin( &
       & nfrequencies,  &! in
       & nchannels,  &! in
       & channels,   &! in
       & polarisations, &! in
       & coef,       &! in
       & tsk,        &
       & tskbt) ! inout 
 do  j=1, nchannels
    if ((tskbt(j).ge.0).and.(tskbt(j).lt.500)) then
       pcopy_var(j,13)=tskbt(j)
    else
       pcopy_var(j,13)=-555.05
    endif
 enddo

!* =============
! calcul de dtb/demis
! dtb/demis=transmission*(Rad_ts-Raddown-Rad_cosmic*transmission)
! ici je récuppère Tdown

 tskbt(:)=0.0
 tsk(:)=0.0
 do j=1, nchannels
    rdn =  pcopy_var(j,6)
    tsk(j)=rdn
 enddo
 Call rttov_calcbt_skin( &
       & nfrequencies,  &! in
       & nchannels,  &! in
       & channels,   &! in
       & polarisations, &! in
       & coef,       &! in
       & tsk,        &
       & tskbt) ! inout 
 do  j=1, nchannels
    if ((tskbt(j).ge.0).and.(tskbt(j).lt.500)) then
       pcopy_var(j,14)=tskbt(j)
    else
       pcopy_var(j,14)=-555.05
    endif
 enddo



  !-----------------------------------------------
  !8. convert radiances to brightness temperatures
  !-----------------------------------------------

  Call rttov_calcbt( &
       & nfrequencies,  &! in
       & nchannels,  &! in
       & channels,   &! in
       & polarisations, &! in
       & coef,       &! in
       & rad        ) ! inout 
 
  !-----------------------------------------------------------
  !9. convert brightness temperatures to required polarisation
  !-----------------------------------------------------------

  If (coef % id_sensor == sensor_id_mw) Then
     Call rttov_calcpolarisation( &
        & nfrequencies,       &! in
        & nchannels,          &! in
        & nprofiles,     &! in
        & angles,      &! in
        & channels,      &! in
        & polarisations,      &! in
        & lprofiles,     &! in
        & coef,          &! in
        & rad        )      ! inout  
  Else
  rad%out       = rad%bt
        rad%out_clear = rad%bt_clear
  rad%total_out = rad%total
        rad%clear_out = rad%clear
  End If
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_SKIN',1,ZHOOK_HANDLE)

End Subroutine rttov_integrate_skin
