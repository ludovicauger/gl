!
Subroutine rttov_distribcoef_scatt_ir  (&
      & kmyproc,       &! id proc
      & kioproc,       &! proc for io
      & coef_scatt_ir)  ! inout

  ! Description:
  !
  ! Communicate the coefficient reading by proc 1 to other procs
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
  !  1.0       05/12/2007  Original
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:

  ! Imported Type Definitions:
  Use rttov_types, Only : &
       & rttov_coef_scatt_ir

  Use parkind1, Only : jpim     ,jprb
  USE MPL_MODULE, ONLY : MPL_BROADCAST
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Implicit None

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Intent(in) :: kioproc  ! processor  dedicated for io
  ! scalar arguments with intent(inout):
  Type( rttov_coef_scatt_ir),Intent (inout) :: coef_scatt_ir

!INTF

  Integer(Kind=jpim)  :: kcoef(49)
  Real(Kind=JPRB)     :: zcoef(3)
  Integer(Kind=jpim)  :: kdim,itag
  Integer(Kind=jpim)  :: i, nn
  Logical             :: lallo

  ! Functions:
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  ! 0 Initialise variables
  !---------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBCOEF_SCATT_IR',0_jpim,ZHOOK_HANDLE)

  kcoef(:) = -1
  zcoef(:) = 0.0

  nn = 23

  lallo = kmyproc.ne.kioproc

  If (kmyproc == kioproc) Then
    kcoef(1)  = coef_scatt_ir % dim
    kcoef(2)  = coef_scatt_ir % fmv_aer_chn
    kcoef(3)  = coef_scatt_ir % fmv_wcl_chn
    kcoef(4)  = coef_scatt_ir % fmv_icl_chn
    kcoef(5)  = coef_scatt_ir % fmv_aer_pha_chn
    kcoef(6)  = coef_scatt_ir % fmv_wcl_pha_chn
    kcoef(7)  = coef_scatt_ir % fmv_icl_pha_chn
    kcoef(8)  = coef_scatt_ir % fmv_aer_sun_chn
    kcoef(9)  = coef_scatt_ir % fmv_wcl_sun_chn
    kcoef(10) = coef_scatt_ir % fmv_icl_sun_chn
    kcoef(11) = coef_scatt_ir % fmv_aer_comp
    kcoef(12) = coef_scatt_ir % fmv_wcl_comp
    kcoef(13) = coef_scatt_ir % fmv_icl_comp
    kcoef(14) = coef_scatt_ir % fmv_icl_ishp
    kcoef(15) = coef_scatt_ir % fmv_aer_pha_ioff
    kcoef(16) = coef_scatt_ir % fmv_wcl_pha_ioff
    kcoef(17) = coef_scatt_ir % fmv_icl_pha_ioff
    kcoef(18) = coef_scatt_ir % fmv_aer_ph
    kcoef(19) = coef_scatt_ir % fmv_wcl_ph
    kcoef(20) = coef_scatt_ir % fmv_icl_ph
    kcoef(21) = coef_scatt_ir % icl_nabs
    kcoef(22) = coef_scatt_ir % icl_nsca
    kcoef(23) = coef_scatt_ir % icl_nbpr

    ! Integer arrays
    If (Associated( coef_scatt_ir % fmv_aer_rh ))      kcoef(nn+1) = Size(coef_scatt_ir % fmv_aer_rh)
    If (Associated( coef_scatt_ir % fmv_wcl_rh ))      kcoef(nn+2) = Size(coef_scatt_ir % fmv_wcl_rh)
    If (Associated( coef_scatt_ir % ifmv_aer_ph_val )) kcoef(nn+3) = Size(coef_scatt_ir % ifmv_aer_ph_val)
    If (Associated( coef_scatt_ir % ifmv_wcl_ph_val )) kcoef(nn+4) = Size(coef_scatt_ir % ifmv_wcl_ph_val)
    If (Associated( coef_scatt_ir % ifmv_icl_ph_val )) kcoef(nn+5) = Size(coef_scatt_ir % ifmv_icl_ph_val)
    If (Associated( coef_scatt_ir % channels_solar ))  kcoef(nn+6) = Size(coef_scatt_ir % channels_solar)

    ! Real arrays
    If (Associated( coef_scatt_ir % fmv_aer_ph_val ))     kcoef(nn+7)  = Size(coef_scatt_ir % fmv_aer_ph_val)
    If (Associated( coef_scatt_ir % fmv_wcl_ph_val ))     kcoef(nn+8)  = Size(coef_scatt_ir % fmv_wcl_ph_val)
    If (Associated( coef_scatt_ir % fmv_icl_ph_val ))     kcoef(nn+9)  = Size(coef_scatt_ir % fmv_icl_ph_val)
    If (Associated( coef_scatt_ir % fmv_aer_ph_val_cos )) kcoef(nn+10) = Size(coef_scatt_ir % fmv_aer_ph_val_cos)
    If (Associated( coef_scatt_ir % fmv_wcl_ph_val_cos )) kcoef(nn+11) = Size(coef_scatt_ir % fmv_wcl_ph_val_cos)
    If (Associated( coef_scatt_ir % fmv_icl_ph_val_cos )) kcoef(nn+12) = Size(coef_scatt_ir % fmv_icl_ph_val_cos)
    If (Associated( coef_scatt_ir % fmv_icl_dg )) Then
      kcoef(nn+13) = Size(coef_scatt_ir % fmv_icl_dg, Dim=1)
      kcoef(nn+14) = Size(coef_scatt_ir % fmv_icl_dg, Dim=2)
    End If
    If (Associated( coef_scatt_ir % confac ))             kcoef(nn+15) = Size(coef_scatt_ir % confac)
    If (Associated( coef_scatt_ir % fmv_aer_rh_val ))     kcoef(nn+16) = Size(coef_scatt_ir % fmv_aer_rh_val)
    If (Associated( coef_scatt_ir % fmv_wcl_rh_val ))     kcoef(nn+17) = Size(coef_scatt_ir % fmv_wcl_rh_val)
    If (Associated( coef_scatt_ir % abs )) Then
      kcoef(nn+18) = Size(coef_scatt_ir % abs, Dim=1) 
      kcoef(nn+19) = Size(coef_scatt_ir % abs, Dim=2)
    End If
    If (Associated( coef_scatt_ir % sca )) Then
      kcoef(nn+20) = Size(coef_scatt_ir % sca, Dim=1)
      kcoef(nn+21) = Size(coef_scatt_ir % sca, Dim=2)
    End If
    If (Associated( coef_scatt_ir % bpr )) Then
      kcoef(nn+22) = Size(coef_scatt_ir % bpr, Dim=1)
      kcoef(nn+23) = Size(coef_scatt_ir % bpr, Dim=2)
    End If
    If (Associated( coef_scatt_ir % pha )) Then
      kcoef(nn+24) = Size(coef_scatt_ir % pha, Dim=1)
      kcoef(nn+25) = Size(coef_scatt_ir % pha, Dim=2)
      kcoef(nn+26) = Size(coef_scatt_ir % pha, Dim=3)
    End If

    zcoef(1)  = coef_scatt_ir % fmv_wcl_ph_val_min
    zcoef(2)  = coef_scatt_ir % fmv_aer_ph_val_min
    zcoef(3)  = coef_scatt_ir % fmv_icl_ph_val_min

  End If

  itag=8000
#ifdef _RTTOV_DO_DISTRIBCOEF
  Call MPL_BROADCAST(kcoef(1:Size(kcoef)),KROOT=kioproc,KTAG=ITAG+1, &
    & CDSTRING='rttov_distribcoef_scatt_ir:')
  Call MPL_BROADCAST(zcoef(1:Size(zcoef)),KROOT=kioproc,KTAG=ITAG+2, &
    & CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  itag = itag + 2

  If (kmyproc.ne.kioproc) Then
    coef_scatt_ir % dim              = kcoef(1)
    coef_scatt_ir % fmv_aer_chn      = kcoef(2)
    coef_scatt_ir % fmv_wcl_chn      = kcoef(3)
    coef_scatt_ir % fmv_icl_chn      = kcoef(4)
    coef_scatt_ir % fmv_aer_pha_chn  = kcoef(5)
    coef_scatt_ir % fmv_wcl_pha_chn  = kcoef(6)
    coef_scatt_ir % fmv_icl_pha_chn  = kcoef(7)
    coef_scatt_ir % fmv_aer_sun_chn  = kcoef(8)
    coef_scatt_ir % fmv_wcl_sun_chn  = kcoef(9) 
    coef_scatt_ir % fmv_icl_sun_chn  = kcoef(10)
    coef_scatt_ir % fmv_aer_comp     = kcoef(11)
    coef_scatt_ir % fmv_wcl_comp     = kcoef(12)
    coef_scatt_ir % fmv_icl_comp     = kcoef(13)
    coef_scatt_ir % fmv_icl_ishp     = kcoef(14)
    coef_scatt_ir % fmv_aer_pha_ioff = kcoef(15)
    coef_scatt_ir % fmv_wcl_pha_ioff = kcoef(16)
    coef_scatt_ir % fmv_icl_pha_ioff = kcoef(17)
    coef_scatt_ir % fmv_aer_ph       = kcoef(18)
    coef_scatt_ir % fmv_wcl_ph       = kcoef(19)
    coef_scatt_ir % fmv_icl_ph       = kcoef(20)
    coef_scatt_ir % icl_nabs         = kcoef(21)
    coef_scatt_ir % icl_nsca         = kcoef(22)
    coef_scatt_ir % icl_nbpr         = kcoef(23)

    coef_scatt_ir % fmv_wcl_ph_val_min = zcoef(1)
    coef_scatt_ir % fmv_aer_ph_val_min = zcoef(2)
    coef_scatt_ir % fmv_icl_ph_val_min = zcoef(3)
  End If

  If( kcoef(nn+1) >= 0 ) Then
    kdim = kcoef(nn+1)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_aer_rh)) Deallocate(coef_scatt_ir % fmv_aer_rh)
       Allocate(coef_scatt_ir % fmv_aer_rh ( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_aer_rh(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+1,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+2) >= 0 ) Then
    kdim = kcoef(nn+2)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_wcl_rh)) Deallocate(coef_scatt_ir % fmv_wcl_rh)
       Allocate(coef_scatt_ir % fmv_wcl_rh ( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_wcl_rh(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+2,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+3) >= 0 ) Then
    kdim = kcoef(nn+3)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_aer_ph_val)) Deallocate(coef_scatt_ir % fmv_aer_ph_val)
       Allocate(coef_scatt_ir % fmv_aer_ph_val ( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_aer_ph_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+3,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+4) >= 0 ) Then
    kdim = kcoef(nn+4)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_wcl_ph_val)) Deallocate(coef_scatt_ir % fmv_wcl_ph_val)
       Allocate(coef_scatt_ir % fmv_wcl_ph_val ( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_wcl_ph_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+4,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+5) >= 0 ) Then
    kdim = kcoef(nn+5)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_icl_ph_val)) Deallocate(coef_scatt_ir % fmv_icl_ph_val)
       Allocate(coef_scatt_ir % fmv_icl_ph_val ( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_icl_ph_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+5,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+6) >= 0 ) Then
    kdim = kcoef(nn+6)
    If (lallo) then
       If(Associated(coef_scatt_ir % channels_solar)) Deallocate(coef_scatt_ir % channels_solar)
       Allocate(coef_scatt_ir % channels_solar ( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % channels_solar(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+6,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+7) >= 0 ) Then
    kdim = kcoef(nn+7)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_aer_ph_val )) Deallocate(coef_scatt_ir % fmv_aer_ph_val)
       Allocate(coef_scatt_ir % fmv_aer_ph_val( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_aer_ph_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+7,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+8) >= 0 ) Then
    kdim = kcoef(nn+8)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_wcl_ph_val)) Deallocate(coef_scatt_ir % fmv_wcl_ph_val)
       Allocate(coef_scatt_ir % fmv_wcl_ph_val( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_wcl_ph_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+8,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+9) >= 0 ) Then
    kdim = kcoef(nn+9)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_icl_ph_val)) Deallocate(coef_scatt_ir % fmv_icl_ph_val)
       Allocate(coef_scatt_ir % fmv_icl_ph_val( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_icl_ph_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+9,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+10) >= 0 ) Then
    kdim = kcoef(nn+10)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_aer_ph_val_cos )) Deallocate(coef_scatt_ir % fmv_aer_ph_val_cos)
       Allocate(coef_scatt_ir % fmv_aer_ph_val_cos( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_aer_ph_val_cos(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+10,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+11) >= 0 ) Then
    kdim = kcoef(nn+11)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_wcl_ph_val_cos )) Deallocate(coef_scatt_ir % fmv_wcl_ph_val_cos)
       Allocate(coef_scatt_ir % fmv_wcl_ph_val_cos( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_wcl_ph_val_cos(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+11,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+12) >= 0 ) Then
    kdim = kcoef(nn+12)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_icl_ph_val_cos )) Deallocate(coef_scatt_ir % fmv_icl_ph_val_cos)
       Allocate(coef_scatt_ir % fmv_icl_ph_val_cos( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_icl_ph_val_cos(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+12,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+13) >= 0 ) Then
    kdim = kcoef(nn+13) * kcoef(nn+14)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_icl_dg)) Deallocate(coef_scatt_ir % fmv_icl_dg)
       Allocate(coef_scatt_ir % fmv_icl_dg(kcoef(nn+13),kcoef(nn+14)))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST( &
    & coef_scatt_ir % fmv_icl_dg(1:kcoef(nn+13),1:kcoef(nn+14)), &
    & KROOT=kioproc,KTAG=ITAG+13,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+15) >= 0 ) Then
    kdim = kcoef(nn+15)
    If (lallo) then
       If(Associated(coef_scatt_ir % confac)) Deallocate(coef_scatt_ir % confac)
       Allocate(coef_scatt_ir % confac( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % confac(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+15,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+16) >= 0 ) Then
    kdim = kcoef(nn+16)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_aer_rh_val)) Deallocate(coef_scatt_ir % fmv_aer_rh_val)
       Allocate(coef_scatt_ir % fmv_aer_rh_val( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_aer_rh_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+16,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+17) >= 0 ) Then
    kdim = kcoef(nn+17)
    If (lallo) then
       If(Associated(coef_scatt_ir % fmv_wcl_rh_val)) Deallocate(coef_scatt_ir % fmv_wcl_rh_val)
       Allocate(coef_scatt_ir % fmv_wcl_rh_val( kdim ))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST(coef_scatt_ir % fmv_wcl_rh_val(1:kdim), &
    & KROOT=kioproc,KTAG=ITAG+17,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+18) >= 0 ) Then
    kdim =  kcoef(nn+18) * kcoef(nn+19)
    If (lallo) then
       If(Associated(coef_scatt_ir % abs )) Deallocate(coef_scatt_ir % abs )
       Allocate(coef_scatt_ir % abs ( kcoef(nn+18),kcoef(nn+19)))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST( &
    & coef_scatt_ir % abs(1:kcoef(nn+18),1:kcoef(nn+19)), &
    & KROOT=kioproc,KTAG=ITAG+18,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+20) >= 0 ) Then
    kdim =  kcoef(nn+20) * kcoef(nn+21)
    If (lallo) then
       If(Associated(coef_scatt_ir % sca )) Deallocate(coef_scatt_ir % sca )
       Allocate(coef_scatt_ir % sca ( kcoef(nn+20),kcoef(nn+21)))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST( &
    & coef_scatt_ir % sca(1:kcoef(nn+20),1:kcoef(nn+21)), &
    & KROOT=kioproc,KTAG=ITAG+20,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+22) >= 0 ) Then
    kdim =  kcoef(nn+22) * kcoef(nn+23)
    If (lallo) then
       If(Associated(coef_scatt_ir % bpr )) Deallocate(coef_scatt_ir % bpr )
       Allocate(coef_scatt_ir % bpr ( kcoef(nn+22),kcoef(nn+23)))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST( &
    & coef_scatt_ir % bpr(1:kcoef(nn+22),1:kcoef(nn+23)), &
    & KROOT=kioproc,KTAG=ITAG+22,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  If( kcoef(nn+24) >= 0 ) Then
    kdim =  kcoef(nn+24) * kcoef(nn+25) * kcoef(nn+26)
    If (lallo) then
       If(Associated(coef_scatt_ir % pha )) Deallocate(coef_scatt_ir % pha )
       Allocate(coef_scatt_ir % pha ( kcoef(nn+24),kcoef(nn+25),kcoef(nn+26)))
    endif
#ifdef _RTTOV_DO_DISTRIBCOEF
    Call MPL_BROADCAST( &
    & coef_scatt_ir % pha(1: kcoef(nn+24),1:kcoef(nn+25),1:kcoef(nn+26)), &
    & KROOT=kioproc,KTAG=ITAG+23,CDSTRING='rttov_distribcoef_scatt_ir:')
#endif
  End If

  IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBCOEF_SCATT_IR',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_distribcoef_scatt_ir
