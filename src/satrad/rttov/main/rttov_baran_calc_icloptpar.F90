! compute optical parameters for Ice cloud layer using Baran data
SUBROUTINE rttov_baran_calc_icloptpar (optp, ichn, t_in, iwc_in, abso, sca, bpr, asym)
! Description:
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
!    Copyright 2012, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0       Oct 2012    Original (P. Brunel J. Vidot
!  1.1       Mar 2013    New parameterization with 6 parameters 
!                        for absorption and scattering coefficients (J.Vidot)
!  1.2       May 2013    Add iwc and temperature test from baran database (J. Vidot)   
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
  USE rttov_types, ONLY :  &
       & rttov_optpar_ir
  USE parkind1, ONLY : jpim, jprb
!INTF_OFF 
  USE mod_rttov_baran_icldata
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_optpar_ir) ,INTENT(IN)  :: optp
  INTEGER(KIND=jpim)    ,INTENT(IN)  :: ichn
  REAL(KIND=JPRB)       ,INTENT(IN)  :: t_in
  REAL(KIND=JPRB)       ,INTENT(IN)  :: iwc_in
  REAL(KIND=JPRB)       ,INTENT(OUT) :: abso
  REAL(KIND=JPRB)       ,INTENT(OUT) :: sca
  REAL(KIND=JPRB)       ,INTENT(OUT) :: bpr
  REAL(KIND=JPRB)       ,INTENT(OUT) :: asym

!INTF_END

! Local Scalars:
  REAL(KIND=JPRB)  :: absi, absj, bpri, asymi
  REAL(KIND=JPRB)  :: scai, scaj, bprj, asymj


  REAL(KIND=JPRB)     :: dx_dwn
  REAL(KIND=JPRB)     :: liwc
  INTEGER(KIND=JPIM)  :: iwn, jwn
  REAL(KIND=JPRB)     :: iwc,t

  
!- End of header --------------------------------------------------------

! Do not need to test null values for IWC because 
! this is done in the calling surbroutine opdpscattir
!    abso = 0.0_JPRB
!    sca  = 0.0_JPRB
!    bpr  = 0.0_JPRB
!    asym = 0.0_JPRB
!
!    IF( IWC .LE. 0._JPRB ) THEN
!      RETURN
!    ENDIF

    if (iwc_in < baran_iwc_min) then
      iwc = baran_iwc_min 
    else if (iwc_in > baran_iwc_max) then
      iwc = baran_iwc_max 
    else
      iwc = iwc_in 
    endif

    if (T_in < baran_temp_min) then 
      T = baran_temp_min 
    else if (T_in > baran_temp_max) then 
      T = baran_temp_max
    else
      T = T_in 
    endif
    
    LIWC = LOG10(iwc)
    iwn = optp%optpiclb%iwn(ichn)  
    jwn = optp%optpiclb%jwn(ichn)  
    dx_dwn = optp%optpiclb%dx_dwn(ichn)  

    absi = baran_regcoef_abs(1_JPIM,iwn)    + &
         & baran_regcoef_abs(2_JPIM,iwn)*T + &
         & baran_regcoef_abs(3_JPIM,iwn)*LIWC + &
         & baran_regcoef_abs(4_JPIM,iwn)*T*T + &
         & baran_regcoef_abs(5_JPIM,iwn)*LIWC*LIWC + &
         & baran_regcoef_abs(6_JPIM,iwn)*T*LIWC
         
    absj = baran_regcoef_abs(1_JPIM,jwn)    + &
         & baran_regcoef_abs(2_JPIM,jwn)*T + &
         & baran_regcoef_abs(3_JPIM,jwn)*LIWC + &
         & baran_regcoef_abs(4_JPIM,jwn)*T*T + &
         & baran_regcoef_abs(5_JPIM,jwn)*LIWC*LIWC + &
         & baran_regcoef_abs(6_JPIM,jwn)*T*LIWC

    absi = 10**absi
    absj = 10**absj

    abso = absi + (absj - absi) * dx_dwn 

    scai = baran_regcoef_sca(1_JPIM,iwn)    + &
         & baran_regcoef_sca(2_JPIM,iwn)*T + &
         & baran_regcoef_sca(3_JPIM,iwn)*LIWC + &
         & baran_regcoef_sca(4_JPIM,iwn)*T*T + &
         & baran_regcoef_sca(5_JPIM,iwn)*LIWC*LIWC + &
         & baran_regcoef_sca(6_JPIM,iwn)*T*LIWC
         
    scaj = baran_regcoef_sca(1_JPIM,jwn)    + &
         & baran_regcoef_sca(2_JPIM,jwn)*T + &
         & baran_regcoef_sca(3_JPIM,jwn)*LIWC + &
         & baran_regcoef_sca(4_JPIM,jwn)*T*T + &
         & baran_regcoef_sca(5_JPIM,jwn)*LIWC*LIWC + &
         & baran_regcoef_sca(6_JPIM,jwn)*T*LIWC

    scai = 10**scai
    scaj = 10**scaj

    sca = scai + (scaj - scai) * dx_dwn

    bpri = baran_regcoef_bpr(1_JPIM,iwn)    + &
         & baran_regcoef_bpr(2_JPIM,iwn)*T + &
         & baran_regcoef_bpr(3_JPIM,iwn)*LIWC
    bprj = baran_regcoef_bpr(1_JPIM,jwn)    + &
         & baran_regcoef_bpr(2_JPIM,jwn)*T + &
         & baran_regcoef_bpr(3_JPIM,jwn)*LIWC

    if( bpri < baran_corcoef_bpr(1_JPIM,iwn) ) then
      bpri = ( bpri - baran_corcoef_bpr(2_JPIM,iwn) ) / baran_corcoef_bpr(3_JPIM,iwn)
    elseif( bpri > baran_corcoef_bpr(4_JPIM,iwn) ) then
      bpri = ( bpri - baran_corcoef_bpr(5_JPIM,iwn) ) / baran_corcoef_bpr(6_JPIM,iwn)
    endif
    if( bprj < baran_corcoef_bpr(1_JPIM,jwn) ) then
      bprj = ( bprj - baran_corcoef_bpr(2_JPIM,jwn) ) / baran_corcoef_bpr(3_JPIM,jwn)
    elseif( bprj > baran_corcoef_bpr(4_JPIM,jwn) ) then
      bprj = ( bprj - baran_corcoef_bpr(5_JPIM,jwn) ) / baran_corcoef_bpr(6_JPIM,jwn)
    endif

    bpr = bpri + (bprj - bpri) * dx_dwn

    asymi = baran_regcoef_asym(1_JPIM,iwn)    + &
          & baran_regcoef_asym(2_JPIM,iwn)*T + &
          & baran_regcoef_asym(3_JPIM,iwn)*LIWC
    asymj = baran_regcoef_asym(1_JPIM,jwn)    + &
          & baran_regcoef_asym(2_JPIM,jwn)*T + &
          & baran_regcoef_asym(3_JPIM,jwn)*LIWC
    if( asymi < baran_corcoef_asym(1_JPIM,iwn) ) then
      asymi = ( asymi - baran_corcoef_asym(2_JPIM,iwn) ) / baran_corcoef_asym(3_JPIM,iwn)
    elseif( asymi > baran_corcoef_asym(4_JPIM,iwn) ) then
      asymi = ( asymi - baran_corcoef_asym(5_JPIM,iwn) ) / baran_corcoef_asym(6_JPIM,iwn)
    endif
    if( asymj < baran_corcoef_asym(1_JPIM,jwn) ) then
      asymj = ( asymj - baran_corcoef_asym(2_JPIM,jwn) ) / baran_corcoef_asym(3_JPIM,jwn)
    elseif( asymj > baran_corcoef_asym(4_JPIM,jwn) ) then
      asymj = ( asymj - baran_corcoef_asym(5_JPIM,jwn) ) / baran_corcoef_asym(6_JPIM,jwn)
    endif

    asym = asymi + (asymj - asymi) * dx_dwn
    if( asym .GT. 1.0_JPRB) asym = 1.0_JPRB

END SUBROUTINE
