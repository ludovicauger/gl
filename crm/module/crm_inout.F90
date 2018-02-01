!-------------------------------------------------------------------------------
!crm input/output data types module
!Marat Khairoutdinov, 2011
!-------------------------------------------------------------------------------
MODULE CRM_INOUT

!************* LICENSE START *****************
!
! Copyright 2015 Marat Khairoutdinov 
! School of Marine & Atmospheric Sciences
! Stony Brook University
! This software is distributed under the terms of
! the Apache License version 2.0.
!
!************** LICENSE END ******************

  USE CRMDIMS, ONLY: CRM_NZ
  USE PARKIND1  ,ONLY : JPRB
  IMPLICIT NONE

  TYPE CRM_STAT_OUT

    REAL(KIND=JPRB) :: & 
       & PRECC,                 &! convective precip rate (m/s)
       & precl,                 &! stratiform precip rate (m/s)
       & precsc,                &! convective snow rate (m/s)
       & precsl,                &! stratiform snow rate (m/s)
       & cltot,                 &! shaded cloud fraction
       & clhgh,                 &! shaded cloud fraction
       & clmed,                 &! shaded cloud fraction
       & cllow,                 &! shaded cloud fraction
       & cld(crm_nz),           &! time-averaged cloud fraction
       & cldl(crm_nz),          &! cloud fraction at the end of crm call
       & cldtop(crm_nz),        &! cloud top pdf
       & gicewp(crm_nz),        &! ice water path
       & rad_qc(crm_nz),        &! mean cloud water (consistent with cld)
       & rad_qi(crm_nz),        &! mean cloud ice (consistent with cld)
       & gliqwp(crm_nz),        &! liquid water path
       & gicewpcld(crm_nz),     &! in-cloud ice water path
       & gliqwpcld(crm_nz),     &! in-cloud liquid water path
       & reffliq(crm_nz),       &! liquid water effective radius
       & reffice(crm_nz),       &! ice water effective radius
       & ultend(crm_nz),        &! tendency of zonal wind due to crm (m/s/s)
       & vltend(crm_nz),        &! tendency of meridional wind due to crm (m/s/s)
       & tltend(crm_nz),        &! tendency of temperature due to crm (K/s)
       & qltend(crm_nz),        &! tendency of water vapor due to crm (g/g/s)
       & qlltend(crm_nz),       &! tendency of cloud liquid water due to crm (g/g/s)
       & qiltend(crm_nz),       &! tendency of cloud ice due to crm (g/g/s)
       & cldltend(crm_nz),      &! tendency of cloud amount due to crm (1/s)
       & mc(crm_nz),            &! cloud mass flux
       & mcup(crm_nz),          &! updraft cloud mass flux
       & mcdn(crm_nz),          &! downdraft cloud mass flux
       & mcuup(crm_nz),         &! unsat updraft cloud mass flux
       & mcudn(crm_nz),         &! unsat downdraft cloud mass flux
       & crm_qc(crm_nz),        &! mean cloud water
       & crm_qi(crm_nz),        &! mean cloud ice
       & crm_qs(crm_nz),        &! mean snow
       & crm_qg(crm_nz),        &! mean graupel
       & crm_qr(crm_nz),        &! mean rain
       & crm_nc(crm_nz),        &! mean in-cloud drop concentration (#/cm3)
       & crm_ni(crm_nz),        &! mean in-cloud ice concentration (#/cm3)
       & flux_qt(crm_nz),       &! nonprecipitating water flux
       & fluxsgs_qt(crm_nz),    &! sgs nonprecipitating water flux
       & tkez(crm_nz),          &! tke profile
       & tkesgsz(crm_nz),       &! sgs tke profile
       & flux_u(crm_nz),        &! x-momentum flux
       & flux_v(crm_nz),        &! y-momentum flux
       & flux_qp(crm_nz),       &! precipitating water flux
       & pflx(crm_nz),          &! precipitation flux
       & qt_ls(crm_nz),                 &! tendency of nonprec water due to large-scale
       & qt_trans(crm_nz),      &! tendency of nonprec water due to transport
       & qp_trans(crm_nz),      &! tendency of prec water due to transport
       & qp_fall(crm_nz),       &! tendency of prec water due to fall-out
       & qp_src(crm_nz),        &! tendency of prec water due to conversion
       & qp_evp(crm_nz),        &! tendency of prec water due to evp
       & t_ls(crm_nz),          &! tendency of lwse  due to large-scale
       & prectend,              &! column integrated tendency in precipitating water+ice (kg/m2/s)
       & precstend,             &! column integrated tendency in precipitating ice (kg/m2/s)
       & taux_crm,              &! zonal CRM surface stress perturbation (N/m2)
       & tauy_crm,              &! merid CRM surface stress perturbation (N/m2)
       & z0m,                   &! surface roughness length (m)
       & timing_factor           ! crm cpu efficiency


  END TYPE CRM_STAT_OUT



END MODULE CRM_INOUT
