!+ Initialize fast radiative transfer model.
!
Subroutine RTTVI(                                                             &
     & knproc,kmyproc, kerr,                                                  &
     & nrttovid, nlev, nmxchan,                                               &
     & satcoef, platform, satellite, instrument,                              &
     & numchans, ivch, pcwn,                                                  &
     & ntoplevels,                                                  &
     & preslev, laerosol, lcloud, ltelsem) 
  !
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
  ! Description:
  ! Initialisation for tovs rt routine, rttov.
  ! to be called before first call to rttov.
  ! allows arrays to be allocated correct size.
  ! IVCH array and numchans is normally initialised to zero 
  ! in main program. It can be used to read in 
  ! only those coefficients for channels you 
  ! want to process by specifying valid channel
  ! numbers in this array on input. This is useful 
  ! for sounders with many channels (eg AIRS)
  ! as it saves storing all coefficients (eg 2300+ for AIRS)
  ! for just a few channels required (eg ~300 for AIRS).
  ! On return IVCH either contains a list of valid channel
  ! numbers for the instrument or if non-zero input
  ! those requested.
  !
  ! Compatible with RTTOV8 library but only able to
  ! run with coefficients created on RTTOV7 43 pressure levels
  !
  ! Method
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  !        13/8/92.  For version 2. input sat ids required and
  !                  store only data for these.
  !        11/7/96   Modified to include meteosat & goes
  !        9/12/96   Water vapour transmittance extended to level 1
  !        6/12/97   Rose Munro - Modified for multiple satellite series,
  !        6/12/97   Rose Munro - Modified for multiple satellite series,
  !                            id's and subtypes
  !        18/3/98   Roger Saunders - Modified to generalise no. of levels
  !        18/8/98   Roger Saunders - Added key array sizes to output
  !        06/4/99   Roger Saunders - Added ssm/i
  !        01/12/99  Roger Saunders - Added variable unit number KIU1
  !        04/01/00  Roger Saunders - Added AVHRRCF+GOESIMCF
  !        01/05/2000     F90 code 
  !        10/08/2000 P. Brunel     -  Added GOESSNDCF
  !        21/03/2001 P, Brunel     -  Unique coefficient file reading subroutine
  !        26/03/2001 P, Brunel     - New RTTOV identification numbers
  !        18/09/2001 A. Collard    - Allow a subset of channels to be initialised
  !        20/09/2001 A. Collard    - Allow coeffs file to be opened externally
  !        01/12/2002 P. Brunel     - Keep compatibility with RTTOV8 
  !        08/08/2007 N. Bormann    - RTTOV9
  !        08/10/2009 N. Bormann    - Allow mixed number of RT-levels if the RTTOV-interpolation is used
  !        22/09/2010 A. Geer       - Unhack: Aqua AMSU-A is itself now, not "NOAA-20" 
  !        07/01/2011 T.Wilhelmsson - Distributed file IO for RTTOV-10
  !        08/03/2011  N. Bormann   - RTTOV-10
  !        21/07/2011  N. Bormann   - Correct single-processor case
  !        20/07/2011  Update IFS/RTTOV interface (N. Bormann)
  !        21/08/2013  F. Baordo    - Add TELSEM emissivity atlas
  !        14/03/2014  A. Geer      - RTTOV-11 dangling pointers break rttov_distribute*
  !        26/01/2015  LF. Meunier  - Conditional switch for TELSEM emissivity atlas
  !        26/01/2015  LF. Meunier  - Break the loop on instruments in order to read coef files in parallel
  !        14/05/2015  A. Geer      - Pre-OOPS cleaning: remove route that avoids RTTOV internal interpolation
  !        14/10/2015  M. Matricardi- Introduced IASI infrared emissivity atlas
  !        27/10/2015 T.Wilhelmsson - Add central wave numver (pcwn) output
  !        28/02/2017  C. Lupu      - RTTOV 12.1 updates
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
#include "throw.h"
  ! Modules used:
  Use MOD_CPARAM, Only : &
       ! Imported Paramters:
       & jpnsat ,     &! Total max sats to be used
       & coef, atlas_mw, atlas_ir

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
#ifdef NECSX
use rttov_options_default_mod
#endif


  Use rttov_const, Only :        &
       & errorstatus_fatal,      &
       & gas_id_watervapour,     &
       & gas_id_ozone,           & 
       & gas_id_co2,             &
       & gas_id_n2o,             &
       & gas_id_co,              &
       & gas_id_ch4,             &
       & mair,                   &
       & mh2o,                   &
       & mo3,                    &
       & mco2,                   &
       & mch4,                   &
       & mn2o,                   &
       & mco,                    &
       & rgc,                    &
       & gas_mass,               &    
       & inst_id_ssmis,          &
       & platform_id_dmsp,       &
       & sensor_id_mw,           &
       & sensor_id_ir,           &
       & sensor_id_hi
       


  Use rttov_types, Only : rttov_options
  
  Use mod_mwatlas_m2, Only :     &
      & telsem2_atlas_data 

  Use mod_uwiremis_atlas, ONLY : &
      & uwiremis_atlas_data 
  
use mod_rttov_emis_atlas, only : rttov_emis_atlas_data

USE mod_rttov_emis_atlas, ONLY : &
    uwiremis_atlas_id, telsem2_atlas_id, &
   & atlas_type_mw, atlas_type_ir

  Use rttov_ec_traj, Only: traj, traj_tl, traj_ad
  !
  USE rttov_distribute_mod, ONLY: rttov_distribute

  Use parkind1, Only : jpim     ,jprb
  Use oml_mod,  Only : oml_max_threads  
  USE YOMLUN, ONLY : NULERR
  USE YOMANCS   ,ONLY : RMDI
  USE YOMANA  , ONLY : NANDAT
 
  Implicit None
  !
#include "rttov_errorreport.intfb.h"
#include "rttov_errorhandling.intfb.h"
#include "rttov_read_coefs.intfb.h"
#include "rttov_distribute_coefs.intfb.h"
#include "rttov_init_coefs.intfb.h"
#include "rttov_nullify_coef.intfb.h"
#include "rttov_nullify_coef_pccomp.intfb.h"
#include "rttov_nullify_coef_scatt_ir.intfb.h"
#include "rttov_nullify_optpar_ir.intfb.h"
#include "rttov_setup_emis_atlas.intfb.h"
#include "rttov_deallocate_emis_atlas.intfb.h"
  !
  ! Subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Intent(in) :: nrttovid ! number of RTTOV ids  requested
  Integer(Kind=jpim), Intent(in) :: nlev   ! number of RTTOV levels catered for
  Integer(Kind=jpim), Intent(in) :: nmxchan  ! Maximum number of channels requested
  ! RTTOV id is defined by 3 numbers:
  ! platform = satellite serie (Noaa=1, Goes=4, DMSP=2...)
  ! satellite = satellite number in the serie
  !               Noaa14 = 14
  ! instrument = instrument number (HIRS=0, AMSU-A=3)

  ! Array  arguments with intent(in):
  ! ............. for each RTTOVid
  Integer(Kind=jpim), Intent(in) :: knproc   ! number of procs
  Integer(Kind=jpim), Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Intent(in) :: satcoef (nrttovid)     ! number of rt corf for platform. 
  Integer(Kind=jpim), Intent(in) :: platform(nrttovid)     ! number of platform. id's
  Integer(Kind=jpim), Intent(in) :: satellite(nrttovid)    ! number of satellite. id's
  Integer(Kind=jpim), Intent(in) :: instrument(nrttovid)   ! number of instrument. id's
  Logical, Intent(in) :: laerosol(nrttovid)  ! Switch for aerosol 
  Logical, Intent(in) :: lcloud(nrttovid)    ! Switch for cloud
  Logical, Intent(in) :: ltelsem             ! Switch for TELSEM emissivity atlas

  ! Array  arguments with intent(inout):
  ! ............. for each RTTOVid
  Integer(Kind=jpim), Intent(inout) :: numchans(nrttovid)  ! Number of channels initialised
  !

  ! Array  arguments with intent(out):
  Integer(Kind=jpim), Intent(out) :: kerr(nrttovid) ! error flag, returns kerr /= 0 if error
  Real(Kind=jprb), Intent(out) ::    preslev(nlev)! 43 pressure levels  (Pa)
  Integer(Kind=jpim), Intent(inout) :: ivch(nmxchan,nrttovid)  ! array of valid channel numbers
  Real(Kind=jprb), Intent(out) :: pcwn(nmxchan,nrttovid)  ! array of channel central wavenumbers (cm-1)
  Integer(Kind=jpim), Intent(inout) :: ntoplevels(nrttovid) ! Number of RTTOV levels 
  !           above IFS top: Used in rttov_ec to extend the input profile
  !           by ntoplevels levels with values taken from the reference profiles  
  !           provided in the coefficient file. Useful for cases where the forecast 
  !           model top is significantly below the RTTOV top level (currently
  !           not activated, ie ntoplevels = 0).
  !

  ! Local scalars:
  Integer(Kind=jpim) :: msat                 ! indice for RTTOV ids

  type(rttov_options) :: opts                ! RTTOV options
  

  Integer(Kind=jpim) :: err
  Integer(Kind=jpim) :: ig
  Integer(Kind=jpim) :: in_inst(3)              ! instrument rttov id
  Integer(Kind=jpim) :: ich
  Integer(Kind=jpim) :: iofld               ! counter on reading files
  Integer(Kind=jpim) :: ioproc(nrttovid)    ! io proc dedicated to the reading
  Integer(Kind=jpim) :: imonth, iyear      ! month to get emis atlas values
  real(kind=jprb)    :: zenangle
  Logical            :: lmwatlas_initialised ! Because the atlas doesn't like being initialised more than once
  Logical            :: liratlas_initialised
  Integer(Kind=jpim) :: ithrmax

  integer (kind=jpim) :: gas_units 
   
  Character (len=80) :: errMessage
  Character (len=16) :: NameOfRoutine = 'rttvi'

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  

  !- End of header ------------------------------------------------------
  TRY
  !
  !     -----------------------------------------------------------------
  !*         1.   Set up profile constants.
  !               --- -- ------- ---------
  !
  IF (LHOOK) CALL DR_HOOK('RTTVI',0,ZHOOK_HANDLE)
  
! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  iofld=1
  kerr=0

  ! Error Handling setup routine
  call rttov_errorhandling(NULERR)

  !
  !*         1.   Set up data for all satellites.
  !               --- -- ---- --- --- ----------
  !
  !     1.1 Set up Sat ids FOR TOVS/METEOSAT/GOES
  !

  If (nrttovid > jpnsat) Then
     WRITE(NULERR, *) 'ERROR in RTTVI: Too many satellites'
     WRITE(NULERR, *) '  nrttovid = ',nrttovid
     WRITE(NULERR, *) '  jpnsat = ',jpnsat
     kerr=-1
     THROW(.true.)
  End If
  
  lmwatlas_initialised = .false.
  liratlas_initialised = .false.

  !
  !*    1.2  Set up satellite-specific data for tovs/meteosat/goes
  !
  !      Reading the file on one specific PEs
  !
  Do msat = 1, nrttovid
   if (satcoef(msat) .ne. -9 )then
     
     ioproc(msat)=mod(iofld-1,knproc)+1

     If(kmyproc == ioproc(msat)) Then

        in_inst(1)  = platform(msat)
        in_inst(2)  = satellite(msat)
        in_inst(3)  = instrument(msat)

        ! amsua aqua
        if(instrument(msat) == 3 .and. satellite(msat) == 9) then
           in_inst(2)  = 2
        endif

        ! Seviri/MSG at High Resolution over Western Europe (for ALADIN's 3DVar)
        if(instrument(msat) == 29 .and. platform(msat) == 3) then
           in_inst(3)  = 21    ! same coefs as Seviri/MSG CSR Low res
        endif

        opts % rt_ir % addaerosl = laerosol(msat)
        opts % rt_ir % addclouds = lcloud(msat)

        If(numchans(msat) > 0) Then

           Call rttov_read_coefs  (  &
              & kerr(msat),               &! out
              & coef(msat),               &! inout
              & opts,                     &! in
              & instrument = in_inst,     &! in
              & channels = ivch(1:numchans(msat),msat)) ! in 

        Else

          Call rttov_read_coefs  (  &
              & kerr(msat),               &! out
              & coef(msat),               &! inout
              & opts,                     &! in
              & instrument = in_inst)      ! in

        Endif

     Else    

        call rttov_nullify_coef(coef(msat)%coef)
        call rttov_nullify_coef_pccomp(coef(msat)%coef_pccomp)
        call rttov_nullify_coef_scatt_ir(coef(msat)%coef_scatt_ir)
        call rttov_nullify_optpar_ir(coef(msat)%optp)  

     Endif

     ! Scatter the reading tasks as much as possible, in order to use 
     ! as much different compute nodes as possible
     iofld=iofld+max(1, knproc / nrttovid)

   Endif
  EndDo

  !
  !      Distribute coefficient to all PEs
  !
  If (knproc > 1) Then
     Do msat = 1, nrttovid
        if (satcoef(msat) .ne. -9 )then
           Call rttov_distribute(ioproc(msat), kerr(msat))
           THROW(kerr(msat) /= 0)
           Call rttov_distribute_coefs(ioproc(msat), coef(msat))
        Endif
     EndDo
  EndIf


  !
  !      Finalize the coefficients setup
  !
  Do msat = 1, nrttovid
   if (satcoef(msat) .ne. -9 )then

     If(kmyproc /= ioproc(msat))Then

        opts % rt_ir % addaerosl = laerosol(msat)
        opts % rt_ir % addclouds = lcloud(msat)

        Call rttov_init_coefs  (        &
                 & kerr(msat),          &
                 & opts,                &
                 & coef(msat))
        THROW(kerr(msat) /= 0)

     EndIf

     If(numchans(msat) ==0) Then

        numchans(msat) =  coef(msat) % coef % fmv_chn

        Do ich = 1, numchans(msat)
           If(coef(msat) % coef % ff_val_chn(ich) /= 0) Then
              ! LFM: Use the original channel number (instead of ich)
              ivch(ich,msat) =  coef(msat) % coef % ff_ori_chn(ich)
              pcwn(ich,msat) =  coef(msat) % coef % ff_cwn(ich)
           Else
              ivch(ich,msat) =  0
              pcwn(ich,msat) =  0.0_JPRB
           Endif
        Enddo

     Endif

     If( kmyproc == ioproc(msat))Then
       Write( errMessage, '( "Number of RTTOV levels: ",I3 )' )&
              & coef(msat) % coef % nlevels
       if (kerr(msat) /= 0) then
       write(0,*) 'kerr=', kerr(msat), ' coef % id_sat',coef(msat) % coef % id_sat, ' coef % id_inst',coef(msat) % coef % id_inst
       Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
       endif
     End If

     ntoplevels(msat) = 0

     ! Emissivity Atlas Init from TELSEM2 for any microwave sensor
     ! Emissivity Atlas Init for IASI
     If ( ltelsem .and. coef(msat) % coef % id_sensor == sensor_id_mw &
        & .and. .not. lmwatlas_initialised) then

        ! NANDAT: ANALYSIS DATE, IN FORM YYMMDD
        iyear  = NANDAT/10000
        imonth = NANDAT/100 - iyear*100

        call rttov_setup_emis_atlas(kerr(msat),               &! out
                             &  opts,                         &! in
                             &  imonth,                       &! in
                             &  atlas_type_mw,                &!
                             &  atlas_mw,                     &! inout
                             &  telsem2_atlas_id,             &! in, optional
                             &  coefs=coef(msat))                    ! in, optional          
                       

        THROWM(kerr(msat) /= 0, "Cannot setup TELSEM2 ATLAS file")

        lmwatlas_initialised = .true.
    
     else if(coef(msat) % coef % id_sensor == sensor_id_hi .and. instrument(msat)==16 .and. .not. liratlas_initialised) then

!      ! NANDAT: ANALYSIS DATE, IN FORM YYMMDD
      iyear  = NANDAT/10000
      imonth = NANDAT/100 - iyear*100

      call rttov_setup_emis_atlas(kerr(msat),                                &! out
                          &  opts,                                           &! in
                          &  imonth,                                         &! in
                          &  atlas_type_ir,                                  &!
                          &  atlas_ir,                                       &! inout
                          &  uwiremis_atlas_id,                              &! in, optional                   
                          &  ir_atlas_read_std = .FALSE.,                    &! in, optional                       
                          &  ir_atlas_ang_corr = .FALSE.)                     ! in, optional

      THROWM(kerr(msat) /= 0, "Cannot setup UW ATLAS file")

      liratlas_initialised = .true. 


     Endif
       ! Deallocate emissivity atlas
!        CALL rttov_deallocate_emis_atlas(atlas_mw)
!        CALL rttov_deallocate_emis_atlas(atlas_ir)

   Endif
  End Do

  preslev = RMDI

  !
  !     -----------------------------------------------------------------
  !
  !*         2.1  Set up pressure level constants and limits and output
  !               array for ifs
  !
  !
  ! Assume here for now that RTTOV pressure levels are all the same,
  ! change with big code-cleaning exercise

  Do msat = 1, nrttovid
    If (satcoef(msat) .ne. -9) then
      If( coef(msat) % coef % nlevels == nlev)then
        preslev(1:nlev) = coef(msat) % coef % ref_prfl_p(1:nlev)*100._JPRB    ! (Pa)
      Endif
    Endif
  End Do

  !
  !
  !     -----------------------------------------------------------------
  !
  !*         3.0  Allocate per thread trajectory structures
  !        

  ithrmax = oml_max_threads()
  Allocate(traj(ithrmax))
  Allocate(traj_tl(ithrmax))
  Allocate(traj_ad(ithrmax))

  !     -----------------------------------------------------------------
  !
  IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
  CATCH
  IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)

End Subroutine RTTVI
