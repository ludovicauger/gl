!+ Initialize fast radiative transfer model.
!
Subroutine RTTVI(                                                             &
     & knproc,kmyproc, kerr, kppf, kpnsat, kplev, kpch, kpchus,               &
     & kpnav, kpnsav, kpnssv, kpncv,                                          &
     & nrttovid, linterp, nlev, nmxchan,                                      &
     & satcoef, platform, satellite, instrument, numchans, &
     & ivch,                                                                  &
     & preslev, niu1,laerosol,lcloud) 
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
  !        10/08/2000  P. Brunel    - Added GOESSNDCF
  !        21/03/2001  P, Brunel    - Unique coefficient file reading subroutine
  !        26/03/2001  P, Brunel    - New RTTOV identification numbers
  !        18/09/2001  A. Collard   - Allow a subset of channels to be initialised
  !        20/09/2001  A. Collard   - Allow coeffs file to be opened externally
  !        01/12/2002  P. Brunel    - Keep compatibility with RTTOV8 
  !        08/08/2007  N. Bormann   - RTTOV9
  !        08/10/2009  N. Bormann   - Allow mixed number of RT-levels if the RTTOV-interpolation is used
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  Use MOD_CPARAM, Only : &
       ! Imported Paramters:
       & jpnsat ,     &! Total max sats to be used
       & jplev  ,     &! No. of pressure levels
       & jpnav  ,     &! No. of profile variables
       & jpnsav ,     &! No. of surface air variables
       & jpnssv ,     &! No. of skin variables
       & jpncv  ,     &! No. of cloud variables
       & jppf   ,     &! Max no. profiles
       & jpch   ,     &! Max. no. of tovs channels
       & jpchus ,     &! Max. no. of channels used tovs
       & jpchpf ,     &! Max no. of profs * chans used
       & nulout ,     &! unit for error messages
       & coef   ,     &
       & coef_scatt_ir,&
       & optp,        &
       ! Imported Scalar Variables with intent (in):
       & njpnsat  ,   &! Total max sats to be used
       & njplev   ,   &! No. of pressure levels
       & njpnav   ,   &! No. of profile variables
       & njpnsav  ,   &! No. of surface air variables
       & njpnssv  ,   &! No. of skin variables
       & njpncv   ,   &! No. of cloud variables
       & njppf    ,   &! Max no. profiles
       & njpch    ,   &! Max. no. of tovs channels 
       & njpchus  ,   &! Max. no. of channels used tovs
       & njpchpf       ! Max no. of profs * chans used

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


  Use rttov_const, Only :        &
       & errorstatus_info        ,&
       & gas_id_watervapour  ,   &
       & gas_id_ozone    ,       & 
       & gas_id_co2  ,           &
       & gas_id_n2o,             &
       & gas_id_co,              &
       & gas_id_ch4,             &
       & q_mixratio_to_ppmv,     &
       & o3_mixratio_to_ppmv,    &
       & co2_mixratio_to_ppmv,   &
       & co_mixratio_to_ppmv,    &
       & n2o_mixratio_to_ppmv,   &
       & ch4_mixratio_to_ppmv
  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMLUN, ONLY : NULERR
  USE YOMANCS   ,ONLY : RMDI
 
  Implicit None
  !
#include "rttov_errorhandling.h"
#include "rttov_readcoeffs.h"
#include "rttov_initcoeffs.h"
  !
  ! Subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Intent(in) :: nrttovid ! number of RTTOV ids  requested
  Logical, Intent(in) :: linterp  ! T - RTTOV-internal interpolation used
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

  ! Array  arguments with intent(inout):
  ! ............. for each RTTOVid
  Integer(Kind=jpim), Intent(inout) :: numchans(nrttovid)  ! Number of channels initialised
  Integer(Kind=jpim), Intent(inout) :: niu1      ! optional unit number to read
                                                 ! rtcoef files 

  !
  ! Scalar arguments with intent(out):
  Integer(Kind=jpim), Intent(out) :: kppf   ! max no. profiles processed in parallel
  Integer(Kind=jpim), Intent(out) :: kpnsat ! max no. of satellites
  Integer(Kind=jpim), Intent(out) :: kplev  ! no of rt levels
  Integer(Kind=jpim), Intent(out) :: kpch   ! max no. of channels  
  Integer(Kind=jpim), Intent(out) :: kpchus ! max no. of channels used 
  Integer(Kind=jpim), Intent(in)  :: kpnav  ! max no of profile variables 
  Integer(Kind=jpim), Intent(out) :: kpnsav ! max no of surface variables 
  Integer(Kind=jpim), Intent(out) :: kpnssv ! max no of skin variables 
  Integer(Kind=jpim), Intent(out) :: kpncv  ! max no of cloud variables 

  ! Array  arguments with intent(out):
  Integer(Kind=jpim), Intent(out) :: kerr(nrttovid) ! error flag, returns kerr /= 0 if error
  Real(Kind=jprb), Intent(out) ::    preslev(nlev)! 43 pressure levels  (Pa)
  Integer(Kind=jpim), Intent(inout) :: ivch(nmxchan,nrttovid)  ! array of valid channel numbers
  !

  ! Local scalars:
  Integer(Kind=jpim) :: msat                 ! indice for RTTOV ids
  Integer(Kind=jpim) :: ref_ind              ! reference index for min/max 

  Integer(Kind=jpim) :: ig
  Integer(Kind=jpim) :: in_inst(3)              ! instrument rttov id
  Integer(Kind=jpim) :: ich
  Integer(Kind=jpim) :: iofld               ! counter on reading files
  Integer(Kind=jpim) :: ioproc              ! io proc dedicated to the reading

  Character (len=80) :: errMessage
  Character (len=16) :: NameOfRoutine = 'rttvi'

  REAL(KIND=JPRB) :: ZHOOK_HANDLE


  !- End of header ------------------------------------------------------

  !
  !     -----------------------------------------------------------------
  !*         1.   Set up profile constants.
  !               --- -- ------- ---------
  !
  IF (LHOOK) CALL DR_HOOK('RTTVI',0,ZHOOK_HANDLE)
  
  iofld=0
  kerr   = 0
  kppf   = jppf
  kpnsat = jpnsat
  kplev  = jplev
  kpch   = jpch
  kpchus = jpchus
!rje  kpnav  = jpnav
  kpnsav = jpnsav
  kpnssv = jpnssv
  kpncv  = jpncv
  !
  njpnsat = jpnsat
  njplev  = jplev
!rje  njpnav  = jpnav
  njpnav  = kpnav
  njpnsav = jpnsav
  njpnssv = jpnssv
  njpncv  = jpncv
  njppf   = jppf
  njpch   = jpch
  njpchus = jpchus
  njpchpf = jpchpf

  ! Error Handling setup routine
  call rttov_errorhandling(-1, -1, .True.)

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
     IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
     Return
  End If

  If (.Not. linterp .And. nlev /= jplev) Then
     WRITE(NULERR, *) 'ERROR in RTTVI: IFS expects wrong number of RT-levels'
     WRITE(NULERR, *) '  nlev = ',nlev
     WRITE(NULERR, *) '  jplev = ',jplev
     kerr=-4
     IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
     Return
  End If

  !
  !*    1.2  Set up satellite-specific data for tovs/meteosat/goes
  !
  !      Reading the file on one specific PEs
  !
  ref_ind = 0
  Do msat = 1, nrttovid
   if (satcoef(msat) .ne. -9 )then
     in_inst(1)  = platform(msat)
     in_inst(2)  = satellite(msat)
     in_inst(3)  = instrument(msat)

! amsua aqua
     if(instrument(msat) == 3 .and. satellite(msat) == 20) then
        in_inst(2)  = 2
        in_inst(1)  = 9
     endif

! Seviri/MSG at High Resolution over Western Europe (for ALADIN's 3DVar)
     if(instrument(msat) == 29 .and. platform(msat) == 3) then
        in_inst(3)  = 21    ! same coefs as Seviri/MSG CSR Low res
     endif

     If(numchans(msat) > 0) Then
        If( niu1 >0 ) Then
           iofld=iofld+1
           ioproc=mod(iofld-1,knproc)+1
           Call rttov_readcoeffs  (  &
                 & kerr(msat),               &! out
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),               &! inout
                 & coef_scatt_ir(msat),      &! inout
                 & optp(msat),               &
                 & in_inst(:),               &! in
                 & channels = ivch(1:numchans(msat),msat), &
                 & kmyproc = kmyproc,        &! in
                 & kioproc = ioproc,         &! in
                 & file_id = niu1  ) ! in 

           If(kerr(msat) /= 0) Then
             IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
             Return
           End If

           Call rttov_initcoeffs  (     &
                 & kerr(msat),          &
                 & laerosol(msat),      &
                 & lcloud(msat),        &
                 & coef(msat),          &
                 & coef_scatt_ir(msat), &! inout
                 & optp(msat),          &
                 & knproc,kmyproc, ioproc)
        Else
           iofld=iofld+1
           ioproc=mod(iofld-1,knproc)+1
           Call rttov_readcoeffs  (  &
                 & kerr(msat),               &! out
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),               &! inout
                 & coef_scatt_ir(msat),      &! inout
                 & optp(msat),               &
                 & in_inst(:),               &! in
                 & channels = ivch(1:numchans(msat),msat), &
                 & kmyproc = kmyproc,        &! in
                 & kioproc = ioproc) ! in 

           If(kerr(msat) /= 0) Then
             IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
             Return
           End If

           Call rttov_initcoeffs  (     &
                 & kerr(msat),          &
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),          &
                 & coef_scatt_ir(msat), &! inout
                 & optp(msat),          &
                 & knproc,kmyproc, ioproc)
        End If
     Else
        If( niu1 >0 ) Then
           iofld=iofld+1
           ioproc=mod(iofld-1,knproc)+1
           Call rttov_readcoeffs  (  &
                 & kerr(msat),               &! out
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),               &! inout
                 & coef_scatt_ir(msat),      &! inout
                 & optp(msat),               &
                 & in_inst(:),               &! in
                 & kmyproc = kmyproc,        &! in
                 & kioproc = ioproc,         &! in
                 & file_id = niu1  ) ! in 

           If(kerr(msat) /= 0) Then
             IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
             Return
           End If

           Call rttov_initcoeffs  (     &
                 & kerr(msat),          &
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),          &
                 & coef_scatt_ir(msat), &! inout
                 & optp(msat),          &
                 & knproc,kmyproc, ioproc)
        Else
           iofld=iofld+1
           ioproc=mod(iofld-1,knproc)+1
           Call rttov_readcoeffs  (  &
                 & kerr(msat),               &! out
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),               &! inout
                 & coef_scatt_ir(msat),      &! inout
                 & optp(msat),               &
                 & in_inst(:),               &! in
                 & kmyproc = kmyproc,        &! in
                 & kioproc = ioproc) ! in 

           If(kerr(msat) /= 0) Then
             IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
             Return
           End If

           Call rttov_initcoeffs  (     &
                 & kerr(msat),          &
                 & laerosol(msat),           &
                 & lcloud(msat),             &
                 & coef(msat),          &
                 & coef_scatt_ir(msat), &! inout
                 & optp(msat),          &
                 & knproc,kmyproc, ioproc)
        End If
        numchans(msat) =  coef(msat) % fmv_chn
        Do ich = 1, numchans(msat)
           If(coef(msat) % ff_val_chn(ich) /= 0) Then
              ivch(ich,msat) =  ich
           Else
              ivch(ich,msat) =  0
           Endif
        Enddo
     Endif

     If(kerr(msat) /= 0) Then
        IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
        Return
     Else
        If (ref_ind == 0) ref_ind = msat
     Endif

     If( .Not. linterp .And. jplev /= coef(msat) % nlevels ) Then
        WRITE(NULERR, *) 'ERROR in RTTVI: Cannot handle RTTOV-coefficients'
        WRITE(NULERR, *) ' with a level number other than ',jplev
        WRITE(NULERR, *) ' if the IFS-interpolation is used.'
        WRITE(NULERR, *) ' JPLEV =',jplev
        WRITE(NULERR, *) ' coef % nlevels =',coef(msat) % nlevels
        WRITE(NULERR, *) ' coef % id_platform',coef(msat) % id_platform
        WRITE(NULERR, *) ' coef % id_sat',coef(msat) % id_sat
        WRITE(NULERR, *) ' coef % id_inst',coef(msat) % id_inst
        kerr(msat) = -3
        IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
        Return
     Endif

     If( kmyproc == ioproc)Then
       Write( errMessage, '( "Number of RTTOV levels: ",I3 )' )&
              & coef(msat) % nlevels
       Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
     End If

   Endif
  End Do

  iofld=0

  preslev = RMDI

  Do msat = 1, nrttovid
!
   if (satcoef(msat) .ne. -9 .And. coef(msat) % nlevels == jplev)then
  !
  !     -----------------------------------------------------------------
  !
  !*         2.1  Set up pressure level constants and limits and output
  !               array for ifs
  !
  !
  ! Assume here for now that RTTOV pressure levels are all the same,
  ! change with big code-cleaning exercise
     preslev(1:jplev) = coef(msat) % ref_prfl_p(1:jplev)*100._JPRB    ! (Pa)

   Endif
  End Do
  If (ref_ind == 0) Then
     kerr = -2
     Write(nulout,*) 'rttvi: reference profiles index zero'
     IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)
     Return
  Endif
  !
  !
  !
  !        
  !     -----------------------------------------------------------------
  !
  IF (LHOOK) CALL DR_HOOK('RTTVI',1,ZHOOK_HANDLE)

End Subroutine RTTVI
