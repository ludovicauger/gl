!+ Initialize fast radiative transfer model.
!
Subroutine RTLIMB_INIT(                          &
     & kerr, knproc, kmyproc, niu1, niout,       &
     & kppf, kpnsat, kpnav, kpmxtan, ldtan_pres) 
  !
  !
  ! Description:
  ! Initialisation for rtlimb routines.
  ! To be called before first call to rtlimb.
  !
  ! Compatible with RTLIMB library v1 
  !
  ! Method
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! Original  08/11/2004  Niels Bormann
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  Use yomlimb,    Only : nlimbgrp, y_limbgrp_table, y_limbgrp_t

  Use mod_rtlimb_cparam, Only : &
       ! Imported Paramters:
       & badval ,     &! Missing value indicator
       & ltan_pres,   &! Should tangent pressures be used?
       & verbosity_level, & ! Level of error/warning messages
       & jpnsat ,     &! Total max sats to be used
       & jpnav  ,     &! No. of profile variables
       & jppf   ,     &! Max no. profiles
       & jpmxtan,     &! Max no. of tangent heights
       & coef   

  USE YOMHOOK, ONLY : LHOOK,   DR_HOOK
  Use yomancs, Only : nmdi, rmdi

  Use rtlimb_const, Only :    &
       & gas_id_watervapour  ,&
       & gas_id_ozone        ,&
       & q_ppmv_to_mixratio  ,&
       & o3_ppmv_to_mixratio 

  Use parkind1, Only : jpim     ,jprb

  Implicit None
  !
#include "rtlimb_readcoeffs.h"
#include "rtlimb_initcoeffs.h"
#include "rtlimb_errorhandling.h"
  !
  ! Subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Intent(in) :: knproc   ! number of procs
  Integer(Kind=jpim), Intent(in) :: kmyproc  ! logical processor id

  ! Array  arguments with intent(inout):
  ! ............. for each RTLIMBid
  Integer(Kind=jpim), Intent(inout) :: niu1      ! optional unit number to read
  Integer(Kind=jpim), Intent(inout) :: niout     ! Output unit
  !
  ! Scalar arguments with intent(out):
  Integer(Kind=jpim), Intent(out) :: kerr   ! error flag, returns kerr /= 0 if error
  ! <0 is RTLIMB_INIT error
  ! >0 is RTLIMB_READCOEFFS error
  Integer(Kind=jpim), Intent(out) :: kppf   ! max no. profiles processed in parallel
  Integer(Kind=jpim), Intent(out) :: kpnsat ! max no. of satellites
  Integer(Kind=jpim), Intent(out) :: kpnav  ! max no of profile variables 
  Integer(Kind=jpim), Intent(out) :: kpmxtan! max no of tangent heights
  Logical,            Intent(out) :: ldtan_pres ! Shall tangent pressures be used?
  !

  ! Local scalars:
  Integer(Kind=jpim) :: msat                 ! index for RTLIMB ids

  Integer(Kind=jpim) :: ig
  Integer(Kind=jpim) :: in_inst(3)           ! instrument rtlimb id
  Integer(Kind=jpim) :: ich
  Integer(Kind=jpim) :: iofld               ! counter on reading files
  Integer(Kind=jpim) :: ioproc              ! io proc dedicated to the reading
  Integer(Kind=jpim) :: irtlev

  Type(y_limbgrp_t), Pointer :: lt

  ! Local arrays

  Integer(Kind=jpim)  :: niu2(jpnsat)      ! optional unit number to read 
  ! rt_coef... files.

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !- End of header ------------------------------------------------------

  !
  !     -----------------------------------------------------------------
  !*         1.   Set up profile constants.
  !               --- -- ------- ---------
  !
  IF (LHOOK) CALL DR_HOOK('RTLIMB_INIT',0,ZHOOK_HANDLE)

  kerr       = 0
  kppf       = jppf
  kpnsat     = jpnsat
  kpnav      = jpnav
  kpmxtan    = jpmxtan
  ldtan_pres = ltan_pres
  badval     = rmdi

  !
  niu2(:)=niu1

  !*         2    Initialise error management 
  !               ---------- ----- ----------

  Call rtlimb_errorhandling(niout, verbosity_level)

  !
  !*         3.   Set up data for all satellites.
  !               --- -- ---- --- --- ----------
  !
  !      Reading the file on one specific PE
  !

  iofld=0
  Do msat = 1, nlimbgrp

    lt   => y_limbgrp_table(msat)

    If ( lt%rtcoef_pos .ne. nmdi )Then
      in_inst(1)  = lt%rtseries
      in_inst(2)  = lt%rtid 
      in_inst(3)  = lt%sensor

      iofld=iofld+1
      ioproc=mod(iofld-1,knproc)+1

      ! Cases for dealing with various optional arguments:

      If( lt%nmxchan > 0 ) Then
        If( niu2(msat) > 0 ) Then
           Call rtlimb_readcoeffs  (kerr, coef(msat), in_inst, &
                  & kmyproc, ioproc,&
                  & channels = lt%ivalchan, &
                  & file_id = niu2(msat) ) 
        Else
           Call rtlimb_readcoeffs  (kerr, coef(msat), in_inst, &
                  & kmyproc, ioproc,&
                  & channels = lt%ivalchan ) 
        End If
      Else
        If( niu2(msat) > 0 ) Then
           Call rtlimb_readcoeffs  (kerr, coef(msat), in_inst,&
                 & kmyproc, ioproc,&
                 & file_id = niu2(msat) ) 
        Else
           Call rtlimb_readcoeffs  (kerr, coef(msat), in_inst,&
                 & kmyproc, ioproc)
        End If

      Endif

      If(kerr /= 0) Then
        IF (LHOOK) CALL DR_HOOK('RTLIMB_INIT',1,ZHOOK_HANDLE)
        Return
      Endif

      ! Distribute coef information to other processors and 
      ! initialise some variables.
      ! Note: Before this call, only the IO processor has coef info
      Call rtlimb_initcoeffs  (kerr, coef(msat), &
            & knproc, kmyproc, ioproc)

      If(kerr /= 0) Then
        IF (LHOOK) CALL DR_HOOK('RTLIMB_INIT',1,ZHOOK_HANDLE)
        Return
      Endif

      ! Get information on channel numbers to y_limbgrp_table
      If( lt%nmxchan == 0 ) Then

        lt%nmxchan = coef(msat) % fmv_chn

        Allocate( lt%ivalchan( lt%nmxchan ) )
        Do ich = 1, lt%nmxchan 
          If(coef(msat) % ff_val_chn(ich) /= 0) Then 
             lt%ivalchan(ich) = coef(msat) % ff_ori_chn(ich)
          Else
             lt%ivalchan(ich) =  0
          Endif
        Enddo

      End If

  !*         4.  Set up pressure levels and limit profiles and output
  !               array for ifs
  !
  !

      irtlev   = Int(coef(msat) % nlevels/2)+1 
      lt%nlsat = irtlev

      Allocate( lt%radpre(irtlev) )
      Allocate( lt%tminrt(irtlev) )
      Allocate( lt%tmaxrt(irtlev) )
      Allocate( lt%qminrt(irtlev) )
      Allocate( lt%qmaxrt(irtlev) )
      Allocate( lt%o3minrt(irtlev) )
      Allocate( lt%o3maxrt(irtlev) )

      lt%radpre = coef(msat) % ref_prfl_p(1:irtlev)*100._JPRB
  
      lt%tminrt = coef(msat) % lim_prfl_tmin(1:irtlev)
      lt%tmaxrt = coef(msat) % lim_prfl_tmax(1:irtlev)

      ig = coef(msat) % fmv_gas_pos( gas_id_watervapour )
      lt%qminrt = coef(msat) % lim_prfl_gmin(1:irtlev,ig)*q_ppmv_to_mixratio ! ppmv -> kg/kg
      lt%qmaxrt = coef(msat) % lim_prfl_gmax(1:irtlev,ig)*q_ppmv_to_mixratio ! ppmv -> kg/kg

      If (coef(msat) % nozone > 0) Then
        ig = coef(msat) % fmv_gas_pos( gas_id_ozone )
        lt%o3minrt = coef(msat) % lim_prfl_gmin(1:irtlev,ig)*o3_ppmv_to_mixratio ! ppmv -> kg/kg
        lt%o3maxrt = coef(msat) % lim_prfl_gmax(1:irtlev,ig)*o3_ppmv_to_mixratio ! ppmv -> kg/kg
      End If

    End If

  End Do


  IF (LHOOK) CALL DR_HOOK('RTLIMB_INIT',1,ZHOOK_HANDLE)

  Return

End Subroutine RTLIMB_INIT
