!
SUBROUTINE rttov_get_pc_predictindex( &
            & err,           &
            & opts,          &
            & predictindex,  &
            & form_pccoef,   &
            & file_pccoef,   &
            & file_id_pccoef,& 
            & instrument)
! Description:
!   Read channel indices of PC predictor set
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
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
! Imported Parameters:
#include "throw.h"
! Imported Type Definitions:
  USE rttov_types, ONLY : rttov_options

  USE parkind1, ONLY : jpim
!INTF_OFF
  USE rttov_const, ONLY :    & 
       & rttov_magic_string, &
       & rttov_magic_number, &
       & lensection
  USE parkind1, ONLY : jprb, jplm
  use rttov_coef_io_mod, Only : getlun, closelun
!#ifdef _RTTOV_HDF
!  USE RTTOV_HDF_MOD
!#endif
!INTF_ON
  IMPLICIT NONE
! subroutine arguments
Integer(Kind=jpim), Intent(out) :: err
Type(rttov_options),Intent(in)  :: opts
Integer (Kind=jpim), Pointer    :: predictindex(:)
Character(len=*),   Intent(in), Optional :: form_pccoef
Character(len=*),   Intent(in), Optional :: file_pccoef
Integer(Kind=jpim), Intent(in), Optional :: file_id_pccoef
Integer(Kind=jpim), Intent(in), Optional :: instrument(3)

!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_skipcommentline.intfb.h"
#include "rttov_cmpuc.intfb.h"
#include "rttov_findnextsection.intfb.h"

!#ifdef _RTTOV_HDF
!#include "rttov_hdf_load.intfb.h"
!#endif

! Local Scalars:


  Integer(Kind=jpim) :: file_id_pccoef1
  character(len=32)  :: form_pccoef1
  Character(len=256) :: file_pccoef1

  INTEGER(KIND=jpim) :: io_status
  INTEGER(KIND=jpim) :: i, m, n

  CHARACTER(LEN = 16) :: bin_check_string
  REAL(KIND=jprb)     :: bin_check_number
  REAL(KIND=jprb)     :: bin_check_value

  INTEGER(KIND=jpim) :: fmv_pc_comp_pc, fmv_pc_cld
  INTEGER(KIND=jpim) :: fmv_pc_bands, fmv_pc_msets
  INTEGER(KIND=jpim) :: fmv_pc_mnum, fmv_pc_mchn
  INTEGER(KIND=jpim) :: fmv_pc_sets, fmv_pc_npred

  CHARACTER(LEN = 64) :: dname

  CHARACTER(LEN = lensection) :: section
!- End of header --------------------------------------------------------
  TRY

  if (opts%rt_ir%addclouds) then
    call getlun(err, file_id_pccoef1, file_pccoef1, form_pccoef1, .false._jplm, "pccoefcld",&
      & file_id_pccoef, file_pccoef, form_pccoef, instrument )
  else
    call getlun(err, file_id_pccoef1, file_pccoef1, form_pccoef1, .false._jplm, "pccoef",&
      & file_id_pccoef, file_pccoef, form_pccoef, instrument )
  endif
  THROW(err.ne.0)

!read the file
  if (rttov_cmpuc(form_pccoef1,"formatted")) then
  readascii : DO
    CALL rttov_findnextsection(file_id_pccoef1, io_status, section)
    IF (io_status < 0) EXIT!end-of-file

    SELECT CASE (Trim(section))
    CASE ('PRINCOMP_PREDICTORS')
      CALL rttov_skipcommentline(file_id_pccoef1, ERR)

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

      READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_comp_pc

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

      READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_cld

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

      READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_bands

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

      READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_msets

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

      READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_mnum

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

      READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_mchn

      THROWM( ERR .NE. 0, 'io status while reading section '//section)

! loop on bands

      DO m = 1, fmv_pc_bands

        READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_sets

        THROWM( ERR .NE. 0, 'io status while reading section '//section)

! loop on predictor sets

        DO n = 1,  fmv_pc_sets

          READ (file_id_pccoef1,  * , iostat=ERR)fmv_pc_npred

          THROWM( ERR .NE. 0, 'io status while reading section '//section)

          CALL rttov_skipcommentline(file_id_pccoef1, ERR)

          THROWM( ERR .NE. 0, 'io status while reading section '//section)

          ALLOCATE (predictindex(fmv_pc_npred), STAT = ERR)

          THROWM( ERR .NE. 0, "allocation of predictindex array")

          READ (file_id_pccoef1,  * , iostat=ERR)(predictindex(i), i = 1, fmv_pc_npred)

          THROWM( ERR .NE. 0, "io status while reading predictindex array")

          IF (opts%rt_ir%pc%ipcreg == n .AND. opts%rt_ir%pc%ipcbnd == m) EXIT readascii

          DEALLOCATE (predictindex, STAT = ERR)
          THROW(err .NE. 0)

        ENDDO
      ENDDO
      EXIT readascii

    CASE ('END')
      EXIT readascii
    CASE DEFAULT
      CYCLE readascii
    END SELECT

  ENDDO readascii

  Elseif (rttov_cmpuc(form_pccoef1,"unformatted")) then

    READ (file_id_pccoef1, iostat=ERR)bin_check_string, bin_check_number
    THROW( ERR .NE. 0)

    ! Verification of header string
    IF (bin_check_string /= rttov_magic_string) err = errorstatus_fatal
    THROWM( ERR .NE. 0,'Wrong header string in file')

    ! Verification of single/double precision using a 5 digit number
    ! with exponent 12, which is always Ok for single precision
    bin_check_value = 1._JPRB - abs(bin_check_number - rttov_magic_number)
    IF (bin_check_value > 1.01_JPRB .OR. bin_check_value < 0.99_JPRB) err = errorstatus_fatal

    THROWM( ERR .NE. 0,'File created with a different real precision (R4<->R8)')


    READ (file_id_pccoef1, iostat=ERR)fmv_pc_comp_pc

    THROWM( ERR .NE. 0, "reading fmv_pc_comp_pc")

    READ (file_id_pccoef1, iostat=ERR)fmv_pc_cld

    THROWM( ERR .NE. 0, "reading fmv_pc_cld")

    READ (file_id_pccoef1, iostat=ERR)fmv_pc_bands

    THROWM( ERR .NE. 0, "reading fmv_pc_bands")

    READ (file_id_pccoef1, iostat=ERR)fmv_pc_msets

    THROWM( ERR .NE. 0, "reading fmv_pc_msets")

    READ (file_id_pccoef1, iostat=ERR)fmv_pc_mnum

    THROWM( ERR .NE. 0, "reading fmv_pc_mnum")

    READ (file_id_pccoef1, iostat=ERR)fmv_pc_mchn

    THROWM( ERR .NE. 0, "reading fmv_pc_mchn")

! loop on bands
    readbin: DO m = 1, fmv_pc_bands

      READ (file_id_pccoef1,iostat=ERR)fmv_pc_sets

      THROWM( ERR .NE. 0, "reading fmv_pc_sets")

!loop on predictor sets

      DO n = 1, fmv_pc_sets

        READ (file_id_pccoef1, iostat=ERR)fmv_pc_npred

        THROWM( ERR .NE. 0,"reading fmv_pc_npred")

        ALLOCATE (predictindex(fmv_pc_npred), STAT = ERR)

        THROWM( ERR .NE. 0, "allocation of predictindex array")

        READ (file_id_pccoef1, iostat=ERR)(predictindex(i), i = 1, fmv_pc_npred)

        THROWM( ERR .NE. 0, "reading predictindex")

        IF (opts%rt_ir%pc%ipcreg == n .AND. opts%rt_ir%pc%ipcbnd == m) EXIT readbin

        DEALLOCATE (predictindex, STAT = ERR)
        THROW( ERR .NE. 0)
      ENDDO
    ENDDO readbin

  else if (rttov_cmpuc(form_pccoef1,"hdf5")) then
#ifndef _RTTOV_HDF
  err =1_jpim
  THROWM(err.ne.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
    CALL OPEN_HDF( .FALSE., ERR ) ! 32 bits - doesn't matter here
    THROW(ERR.NE.0)
    write(dname,"('/PC/PCREG/',i2.2,'/',i2.2)") opts%rt_ir%pc%ipcbnd, opts%rt_ir%pc%ipcreg
    CALL RTTOV_HDF_LOAD( ERR, file_pccoef1, Trim(dname), PI1 = predictindex, SNAME = 'PREDICTINDEX')
    THROW(err.ne.0)
    CALL CLOSE_HDF( ERR )
    THROW(ERR.NE.0)
#endif
  Else
    err = errorstatus_fatal
    THROWM(err.ne.0,"Unknown format "//Trim(form_pccoef1))
  EndIf

  call closelun(err, file_id_pccoef1, file_id_pccoef)
  THROW(err.ne.0)

  If(.not. Associated( predictindex ) ) ERR = errorstatus_fatal
  THROWM(err.ne.0,"PC regression set not found")

  CATCH
END SUBROUTINE
