module rttov_coef_io_mod
! Description:
!   Useful functions for I/O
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
use parkind1, Only : jpim, jprb, jplm

#include "throw.h"

Implicit None

#include "rttov_errorreport.intfb.h"
#include "rttov_cmpuc.intfb.h"


contains


!
! open a coefficient file; if lun was passed as input, use it, otherwise open the file
! whose name was passed in f, otherwise create the coefficient file name from the instrument
! definition
!
subroutine getlun( err, lun1, f1, form1, loutput, t, lun, f, form, instrument )

  USE rttov_const, ONLY :  &
       & rttov_magic_string

character(len=8) :: hdf5_format_signature 

integer(kind=jpim), intent(out) :: err
integer(Kind=jpim), intent(out) :: lun1    ! logical unit the file was opened with
character(len=*),   intent(out) :: f1
character(len=*),   intent(out) :: form1   ! form (= unformatted, formatted) the file was opened with
logical(Kind=jplm), intent(in)  :: loutput 
character(len=*),   intent(in)  :: t       ! type = "rtcoef", "pccoef", ...
integer(Kind=jpim), intent(in), optional :: lun
character(len=*),   intent(in), optional :: f
character(len=*),   intent(in), optional :: form
integer(kind=jpim), intent(in), optional :: instrument(3)
!

#include "rttov_coeffname.intfb.h"

logical(Kind=jplm) :: lopen, lexist
character(len=4) :: int4ch
character(len=8) :: int8ch
integer(Kind=jpim) :: recl
character(len=16) :: bin_check_string
character(len=8):: hdf5_check_signature
! hdf5_format_signature \211	H	D	F	\r	\n	\032	\n

TRY

hdf5_format_signature = char(137)//"HDF"//char(13)//char(10)//char(26)//char(10)

form1 = ""
if(present(form))then
  if(form.ne."") then
    form1 = form
  endif
endif

!
! if lun was passed as argument, then take it and return
!
if(present(lun)) then
  lun1 = lun
!
! if form was passed as argument, then take it,
! otherwise make a guess
!
  if(form.ne."")then
    form1 = form
  else
    inquire(lun1, form = form1)
  endif
  return
endif

!
! Try to guess the filename
!
!
! If f was passed as argument, then take it
!
if(present(f)) then
  f1 = f
  if (loutput.and.(form1.eq."")) then
    err = errorstatus_fatal
    THROWM(err.ne.0,"Format argument missing for output file")
  endif

!
! Guess the filename from the instrument triplet
!
else if(present(instrument)) then

  if (loutput) then

!
! Formatted output is the default
!
    if ((.not.rttov_cmpuc ("unformatted", form1)).and.(.not.rttov_cmpuc ("formatted", form1)) &
      & .and.(.not.rttov_cmpuc ("hdf5", form1))) then
      form1 = "formatted"
    endif

    call rttov_coeffname(err, instrument, f1, t, rttov_cmpuc ("unformatted", form1),&
       &  rttov_cmpuc ("hdf5", form1))
    THROW(err.ne.0)

  else if (form1 .ne. "") then

    call rttov_coeffname(err, instrument, f1, t, rttov_cmpuc ("unformatted", form1),&
       &  rttov_cmpuc ("hdf5", form1))
    THROW(err.ne.0)

  else

!
! Guess the input format (check for file existence)
!

   form1 = "unformatted"
   call rttov_coeffname(err, instrument, f1, t, lbinary=.true._jplm)
   THROW(err.ne.0)
   Inquire (file = f1, exist = lexist)
   
   If(.not.lexist) then
     form1 = "hdf5"
     call rttov_coeffname(err, instrument, f1, t, hdf5=.true._jplm)
     THROW(err.ne.0)
     Inquire (file = f1, exist = lexist)
   endif
   
   If(.not.lexist) then
     form1 = "formatted"
     call rttov_coeffname(err, instrument, f1, t, lbinary=.false._jplm)
     THROW(err.ne.0)
   endif

  endif

else
  err = errorstatus_fatal
  THROWM(err.ne.0,"Opening the coefficient file requires the filename or the instrument id")
endif

!
! Look for a free logical unit (not thread-safe)
!
do lun1 = 9, 99
  Inquire( lun1, opened = lopen )
  If(.Not. lopen) Exit
End do
If(lopen) then
  err = errorstatus_fatal
  THROWM(err.ne.0,"Cannot find a free lun")
endif

!HDF5 files are not opened by this routine
! just return file name, open will be done by load/save routines from rttov_hdf modules

if (loutput) then
  if( .Not. rttov_cmpuc ("hdf5", form1)) Then
    open (lun1, file = f1, form = form1, status = 'replace', action = 'write', iostat = err)
    THROWM(err.ne.0,"Cannot open "//Trim(f1))
  EndIf
else

  if (form1.eq."") then
!
! Guess the input file format with the embedded magic string
!
! Do not just open as unformatted and try reading the magic string because ifort takes the
! first 4/8 bytes as the record length and may allocate a huge amount of memory for the read
! if the file is actually formatted.
    form1 = "formatted"

    inquire(iolength = recl) int4ch, bin_check_string
    open (lun1, file = f1, form = 'unformatted', access = 'direct',recl = recl, &
                status = 'old', action = 'read', iostat = err)
    THROWM(err.ne.0,"Cannot open "//Trim(f1))
    READ (lun1, rec = 1, iostat = err) int4ch, bin_check_string
    close (lun1, iostat = err)
    THROW(err.ne.0)

    if (bin_check_string == rttov_magic_string) form1 = "unformatted"

    inquire(iolength = recl) int8ch, bin_check_string
    open (lun1, file = f1, form = 'unformatted', access = 'direct',recl = recl, &
                status = 'old', action = 'read', iostat = err)
    THROWM(err.ne.0,"Cannot open "//Trim(f1))
    READ (lun1, rec = 1, iostat = err) int8ch, bin_check_string
    close (lun1, iostat = err)
    THROW(err.ne.0)

    if (bin_check_string == rttov_magic_string) form1 = "unformatted"

    inquire(iolength = recl) hdf5_check_signature
    open (lun1, file = f1, form = 'unformatted', access = 'direct',recl = recl, &
                status = 'old', action = 'read', iostat = err)
    THROWM(err.ne.0,"Cannot open "//Trim(f1))
    READ (lun1, rec = 1, iostat = err) hdf5_check_signature
    close (lun1, iostat = err)
    THROW(err.ne.0)
    if (hdf5_check_signature == hdf5_format_signature) form1 = "hdf5"
    

  endif
  
  if( .Not. rttov_cmpuc ("hdf5", form1)) Then
    open (lun1, file = f1, form = form1, status = 'old', action = 'read', iostat = err)
    THROWM(err.ne.0,"Cannot open "//Trim(f1))
  endif
endif

CATCH

end subroutine

subroutine closelun(err, lun1, lun)
integer(kind=jpim), intent(out) :: err
integer(kind=jpim), intent(in) :: lun1
integer(kind=jpim), intent(in), optional :: lun


TRY

if(.not.present(lun)) then
  close (lun1, iostat = err)
  THROW(err.ne.0)
endif


CATCH

end subroutine


end module
