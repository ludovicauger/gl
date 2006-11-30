!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_findnextsection( fileunit,readstatus,section )
  ! Description:
  ! Read file (unit fileunit) until reach next section of 
  ! coefficient file
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !
  ! Method:
  !
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      04/10/2004 Original, based on rttov_findnextsection (N. Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:  
  Use rtlimb_const, Only :  &
       nsections           ,&
       section_types

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim), Intent(in)  :: fileunit
  Integer(Kind=jpim), Intent(out) :: readstatus
  Character(len=21),  Intent(out) :: section

  !local variables:
  Integer(Kind=jpim) :: i
  Logical            :: sectionfound
  Character(len=80)  :: line

  Real(Kind=jprb)    :: zhook_handle

  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_FINDNEXTSECTION',0,zhook_handle)

  section = ''
  sectionfound = .False.

  readfile: Do

     Read( unit=fileunit,fmt='(a)',iostat=readstatus ) line
     If ( readstatus /= 0 ) Exit

     line = Adjustl(line)
     If ( line(1:1) == '!' .Or. line == '' ) Then
        Cycle !skip blank/comment lines
     Else If ( .Not. sectionfound ) Then
        !check for a section name
        Do i = 1, nsections
           If ( section_types(i) == line ) Then
              sectionfound = .True.
              section = section_types(i)
              Exit
           End If
        End Do
     Else
        !reposition file at the start of the line and exit
        Backspace( fileunit )
        Exit readfile
     End If

  End Do readfile

  If (lhook) Call dr_hook('RTLIMB_FINDNEXTSECTION',1,zhook_handle)

  Return

End Subroutine rtlimb_findnextsection
