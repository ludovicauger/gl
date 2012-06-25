Interface
Subroutine rttov_checkargs( &
      & addinterp,      &
      & addsun,         &
      & addaerosl,      &
      & addclouds,      &
      & errorstatus     &
)
Use parkind1, only : jpim, jprb
Use rttov_const, only: errorstatus_success, errorstatus_fatal, rt8_mode
Implicit None
Logical, Intent(in) :: addinterp, addsun, addaerosl, addclouds
Integer(Kind=jpim), Intent(out) :: errorstatus
End Subroutine
End Interface
