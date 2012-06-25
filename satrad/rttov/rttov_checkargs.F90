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


!INTF

#include "rttov_errorreport.h"


Character(len=80) :: errMessage
Character(len=*), Parameter  :: NameOfRoutine = 'rttov_checkargs '
errorstatus = errorstatus_success

If( rt8_mode ) Then
  If( addaerosl ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "rt8mode=.true. and addaerosl=.true.are not compatible")' )
    Call Rttov_ErrorReport( errorstatus_fatal, errMessage, NameOfRoutine )
  EndIf
  If( addclouds ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "rt8mode=.true. and addclouds=.true.are not compatible")' )
    Call Rttov_ErrorReport( errorstatus_fatal, errMessage, NameOfRoutine )
  EndIf
Endif



End Subroutine
