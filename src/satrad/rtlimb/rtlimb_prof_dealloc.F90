Subroutine rtlimb_prof_dealloc( prof, errorstatus )

  Use rtlimb_const, Only :  &
        errorstatus_success,&
        errorstatus_fatal

  Use rtlimb_types, Only:   &
        profile_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit none

  ! Arguments
  Type(profile_Type), Intent( inout )  :: prof 
  Integer(Kind=jpim), Intent( out )    :: errorstatus    
    
  ! local variables

  Integer(Kind=jpim) :: alloc_status(7)	   ! memory allocation status

  Real(Kind=jprb)    :: zhook_handle

  !--------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_PROF_DEALLOC',0,zhook_handle)

  alloc_status(:) = 0

  Deallocate( prof%p, stat = alloc_status(1) )
  Deallocate( prof%t, stat = alloc_status(2) )
  Deallocate( prof%o3, stat = alloc_status(3) )
  Deallocate( prof%q, stat = alloc_status(4) )
  If ( Associated(prof%z) )   Deallocate( prof%z, stat = alloc_status(5) )
  If ( Associated(prof%cgt) ) Deallocate( prof%cgt, stat = alloc_status(6) )
  If ( Associated(prof%cgw) ) Deallocate( prof%cgw, stat = alloc_status(7) )

  If ( Any(alloc_status(:) /= 0 ) ) Then
     errorstatus = errorstatus_fatal
  Else
     errorstatus = errorstatus_success
  End If

  If (lhook) Call dr_hook('RTLIMB_PROF_DEALLOC',1,zhook_handle)

  Return

End Subroutine rtlimb_prof_dealloc
