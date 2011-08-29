Interface
Subroutine rttov_skipcommentline( fileunit,readstatus )
  Use parkind1, Only : jpim     ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None
  Integer(Kind=jpim),           Intent(in)  :: fileunit    ! logical unit of file
  Integer(Kind=jpim),           Intent(out) :: readstatus  ! I/O status
End Subroutine
End Interface
