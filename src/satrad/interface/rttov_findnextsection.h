Interface
Subroutine rttov_findnextsection( fileunit,readstatus,section )
  Use rttov_const, Only :   &
        & nsections           ,&
        & lensection ,&
        & section_types 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim),           Intent(in)  :: fileunit
  Integer(Kind=jpim),           Intent(out) :: readstatus
  Character(len=lensection),    Intent(out) :: section
End Subroutine
End Interface
