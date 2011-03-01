INTERFACE
subroutine cmem_alloc_types (nprof,surfields)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1, Only : jpim ,jprb
USE YOMCMEMTYPES
USE YOMCMEMPAR
 integer(kind=jpim), intent(in) :: nprof
 type( cmem_fields ), intent (inout) :: surfields
 Integer(Kind=jpim), Parameter :: n_ios = 100
end subroutine cmem_alloc_types
END INTERFACE
