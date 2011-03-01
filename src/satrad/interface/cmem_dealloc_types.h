INTERFACE
subroutine cmem_dealloc_types (surfields)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1, Only : jpim     ,jprb
USE YOMCMEMTYPES
USE YOMCMEMPAR
 type( cmem_fields ), intent (inout) :: surfields
end subroutine cmem_dealloc_types
END INTERFACE
