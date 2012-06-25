SUBROUTINE addviewdb(cdname, cdview, ldabort, ldenforce, kit, kvhandle)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odbgetput, only : ODB_addview
USE odbmp
USE yomdb
USE oml_mod
implicit none

INTERFACE
#include "getactivedb.h"
END INTERFACE

character(len=*), intent(in) :: cdname, cdview
logical  , intent(in)  :: ldabort, ldenforce
INTEGER(KIND=JPIM), intent(in) :: kit ! my thread id
INTEGER(KIND=JPIM), intent(out) :: kvhandle

TYPE :: viewlist_t
   INTEGER(KIND=JPIM) ::  handle, mytid
   INTEGER(KIND=JPIM) :: vhandle
   CHARACTER(LEN=128) :: view
   CHARACTER(LEN=32)  :: dbname
   TYPE (viewlist_t), POINTER :: next
END TYPE viewlist_t

logical :: LLfound
INTEGER(KIND=JPIM) :: ihandle
INTEGER(KIND=JPIM), save :: vcount = 0
TYPE (viewlist_t), save, POINTER :: v, vlast
TYPE (viewlist_t), POINTER :: pv
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ADDVIEWDB',0,ZHOOK_HANDLE)

!$ CALL OML_SET_LOCK

ihandle = getactivedb(kit=kit)

kvhandle = 0

if (vcount == 0) then
  nullify(v)
  nullify(vlast)
endif

LLfound = .FALSE.
pv => v
LOOP: do while (associated(pv))
  if ( pv%handle == ihandle .AND. pv%mytid == kit .AND. &
     & pv%view == cdview .AND. &
     & pv%dbname == cdname) then 
    LLfound = .TRUE.
    kvhandle = pv%vhandle
    if (.not. ldenforce) goto 9999
    exit LOOP
  endif
  pv => pv%next
enddo LOOP

if (.not. LLfound) then
  allocate(pv)

  if (associated(vlast)) then
    vlast%next => pv
  else
    v => pv
  endif
  vlast => pv

  pv%handle = ihandle
  pv%mytid = kit
  pv%vhandle = ODB_addview(ihandle, cdview, abort=ldabort)
  pv%view = cdview
  pv%dbname = cdname
  nullify(pv%next)

  kvhandle = pv%vhandle

  vcount = vcount + 1

  if (ODBMP_myproc == 1) write(0,'(1x,a,2i5,i12,i4)') &
    'ADDVIEWDB("'//trim(cdview)//'" : db="'//trim(cdname)//&
     '") : total#, dbhandle, viewhandle, thread-id =',&
     vcount, ihandle, kvhandle, kit
endif


if (L_debug .and. ODBMP_myproc == 1) then
  write(0,*)'*** addviewdb("'//trim(cdview)//'") : ',ihandle,vcount,ldenforce
  pv => v
  do while (associated(pv))
     write(0,*) '"'//trim(pv%view)//'" : handle = ', pv%handle
     pv => pv%next
  enddo
endif

9999 continue

!$ CALL OML_UNSET_LOCK

IF (LHOOK) CALL DR_HOOK('ADDVIEWDB',1,ZHOOK_HANDLE)

END SUBROUTINE addviewdb
