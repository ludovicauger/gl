SUBROUTINE obsproc_init(io)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odbmp, only : ODBMP_myproc
USE yomdb
USE YOMCT0, ONLY : LECMWF
implicit none
INTEGER(KIND=JPIM), intent(in) :: io
logical, parameter :: init_bufr = .TRUE.
logical, save :: obsproc_init_done = .FALSE.
INTEGER(KIND=JPIM) :: IDUMMY1, IDUMMY2, IDUMMY3, IDUMMY4
INTEGER(KIND=JPIM) :: ion
logical :: LL_opened
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "sucmaf.intfb.h"
#include "setcomcm.intfb.h"
#include "setbufr.intfb.h"
#include "sunumc1.intfb.h"
#include "subuoctp.intfb.h"
#include "setcombu.intfb.h"

IF (LHOOK) CALL DR_HOOK('OBSPROC_INIT',0,ZHOOK_HANDLE)
if (.not. obsproc_init_done) then
!-- reduce output
  if (ODBMP_myproc == 1) then
    ion = io
  else
    ion = 6
  endif

  if (ODBMP_myproc <= 1) then
    write(ion,*) '*** OBSPROC_INIT ***'
  endif

  call SUNUMC1(ion) 

  if (init_bufr) then  
!-- Initialize only if necessary
    CALL setcombu(ion)
    CALL subuoctp(ion)
    CALL setbufr(ion)
  endif

  call SETCOMCM(ion)
! call SUCMOCTP(ion)
  call SUCMAF(+abs(MDIDB))

  obsproc_init_done = .TRUE.
endif
IF (LHOOK) CALL DR_HOOK('OBSPROC_INIT',1,ZHOOK_HANDLE)

#ifdef NOT_REALLY_USED_HERE
CONTAINS

FUNCTION xfree_iounit(file,opened) RESULT(kunit)
implicit none
INTEGER(KIND=JPIM) :: j, kunit
character(len=*), intent(in), optional :: file 
logical, intent(out), optional :: opened
logical :: LLopened, LLopened_file
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('XFREE_IOUNIT',0,ZHOOK_HANDLE)
if (present(opened)) opened=.FALSE.
if (present(file)) then
  INQUIRE(file=file, opened=LLopened, number=kunit)
  if (LLopened) then
    if (present(opened)) opened=.TRUE.
    IF (LHOOK) CALL DR_HOOK('XFREE_IOUNIT',1,ZHOOK_HANDLE)
    return
  endif
endif
kunit = -1
do j=99, 0, -1
  INQUIRE(unit=j, opened=LLopened)
  if (.not.LLopened) then
    kunit = j
    IF (LHOOK) CALL DR_HOOK('XFREE_IOUNIT',1,ZHOOK_HANDLE)
    return
  endif
enddo
IF (LHOOK) CALL DR_HOOK('XFREE_IOUNIT',1,ZHOOK_HANDLE)
END FUNCTION xfree_iounit
#endif

END SUBROUTINE obsproc_init
