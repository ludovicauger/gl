SUBROUTINE obsproc_init(io)
#include "tsmbkind.h"
USE odbmp, only : ODBMP_myproc
USE yomdb
USE YOMCT0B, ONLY : LECMWF
implicit none
INTEGER_M, intent(in) :: io
logical, parameter :: init_bufr = .TRUE.
logical, save :: obsproc_init_done = .FALSE.
INTEGER_M :: IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE
INTEGER_M :: IDUMMY1, IDUMMY2, IDUMMY3, IDUMMY4
INTEGER_M :: IREQ(2), IRQLEN, IRQ(0), RQV(0), iret, ion
logical LL_canari, LL_readnamelist, LL_increm, LL_opened
if (.not. obsproc_init_done) then
!-- reduce output
  if (ODBMP_myproc == 1) then
    ion = io
  else
    ion = 6
  endif
  write(ion,*) '*** OBSPROC_INIT ***'

  LL_canari = .FALSE.
  LL_readnamelist = .FALSE.
  LL_increm = .TRUE.

  call SUNUMC(ion, LL_readnamelist) 

  if (init_bufr) then  
!-- Initialize only if necessary
    CALL setcombu(ion)
    CALL subuoctp(ion)
    CALL setbufr(ion)

#ifdef OBSOLETE
    IBIGVALU = 0
    ISPEEDUP = 1 ! Always recalculate the pointers
!    ISPEEDUP = 0 ! Do not recalculate the pointers
    INEWKEY  = 0
    CALL BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY) ! From EMOSLIB
#else
    IBIGVALU = 0
    ISPEEDUP = 0
    INEWKEY  = 0
    IBIGVALUE= 0
    IDUMMY1  = 0
    IDUMMY2  = 0
    IDUMMY3  = 0
    IDUMMY4  = 0
!        call BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY) ! From EMOSLIB
    call BUSET(IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE,&
   &           IDUMMY1 ,IDUMMY2 ,IDUMMY3,IDUMMY4   ) ! From EMOSLIB
#endif

!  IREQ(1) = 1 ! Original obs. w/o quality control
!  IREQ(2) = 2 ! Partial expansion
!  IRQLEN = min(size(IRQ), size(RQV))
!  CALL BUSRQ(IREQ, IRQLEN, IRQ, RQV, iret)
  endif

  call SETCOMCM(ion)
  call SUVNMB(ion)
  call SUCMOCTP(ion)
  call SUCMA(LL_increm, LL_canari, +abs(MDIDB))

  obsproc_init_done = .TRUE.
endif

#ifdef NOT_REALLY_USED_HERE
CONTAINS

FUNCTION xfree_iounit(file,opened) RESULT(kunit)
implicit none
INTEGER_M :: j, kunit
character(len=*), intent(in), optional :: file 
logical, intent(out), optional :: opened
logical LLopened, LLopened_file
if (present(opened)) opened=.FALSE.
if (present(file)) then
  INQUIRE(file=file, opened=LLopened, number=kunit)
  if (LLopened) then
    if (present(opened)) opened=.TRUE.
    return
  endif
endif
kunit = -1
do j=99, 0, -1
  INQUIRE(unit=j, opened=LLopened)
  if (.not.LLopened) then
    kunit = j
    return
  endif
enddo
END FUNCTION xfree_iounit
#endif

END SUBROUTINE obsproc_init
