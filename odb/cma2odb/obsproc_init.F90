SUBROUTINE obsproc_init(io, init_bufr)
#include "tsmbkind.h"
USE odbmp, only : ODBMP_myproc
USE yomdb, only : MDIDB
USE YOMCMA   , ONLY : NMXVAR
USE PARCMA   , ONLY : JPMXVAR
USE YOMCT0B, ONLY : LECMWF
implicit none
INTEGER_M, intent(in) :: io
logical  , intent(in) :: init_bufr
logical, save :: obsproc_init_done = .FALSE.
INTEGER_M :: IOLD_NMXVAR
INTEGER_M :: IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE
INTEGER_M :: IDUMMY1, IDUMMY2, IDUMMY3, IDUMMY4
INTEGER_M :: IREQ(2), IRQLEN, IRQ(0), RQV(0), iret
logical LL_canari, LL_readnamelist, LL_increm
if (.not. obsproc_init_done) then
  if (ODBMP_myproc == 1) write(io,*) '*** OBSPROC_INIT ***'

  LL_canari = .FALSE.
  LL_readnamelist = .FALSE.
  LL_increm = .TRUE.
  LECMWF = .TRUE.

  call SUNUMC(io, LL_readnamelist) 

  if (init_bufr) then  
!-- Initialize only if necessary
    CALL setcombu(io)
    CALL subuoctp(io)
    CALL setbufr(io)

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

  call SETCOMCM(io)
 IOLD_NMXVAR = NMXVAR
 NMXVAR      = JPMXVAR
!  write(0,*)'*** OBSPROC_INIT: original NMXVAR=',IOLD_NMXVAR,', new=',NMXVAR
  call SUVNMB(io)
 NMXVAR      = IOLD_NMXVAR
!  write(0,*)'*** OBSPROC_INIT: reset NMXVAR=',NMXVAR

  call SUCMOCTP(io)
  call SUCMA(LL_increm, LL_canari, +abs(MDIDB))

!  write(0,*)'*** OBSPROC_INIT: final NMXVAR=',NMXVAR
  obsproc_init_done = .TRUE.
endif
END SUBROUTINE obsproc_init
