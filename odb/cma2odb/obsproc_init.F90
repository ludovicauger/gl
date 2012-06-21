SUBROUTINE obsproc_init(io)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odbmp, only : ODBMP_myproc
USE yomdb
USE YOMCT0B, ONLY : LECMWF
implicit none
INTEGER(KIND=JPIM), intent(in) :: io
logical, parameter :: init_bufr = .TRUE.
logical, save :: obsproc_init_done = .FALSE.
INTEGER(KIND=JPIM) :: IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE
INTEGER(KIND=JPIM) :: IDUMMY1, IDUMMY2, IDUMMY3, IDUMMY4
INTEGER(KIND=JPIM) :: IREQ(2), IRQLEN, IRQ(0), RQV(0), iret, ion
logical :: LL_canari, LL_readnamelist, LL_increm, LL_opened
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('OBSPROC_INIT',0,ZHOOK_HANDLE)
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
     & IDUMMY1 ,IDUMMY2 ,IDUMMY3,IDUMMY4   ) ! From EMOSLIB 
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
IF (LHOOK) CALL DR_HOOK('OBSPROC_INIT',1,ZHOOK_HANDLE)

#ifdef NOT_REALLY_USED_HERE
CONTAINS

FUNCTION xfree_iounit(file,opened) RESULT(kunit)
implicit none
INTEGER(KIND=JPIM) :: j, kunit
character(len=*), intent(in), optional :: file 
logical, intent(out), optional :: opened
logical :: LLopened, LLopened_file
REAL(KIND=JPRB) :: ZHOOK_HANDLE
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
