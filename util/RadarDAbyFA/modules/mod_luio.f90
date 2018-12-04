      MODULE mod_luio

      use glkind, only : jpim
      use mod_mpi, only : nproc, mxnrproc

      implicit none

! FG (readFA)
      integer(kind=jpim), parameter :: lunfg=7
      character(len=6),parameter :: fnamfg='fort.7'

! new FG (Dump2FA)
      character(len=6),parameter   :: fa1file = 'fort.7'
      character(len=6),parameter   :: fa2file = 'fort.8'
      integer(kind=jpim), parameter :: fa1unit = 7, fa2unit= 8

! POB mode 
      integer(kind=jpim),parameter   :: lunpseudoob=9
      character(len=6),parameter   :: fnampseudoob='fort.9'

! for intpdumpcheck
      integer(kind=jpim), parameter :: luoChckIntp=100
      integer(kind=jpim) :: luoChckIntprec

! for 4Cls
      integer(kind=jpim), parameter :: luoCls4WND=98, luoCls4REF=99

! for parallel i/o
      integer(kind=jpim), dimension(mxnrproc) :: nout, dumpFAluo, dumpGFluo, dumpluo, d2bufluo, verluo

      CONTAINS

      subroutine DefineLuIO(cmode)

      implicit none

      character(len=3), intent(in) :: cmode

      integer(kind=jpim) :: i

      if ( cmode == 'FAL' ) then
      do i=1,nproc
      nout(i)=100+i
      dumpFAluo(i)=150+i
      dumpGFluo(i)=200+i
      enddo
      endif

      if ( cmode == 'BOG' .or. cmode == 'VER' ) then
      do i=1,nproc
      nout(i)=100+i
      dumpluo(i)=150+i
      d2bufluo(i)=200+i
      enddo
      endif

      if ( cmode == 'POB' ) then
      do i=1,nproc
      nout(i)=100+i
      dumpluo(i)=150+i
      dumpGFluo(i)=200+i
      enddo
      endif

      if ( cmode == 'TST' ) then
      do i=1,nproc
      nout(i)=100+i
      dumpluo(i)=150+i
      verluo(i)=200+i
      enddo
      endif

      end subroutine DefineLuIO

      END MODULE mod_luio
