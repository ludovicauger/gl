#ifdef SGI
#include <sys/signal.h>
#define NSIG 31
      BLOCK DATA mpe_sig_bd
      implicit none

      integer ndevtty
      logical is_interactive
      common /mpe_sig1/ ndevtty, is_interactive
      data ndevtty/999/
      data is_interactive/.FALSE./

      integer, parameter :: nsig = NSIG
      character(len=47) sigdesc(nsig)
      common /mpe_sig2/sigdesc

      data sigdesc(1:19)/
     &'SIGHUP       1     Hangup                      ',
     &'SIGINT       2     Interrupt                   ',
     &'SIGQUIT      3     Quit                        ',
     &'SIGILL       4     Illegal Instruction         ',
     &'SIGTRAP      5     Trace/Breakpoint Trap       ',
     &'SIGABRT      6     Abort                       ',
     &'SIGEMT       7     Emulation Trap              ',
     &'SIGFPE       8     Arithmetic Exception        ',
     &'SIGKILL      9     Killed                      ',
     &'SIGBUS      10     Bus Error                   ',
     &'SIGSEGV     11     Segmentation Fault          ',
     &'SIGSYS      12     Bad System Call             ',
     &'SIGPIPE     13     Broken Pipe                 ',
     &'SIGALRM     14     Alarm Clock                 ',
     &'SIGTERM     15     Terminated                  ',
     &'SIGUSR1     16     User signal 1               ',
     &'SIGUSR2     17     User signal 2               ',
     &'SIGCHLD     18     Child Status Changed        ',
     &'SIGPWR      19     Power Fail/Restart          '/
      data sigdesc(20:31)/
     &'SIGWINCH    20     Window Size Change          ',
     &'SIGURG      21     Urgent Socket Condition     ',
     &'SIGIO       22     input/output possible signal',
     &'SIGSTOP     23     Stopped (signal)            ',
     &'SIGTSTP     24     Stopped (user)              ',
     &'SIGCONT     25     Continued                   ',
     &'SIGTTIN     26     Stopped (tty input)         ',
     &'SIGTTOU     27     Stopped (tty output)        ',
     &'SIGVTALRM   28     Virtual Timer Expired       ',
     &'SIGPROF     29     Profiling Timer Expired     ',
     &'SIGXCPU     30     CPU time limit exceeded     ',
     &'SIGXFSZ     31     File size limit exceeded    '/
      END BLOCK DATA mpe_sig_bd


      SUBROUTINE mpe_sigset(iounit, mpe_me)
      implicit none
      integer iounit, mpe_me, j, ierr, signal
      external mpe_sighand, mpe_sig_bd

      integer ndevtty
      logical is_interactive
      common /mpe_sig1/ ndevtty, is_interactive

      integer, parameter :: nsig = NSIG
      character(len=47) sigdesc(nsig)
      common /mpe_sig2/sigdesc

      logical catch(nsig)
      integer lenenv
      character(len=80) env

      call util_cgetenv('ENVIRONMENT','BATCH',env,lenenv)
      is_interactive = (env(1:lenenv) == 'INTERACTIVE') 
      if (is_interactive) then
         open(ndevtty,file='/dev/tty',status='unknown',err=99)
         goto 100
 99      continue
         write(0,*)"MPE_SIGSET: Couldn't open '/dev/tty'"
         ndevtty = -1
 100     continue
      endif

      catch(:) = .TRUE.

      catch(SIGINT) = .FALSE.
      catch(SIGKILL) = .FALSE.
      catch(SIGALRM) = .FALSE.
      catch(SIGABRT) = .FALSE.
      catch(SIGSTOP) = .FALSE.
      catch(SIGCONT) = .FALSE.
      catch(SIGWINCH) = .FALSE.

      do j=1,nsig
         if (catch(j)) then
            ierr = signal(j, mpe_sighand, -1)
            if (ierr == SIG_ERR) then
               write(0,*)
     $              'MPE_SIGSET: Unable to set signal#',j
               write(0,*)
     $              '            '//sigdesc(j)
            endif
         endif
      enddo

      if (iounit >= 0 .and. mpe_me == 1) then
         write(iounit,*)
     $        'MPE_SIGSET: Catching the following signals:'
         do j=1,nsig
            if (catch(j)) then
               write(iounit,'(1x,a)') trim(sigdesc(j))
            endif
         enddo
         call flush(iounit)
      endif
      END SUBROUTINE mpe_sigset


      SUBROUTINE mpe_sighand(sig)
      implicit none
#include "mpepar.h"
      integer ndevtty
      logical is_interactive
      common /mpe_sig1/ ndevtty, is_interactive

      integer sig, pid, getpid
      call signal(sig, SIG_IGN, -1)
      pid = getpid()
      call mpe_sigprint(0, sig, mpe_me, pid)
      if (is_interactive) then
         call mpe_sigprint(ndevtty, sig, mpe_me, pid)
         call sleep(1000)
      else
         call mpe_sigprint(0, sig, mpe_me, pid)
      endif
      call mpei_abort('*** MPE_SIGHAND ***')
      END SUBROUTINE mpe_sighand


      SUBROUTINE mpe_sigprint(io, sig, mpe_me, pid)
      implicit none
      integer io, sig, mpe_me, pid
      integer, parameter :: nsig = NSIG
      character(len=47) sigdesc(nsig)
      common /mpe_sig2/sigdesc
      if (io >= 0) then
         write(io,*)
     $        'MPE_SIGHAND: Process pid=',pid,
     $        ' ECMWF/IFS proc-id#',mpe_me,
     $        ' has caught signal#',sig
         write(io,*)
     $        '             '//sigdesc(sig)
         write(io,*)
     $        '             dbx -p',pid
         call flush(io)
      endif
      END SUBROUTINE mpe_sigprint
#else
      subroutine dummy_sighand
      end subroutine dummy_sighand
#endif
