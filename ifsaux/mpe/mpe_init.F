      subroutine mpe_init(ldtrmsg,kerror)
C
C**** *MPE_INIT * - Initialize MPE package
C
C     Purpose.  Initialize MPE package
C     --------
C
C
C**   Interface.
C     ----------
C        *CALL* *MPE_INIT(...)*
C
C        Explicit arguments :
C        --------------------
C
C        Input arguments:
C        LDTRMSG - trace messages
C        Output arguments:
C        KERROR  - error code
C
C
C        Implicit arguments :
C        --------------------
C
C     Method.
C     -------
C        See documentation
C
C     Externals.
C     ----------
C
C     Reference.
C     ----------
C        None yet
C
C     Author.
C     -------
C        M.Hamrud   *ECMWF*
C
C     Modifications.
C     --------------
C        Original : 1994-11-11
c        S.Saarinen 1995-05-16 PM5 #ifdef
c        S.Saarinen 1995-05-17 MPI_init() added
c                              mpei_cgetenv() [C-code interface] added &
c                                hardcoded pathname thus removed
c                              rtc() --> iusrcl()
c                              mpe_sizeof initialization added
c                              mpei_igetenv() added for trace IOUNIT
c        G.Mozdzynski 1997-10-21 MPI buffer handling added
C
C     -----------------------------------------------------------------
C
CC    implicit none
#include "mpepar.h"
#include "yommpe.h"
#include "yommped.h"
      logical ldtrmsg
      integer kerror
      integer mpe_myrank,imyrank
      character*80 clfname
      character*76 clprefix 
C
C     ENVIRONMENT VARIABLE MBX_SIZE SPECIFIES MAILBOX BUFFER SIZE IN BYTES
C
      CHARACTER*16 C_MBX_SIZE
C
      integer      ilenprefix
      INTEGER I_MBX_SIZE,IBUFF,IERR
c
c     -----------------------------------------------------------------
c
c      
c*       1.   Initialize basic message passing package.
c             -----------------------------------------
c
      mpe_sizeof(jpe_byte)    = 1
      mpe_sizeof(jpe_integer) = jpintbyt
      mpe_sizeof(jpe_real)    = jpreabyt
      mpe_sizeof(jpe_double)  = jpdoubyt
      mpe_sizeof(jpe_logical) = jplogbyt
      mpe_sizeof(jpe_int4)    = jpint4byt
#ifdef MPI
      call MPI_init(kerror)
      call MPI_comm_rank(MPI_COMM_WORLD, mpe_me, kerror)
      mpe_me = mpe_me + 1
      call MPI_comm_size(MPI_COMM_WORLD, mpe_numproc, kerror)
#endif
c
c     -----------------------------------------------------------------
c
c*       2.   Initialize mpe.
c             ---------------
c
c*       2.1  Tracing option.
c
      ltracmsg = ldtrmsg .and. mpe_numproc .gt. 1
      if(ltracmsg) then
c--         ntrunit = 91
         call util_igetenv('MPE_TRACE_IOUNIT',91,ntrunit)
         nmsgpnt = 0
         imyrank = mpe_myrank()
c         write(clfname,'(a,i4.4)') '/tmp/nar/mpelib',imyrank
         call util_cgetenv('MPE_TRACE','mpelib',clprefix,ilenprefix)
         write(clfname,'(a,i4.4)') clprefix(1:ilenprefix),imyrank
#ifdef DEBUG
         print *,imyrank,': Opening tracefile "'//
     $        clfname//'" ...'
#endif
         open(ntrunit,file=clfname,status='unknown')
         ninitim = 0
#ifdef DEBUG
         write(ntrunit,'(a12,1x,a12,2(1x,a4),1x,a7,1x,a1,1x,a6)') 
     $        'TimeStamp',
     $        'Procedure : ',' ME ','DEST','COUNT','T','TAG'
#ifdef SGI
         call flush(ntrunit)
#endif
#endif
      endif   
c
c     -----------------------------------------------------------------
c
c*       3.   Buffer allocation
c             -----------------
c
#ifdef MPI
      CALL GETENV('MBX_SIZE',C_MBX_SIZE)
      IF( C_MBX_SIZE(1:1).EQ. " ".OR. C_MBX_SIZE(1:1).EQ."0" )THEN
        LBSEND=.FALSE.
        NBUFFMPI=0
      ELSE
        READ(C_MBX_SIZE,*,ERR=1000) I_MBX_SIZE
        IBUFF=I_MBX_SIZE/JPREABYT
        ALLOCATE(BUFFMPI(IBUFF))
        CALL MPI_BUFFER_ATTACH(BUFFMPI(1),I_MBX_SIZE,IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('MPE_INIT: ERROR IN MPI_BUFFER_ATTACH')
        ENDIF
#ifdef DEBUG
         print *,imyrank,': allocating attached buffer ',I_MBX_SIZE,
     $        ' bytes '
#endif
        LBSEND=.TRUE.
        NBUFFMPI=I_MBX_SIZE
      ENDIF
#endif

c
c     -----------------------------------------------------------------
c
c*       4.   Return values
c             -------------
c
      kerror=0
c
c     -----------------------------------------------------------------
c
      return
 1000 CALL ABOR1('MPE_INIT: INVALID NON-INTEGER VALUE OF MBX_SIZE')
      end      
             
         
      
