      subroutine comtim

!**** *comtim*

!     Purpose.
!     --------
!        Handles compute and communication diagnostics

!**   Interface.
!     ----------
!        *call* *comtim

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------

!     Externals. 
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF* 

!     Modifications.
!     --------------
!        Original : 1995-10-01
!     ------------------------------------------------------------------



      USE PARDIM   , ONLY : JPCOMTIM
      USE YOMCT0   , ONLY : NPROC
      USE YOMLUN   , ONLY : NULTIM
      USE YOMTAG   , ONLY : MTAGTIME
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMARI   ,TIMCOM
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC


      implicit logical (l)

      real zrebuf(2*jpcomtim)

      logical     :: llnotpe1=.false.

!   Send compute and communication timing information to PE1

      if (myproc.ne.1) then
        do j=1,jpcomtim
          zrebuf(j) = timari(j)
          zrebuf(j+jpcomtim) = timcom(j)
        enddo

        isend=1
        ilsend=2*jpcomtim
        itag = mtagtime
        call mpe_send(zrebuf,ilsend,mrealt,nprcids(isend),itag,0,0,0,
     &                ierr)
        if (ierr.lt.0) call abor1(' comtim : error in mpe_send')
      else

!   PE1 receives all data and print out diagnostics

        ilbuf= 2*jpcomtim
        zprlmx = 0
        zsqsum = 0
        zeffmin = 100.
        zeffmax = 0.
        zmaxgp = 0
        ztotgp = 0

        do jroc=1,nproc
          itag = mtagtime
          if (llnotpe1) then
            call mpe_recv(zrebuf,ilbuf,mrealt,nprcids(jroc),itag,0,
     &                    0,0,ilrecv,ircvid,ircvtg,ierr)
            if (ierr.lt.0) call abor1(' comtim: error in mpe_recv')
            do i=1,jpcomtim
              timari(i)=zrebuf(i)
              timcom(i)=zrebuf(i+jpcomtim)
            enddo
          endif
          llnotpe1=.true.

          ztotgp = ztotgp + timari(7)
          zmaxgp = max(zmaxgp,timari(7))
          if (.true.) then
            write(nultim,998) jroc, (timari(i),i=1,9)
 998        format(' jproc= ', i4/ ' timari= ',9f8.3)
            write(nultim,997)  (timcom(i),i=1,8)
 997        format( ' timcom= ',8f8.3)
          endif
          zcomtot = timcom(1)+timcom(2)+timcom(3)+timcom(4)+timcom(5)+
     &              timcom(6)+timcom(7)+timcom(8)
          zprlmx = max(zprlmx,timari(1))
          zsqsum = zsqsum + timari(1)-zcomtot
          zeffnod =(100.*(timari(1)-zcomtot))/(timari(1))
          zeffmin = min(zeffmin,zeffnod)
          zeffmax = max(zeffmax,zeffnod)
        enddo

! Write global diagnostics 

        write(nultim,*) 'times in timari '
        write(nultim,*) '           total  ltinvh  scan2h  ltdirh',
     &    '   spch   fourier gridpt   diag   iopack'
        write(nultim,*) 'times in timcom '
        write(nultim,*) '          spnorm  trmtol  trltom  trltog',
     &    '  trgtol  trmtos  trstom  semi-l'
        zrldinb = zmaxgp/ztotgp*nproc
        zrldinb = (zrldinb - 1.0) * 100.
        write(nultim,995) zrldinb
 995    format(' load imbalance in grid-point space ',f6.2, ' % ')
        zspeedu = zsqsum/zprlmx
        zeffic = 100. * zspeedu/real(nproc)

        write(nultim,996) zeffmin,zeffmax,zsqsum
 996    format(' minimal. node efficiency = ', f6.2/
     &         ' maximal node efficiency = ', f6.2/
     &         ' estimate for total sequential time = ', f8.3)

        write(nultim,999) nproc, zprlmx, zspeedu, zeffic
 999    format(' nproc = ', i4/ ' time for parallel execution =',
     &         f8.3/ ' speedup = ', f6.2/ ' efficiency = ', f6.2)

      endif

      return
      end
