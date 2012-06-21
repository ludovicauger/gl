      subroutine sutrle(pnm)

!**** *sutrle * - transposition of Legendre polynomials during set-up

!     Purpose.
!     --------
!           transposition of Legendre polynomials during set-up

!**   Interface.
!     ----------
!        *call* *sutrle(pnm)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NTMAX    ,NSMAX    ,NUMP
      USE YOMCT0   , ONLY : NPROC    ,NPRTRW
      USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD
      USE YOMLEG   , ONLY : RPNM     ,NPMT     ,NPMG
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,MYSETW   ,NPROCM   ,
     &            NLATLS   ,NLATLE   ,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGLETR
      USE YOMMPI   , ONLY : MREALT
      USE YOMLAP   , ONLY : MYMS

      implicit logical (l)
      real pnm(nlei3d,nspolegd)

      real, allocatable :: zcombuf(:)
!     ------------------------------------------------------------------

!*       0.    Some initializations.
!              ---------------------



! Perform barrier synchronisation to guarantee all processors have
! completed all previous communication

      if( nproc.gt.1 )then
        call mpe_barrier(ierr)
        if( ierr.ne.0 )then
          call abor1('sutrle: at start, error in mpe_barrier')
        endif
      endif

      allocate (zcombuf(ncombflen))

      do jroc=1,nprtrw-1

        lladmsg = .false.
        itag = mtagletr

!*     Define PE to which data have to be sent and PE from which
!*     data have to be received

        isend = mysetw-jroc
        irecv = mysetw+jroc
        if (isend.le.0) isend = isend+nprtrw
        if (irecv.gt.nprtrw)     irecv = irecv-nprtrw
        irecset = irecv
        isendset = isend
        call set2pe(isend,0,0,isend,mysetv)
        call set2pe(irecv,0,0,irecv,mysetv)

!*   copy data to be sent into zcombuf

        ipos=0
        do jm=0,nsmax
          if (isendset.eq.nprocm(jm)) then
            inentr = (nlatle(mysetw)-nlatls(mysetw)+1)*(ntmax-jm+2)
            if (ipos + inentr.lt.ncombflen) then
              do jgl=nlatls(mysetw),nlatle(mysetw)
                jglloc = jgl - nlatls(mysetw) + 1
                do jn=1,ntmax-jm+2
                  ipos = ipos + 1
                  zcombuf(ipos)=pnm(jglloc,npmg(jm)+jn)
                enddo
              enddo
            else
              do jgl=nlatls(mysetw),nlatle(mysetw)
                jglloc = jgl - nlatls(mysetw) + 1
                do jn=1,ntmax-jm+2
                  ipos = ipos + 1
                  zcombuf(ipos)=pnm(jglloc,npmg(jm)+jn)
                  if (ipos.eq.ncombflen) then
                    call mpe_send(zcombuf,ipos,mrealt,
     &               nprcids(isend),itag,0,0,0,ierr)
                    ipos = 0
                    itag = itag + 1
                    llexact=jgl.eq.nlatle(mysetw).and.jn.eq.ntmax-jm+2
                    if (.not.llexact) lladmsg = .true.
                  endif
                enddo
              enddo
            endif
          endif
        enddo

!*   send message (if not empty or if message has been split)

        if (ipos.gt.0 .or. lladmsg) then
          call mpe_send(zcombuf,ipos,mrealt,nprcids(isend),itag,0,0,0,
     &        ierr)
        endif

        ilrec = 0
        itag = mtagletr
        if (nump.gt.0 .and. nlatle(irecset).ge.nlatls(irecset)) then

!*   receive message (if not empty)

          call mpe_recv(zcombuf,ncombflen,mrealt,nprcids(irecv),itag,
     &        0,0,0,ilrec,irecd,itagr,ierr)

!*   copy data from buffer to rpnm

          ipos=0
          do jmloc=1,nump
            jm = myms(jmloc)
            inentr = (nlatle(irecset)-nlatls(irecset)+1)*(ntmax-jm+2)
            if (ipos + inentr.lt.ncombflen) then
              do jgl=nlatls(irecset),nlatle(irecset)
                do jn=1,ntmax-jm+2
                  ipos = ipos + 1
                  rpnm(jgl,npmt(jm)+jn) = zcombuf(ipos)
                enddo
              enddo 
            else
              do jgl=nlatls(irecset),nlatle(irecset)
                do jn=1,ntmax-jm+2
                  ipos = ipos + 1
                  rpnm(jgl,npmt(jm)+jn) = zcombuf(ipos)
                  if (ipos.eq.ncombflen) then
                    itag = itag + 1
                    call mpe_recv(zcombuf,ncombflen,mrealt,
     &                  nprcids(irecv),itag,0,0,0,ilrec,irecd,itagr,
     &                  ierr)
                    ipos = 0
                  endif
                enddo
              enddo 
            endif
          enddo

!*    check received message length

          if (ilrec.ne.ipos) then
            call abor1(' sutrle:received message length does not match')
          endif
        endif

! Perform barrier synchronisation to guarantee all processors have
! completed communication for this jroc loop iteration

        call mpe_barrier(ierr)
        if( ierr.ne.0 )then
          call abor1('sutrle: jroc loop, error in mpe_barrier')
        endif

      enddo

!*    copy data from pnm to rpnm

      do jmloc=1,nump
        im = myms(jmloc)
        do jgl=nlatls(mysetw),nlatle(mysetw)
          iglloc = jgl-nlatls(mysetw)+1
          do jn=1,ntmax-im+2
            rpnm(jgl,npmt(im)+jn) = pnm(iglloc,npmg(im)+jn)
          enddo
        enddo
      enddo 

      deallocate (zcombuf)

      end
