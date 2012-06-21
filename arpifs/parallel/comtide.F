      subroutine comtide(ptide,ksign)

!**** *comtide * - communicate and gather tidal array on one PE

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *call* *comtide(ptide,ksign)*

!        Explicit arguments :  ptide : tidal array (input/output)
!        --------------------  ksign : +1 in sutide.F  -1 in updtide.F

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen 95-03-15

!     Modifications.
!     --------------

!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB   ,NPROCM   ,
     &            NUMVMO   ,NVMODIST
      USE YOMNMIA  , ONLY : NVMOD    ,NTIDL    ,NTIDMAX  ,NVMODPP
      USE YOMTAG   , ONLY : MTAGTIDE
      USE YOMMPI   , ONLY : MREALT

      implicit logical (l)
      real ptide(nvmod,8*(ntidl+1),4*ntidmax)

      real ztide(nvmod,8*(ntidl+1),4*ntidmax)
!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------
      itag = mtagtide
      ibflen = nvmod*8*(ntidl+1)*4*ntidmax

      if (nprocm(1).eq.myseta.and.nprocm(2).eq.myseta) then
        llboth = .true.
        iwaves = 1
      elseif (nprocm(1).eq.myseta.or.nprocm(2).eq.myseta) then
        llboth = .false.
        iwaves = 2
      else
        return
      endif

      imodes=0
      do jm=1,nprocb
        if (numvmo(jm).gt.0) imodes=imodes+1
      enddo

      if (ksign.eq.-1) then

        if (nprocm(1).eq.myseta.and.nvmodist(1,mysetb).eq.1) then
          do jrec=1,iwaves*imodes-1
            call mpe_recv(ztide,ibflen,mrealt,-1,itag,0,0,0,ilrecv,
     &        irecvid,it,ierr)
            if (ierr.lt.0) call abor1(' comtide : Error in mpe_recv')
            if (ilrecv.ne.ibflen) call abor1(' comtide : Error in recv')
            irecv=ilogids(irecvid,nproc,1,1)
            iaset=mod(irecv-1,nproca)+1
            ibset=(irecv-1)/nproca+1
            if (llboth) then
              jlsta=1
              jlend=8*(ntidl+1)
            elseif (nprocm(1).eq.iaset) then
              jlsta=1
              jlend=4*(ntidl+1)
            elseif (nprocm(2).eq.iaset) then
              jlsta=4*(ntidl+1)+1
              jlend=8*(ntidl+1)
            else
              call abor1(' comtide : Inconsistent recv')
            endif

            do jm=2,4*ntidmax
              do jnumvmo=1,numvmo(ibset)
                invmo=nvmodist(jnumvmo,ibset)
                do jl=jlsta,jlend
                  ptide(invmo,jl,jm)=ztide(invmo,jl,jm)
                enddo
              enddo
            enddo
          enddo
        else
          isend=nprocm(1)
          call mpe_send(ptide,ibflen,mrealt,nprcids(isend),mtagtide,0,0,
     &          0,ierr)
          if (ierr.lt.0) call abor1(' comtide : Error in mpe_send')
        endif

      elseif (ksign.eq.+1) then

        itag1 = mtagtide+1
        if (nprocm(1).eq.myseta.and.nvmodist(1,mysetb).eq.1) then

! This processor receives data and distribute it to other PE's

          do jm=1,imodes-1
            isend=nprocm(1)+jm*nproca
            call mpe_send(ptide,ibflen,mrealt,nprcids(isend),itag1,0,0,
     &          0,ierr)
            if (ierr.lt.0) call abor1(' comtide : Error in mpe_send')
          enddo
          if (.not.llboth) then
            do jm=1,imodes
              isend=nprocm(1)+1+(jm-1)*nproca
              call mpe_send(ptide,ibflen,mrealt,nprcids(isend),itag1,0,
     &          0,0,ierr)
              if (ierr.lt.0) call abor1(' comtide : Error in mpe_send')
            enddo
          endif
        else if(nvmodpp.gt.0) then
          call mpe_recv(ptide,ibflen,mrealt,-1,itag1,0,0,0,ilrecv,
     &      irecvid,it,ierr)
          if (ierr.lt.0) call abor1(' comtide : Error in mpe_recv')
          if (ilrecv.ne.ibflen) call abor1(' comtide : Error in recv')
        endif
      endif

      end
