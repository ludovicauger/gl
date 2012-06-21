      subroutine slrset

!**** *SLRSET * - Routine to initialize parallel environment

!     Purpose.
!     --------
! initialise communication tables and test

!**   Interface.
!     ----------
!        *CALL* *SLRSET *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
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
!        Modified 97-06-05 G. Mozdzynski : New semi-lagrangian communication
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NPROCL   ,NSTA     ,
     &            NONL     ,NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NSLSTA   ,
     &            NSLONL   ,NSLOFF   ,NSLSTLAT ,NSLSTLON ,NRLSTLAT ,
     &            NRLSTLON ,NSENDNUM ,NRECVNUM ,NSLCOMM  ,NASLB1   ,
     &            NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,NCOMBFLEN,
     &            NSLPROCS ,NSLPROCSMX,NSLMPBUFSZ
      USE YOMTAG   , ONLY : MTAGSLAG
      USE YOMMPI   , ONLY : MINTET
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LOUTPUT  ,
     &            LMPDIAG
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGENL   ,
     &            NDLON
      USE YOMSC2   , ONLY : NSLWIDE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG

      IMPLICIT LOGICAL (L)
      integer irtpro(naslb1), istpro(naslb1)
      integer ixtpro(naslb1), ixtlat(naslb1), ixtlon(naslb1)
      integer islbuf(naslb1), ipproc(ndlon)
      integer ipcnt(nproca*nprocb)
      integer icombuf(2*naslb1)

! set receive list length to zero, and process list to -1

      irload=0
      isload=0

      do jn=1,naslb1
        islbuf(jn)=-1
      enddo

! Determine a-set range of interest, beware of split polar mimics,
! which might increase the search range

      ifl=max(max(ndgsag,myfrstactlat-nslwide)-nfrstloff,-nslwide)
      ill=min(min(ndgeng,mylstactlat +nslwide)-nfrstloff,ndgenl+nslwide)

      ifrstaset=nprocl(ifl+nfrstloff)
      if (ifrstaset.gt.1) then
        if (ifl+nfrstloff.le.nlstlat(ifrstaset-1)) ifrstaset=ifrstaset-1
      endif
      ilstaset=nprocl(ill+nfrstloff)
      if (ilstaset.lt.nproca) then
        if (ill+nfrstloff.ge.nfrstlat(ilstaset+1)) ilstaset=ilstaset+1
      endif

! set blocks to loop over

      do jaset=ifrstaset,ilstaset

! determine maximum and minimum extent of data to consider
! choice between halo and block sizes

        ifrstl=max(ifl,nfrstlat(jaset)-nfrstloff)
        ilstl=min(ill,nlstlat (jaset)-nfrstloff)

        do jn=ifl,ill

          ig=jn+nfrstloff

! correct for poles

          if (ig.eq.-1) then
            ilat=2-nfrstloff
          elseif (ig.eq.0) then
            ilat=1-nfrstloff
          elseif (ig.eq.ndglg+1) then
            ilat=ndglg-nfrstloff
          elseif (ig.eq.ndglg+2) then
            ilat=ndglg-1-nfrstloff
          else
            ilat=jn
          endif

! check within current range

          if (ifrstl.le.ilat.and.ilat.le.ilstl) then
            if (NSLONL(jn).ne.0) then
              ilatg=nptrfrstlat(jaset)+ilat+nfrstloff-nfrstlat(jaset)
              do jla=1,ndlon
                ipproc(jla)=0
              enddo
              do jlp=1,nprocb
                igs=nsta(ilatg,jlp)
                igf=igs+nonl(ilatg,jlp)-1
                do jla=igs,igf
                  ipproc(jla)=(jlp-1)*nproca+jaset
                enddo
              enddo

! now set islbuf to contain processor numbers

              ids=NSLSTA(jn)
              idf=NSLONL(jn)+ids-1
              ista=NSLOFF(jn)
              do jla=ids,idf
                ipasa=mod(jla-1+nloeng(ig),nloeng(ig))+1
                if (ipproc(ipasa).lt.0.or.ipproc(ipasa).gt.nproc )then
                  call abor1(' slrset : ipproc(ipasa) invalid')
                endif
                if (ipproc(ipasa).gt.0) then
                  islbuf(jla-ids+ista+1)=ipproc(ipasa)
                endif
              enddo
            endif
          endif

        enddo

      ENDDO

      do jn=ifl,ill
        ig=jn+nfrstloff
        ids=NSLSTA(jn)
        idf=NSLONL(jn)+ids-1
        if (NSLONL(jn).ne.0) then
          ista=NSLOFF(jn)
          do jd=ids,idf
            isproc=islbuf(jd-ids+ista+1)
            if (isproc.ne.myproc) then
              idr=jd
              idr=mod(idr-1+nloeng(ig),nloeng(ig))+1
              irload=irload+1
              if( irload.gt.naslb1 )then
                call abor1(' slrset ixt arrays too small')
              endif
              ixtpro(irload)=isproc
              if( ig.lt.ndgsag.or.ig.gt.ndgeng )then
                call abor1(' slrset: ig.lt.ndgsag.or.ig.gt.ndgeng')
              endif
              ixtlat(irload)=ig
              if( idr.lt.1.or.idr.gt.nloeng(ig) )then
                call abor1(' slrset: idr.lt.1.or.idr.gt.nloeng(ig)')
              endif
              ixtlon(irload)=idr
            endif
          enddo
        endif
      enddo


! send receive list (lat,lon) to sending processors, but first
! get receive list into ascending processor order


      do jroc=1,nproca*nprocb
        ipcnt(jroc)=0
      enddo

      do jr=1,irload
        ipcnt(ixtpro(jr))=ipcnt(ixtpro(jr))+1
      enddo

      ioff=0
      do jroc=1,nproca*nprocb
        if (ipcnt(jroc).ne.0) then
          do jr=1,irload
            if (ixtpro(jr).eq.jroc) then
              ioff=ioff+1
              if( ioff.gt.naslb1 )then
                call abor1(' slrset irt/nrlst arrays too small')
              endif
              irtpro  (ioff)=ixtpro(jr)
              nrlstlat(ioff)=ixtlat(jr)
              nrlstlon(ioff)=ixtlon(jr)
            endif
          enddo
        endif
      enddo

      if (nproc.gt.1) then

! now send recv list to processors my processor wants halo data from,
! for other processors send a one word message to indicate no halo
! data required.

        ioff=0
        do jroc=1,nproca*nprocb
          if (ipcnt(jroc).ne.0) then
            ipos=0
            do jr=1,ipcnt(jroc)
              ioff=ioff+1
              ipos=ipos+1
              icombuf(ipos)=nrlstlat(ioff)
              ipos=ipos+1
              icombuf(ipos)=nrlstlon(ioff)
            enddo
            if( ipos.gt.2*naslb1 )then
              call abor1(' slrset icombuf array too small on send')
            endif
            itag=mtagslag
            call mpe_send(icombuf,ipos,mintet,nprcids(jroc),
     &       itag,0,0,0,ierr)
            if (ierr.lt.0) then
              call abor1(' slrset: Error in mpe_send my recv info')
            endif
          else
            itag=mtagslag
            ilen=1
            icombuf(1)=-999999999
            call mpe_send(icombuf,ilen,mintet,nprcids(jroc),
     &       itag,0,0,0,ierr)
            if (ierr.lt.0) then
              call abor1(' slrset: Error in mpe_send null info')
            endif
          endif
        enddo

! now receive send list

        do jroc=1,nproca*nprocb
          itag=mtagslag
          ilen=naslb1*2
          call mpe_recv(icombuf,ilen,mintet,nprcids(jroc),
     &     itag,0,0,0,ilrecv,ircvid,ircvtg,ierr)
          if (ierr.lt.0) then
            call abor1(' slrset: Error in mpe_recv my send info')
          endif
          if( ilrecv.gt.1 )then
            if( mod(ilrecv,2).ne.0 )then
              call abor1(' slrset: message length not a multiple of 2')
            endif
            ipos=0
            do js=1,ilrecv/2
              isload=isload+1
              if( isload.gt.2*naslb1 )then
                call abor1(' slrset ist/nslst arrays too small')
              endif
              istpro(isload)=jroc
              ipos=ipos+1
              nslstlat(isload)=icombuf(ipos)
              ipos=ipos+1
              nslstlon(isload)=icombuf(ipos)
            enddo
            if( ipos.gt.2*naslb1 )then
              call abor1(' slrset icombuf array too small on receive')
            endif
          endif
        enddo

      endif

! optional diagnostic output of message tables

      if (loutput.and.lmpdiag) write(nulout,*) ' buffer sizes ',isload,
     &   irload

! sort into table pointers

      do jn=1,nproca*nprocb+1
        nsendnum(jn)=0
        nrecvnum(jn)=0
      enddo

      if (isload.gt.0) then
        do jval=1,isload
          if (loutput.and.lmpdiag) write(nulout,520)
     &     jval,istpro(jval),nslstlat(jval),nslstlon(jval)
 520      format(1x,' STABLE ',i4,1x,i4,1x,i4,1x,i4)
          nsendnum(istpro(jval))=nsendnum(istpro(jval))+1
        enddo
      endif

      if (irload.gt.0) then
        do jval=1,irload
          if (loutput.and.lmpdiag) write(nulout,540)jval,irtpro(jval),
     &     nrlstlat(jval),nrlstlon(jval)
 540      format(1x,' RTABLE ',i4,1x,i4,1x,i4,1x,i4)
          nrecvnum(irtpro(jval))=nrecvnum(irtpro(jval))+1
        enddo
      endif

      irpt=1
      ispt=1
      ismax=-1
      ismin=isload
      irmax=-1
      irmin=irload
      irnc=0
      isnc=0

      do jn=1,nproca*nprocb
        if (loutput.and.lmpdiag) write(nulout,*) ' processor ',myproc,
     &      jn,' sends ',nsendnum(jn),' recvs ',nrecvnum(jn)

        if (nrecvnum(jn).gt.0) then
          irnc=irnc+1
          if (nrecvnum(jn).gt.irmax) irmax=nrecvnum(jn)
          if (nrecvnum(jn).lt.irmin) irmin=nrecvnum(jn)
        endif
        if (nsendnum(jn).gt.0) then
          isnc=isnc+1
          if (nsendnum(jn).gt.ismax) ismax=nsendnum(jn)
          if (nsendnum(jn).lt.ismin) ismin=nsendnum(jn)
        endif
        irset=irpt
        irpt=irpt+nrecvnum(jn)
        nrecvnum(jn)=irset
        isset=ispt
        ispt=ispt+nsendnum(jn)
        nsendnum(jn)=isset
      enddo
      nrecvnum(nproca*nprocb+1)=irpt
      nsendnum(nproca*nprocb+1)=ispt

      if (loutput.and.lmpdiag) then
        write(nulout,*) ' minfo total send size ',ispt
        write(nulout,*) ' minfo total recv size ',irpt
        write(nulout,*) ' minfo send ',isnc,' max/min ',ismax,ismin
        write(nulout,*) ' minfo recv ',irnc,' max/min ',irmax,irmin

        do jn=1,nproca*nprocb+1
          write(nulout,*) ' processor pointer ',myproc,jn,' sends ',
     &     nsendnum(jn),' recvs ',nrecvnum(jn)
        enddo
      endif

! determine how many processors we need to communicate with

      islprocs=0
      do jn=1,nproca*nprocb
        if( nrecvnum(jn+1)-nrecvnum(jn).gt.0 .or.
     &      nsendnum(jn+1)-nsendnum(jn).gt.0 )then
          islprocs=islprocs+1
        endif
      enddo
      nslprocs=islprocs

! initialise nslcomm data structure to contain the list of processors
! we need to communicate with (either send or receive)

      allocate(nslcomm(nslprocs))
      islprocs=0
      do jn=1,nproca*nprocb
        if( nrecvnum(jn+1)-nrecvnum(jn).gt.0 .or.
     &      nsendnum(jn+1)-nsendnum(jn).gt.0 )then
          islprocs=islprocs+1
          nslcomm(islprocs)=jn
        endif
      enddo

! find out the maximum of nslprocs over all processors on master
! processor and update on all processors.

      if( myproc.eq.1 )then
        nslprocsmx=nslprocs
        itag=mtagslag+1
        ilen=1
        do jroc=2,nproc
          call mpe_recv(icombuf,ilen,mintet,nprcids(jroc),
     &                  itag,0,0,0,ilrecv,ircvid,ircvtg,ierr)
          if (ierr.lt.0) then
            call abor1(' slrset: Error in mpe_recv nslprocs master')
          endif
          nslprocsmx=max(nslprocsmx,icombuf(1))
        enddo
        itag=mtagslag+2
        icombuf(1)=nslprocsmx
        do jroc=2,nproc
          call mpe_send(icombuf,ilen,mintet,nprcids(jroc),
     &                  itag,0,0,0,ierr)
          if (ierr.lt.0) then
            call abor1(' slrset: Error in mpe_send nslprocs master')
          endif
        enddo
      else
        itag=mtagslag+1
        ilen=1
        icombuf(1)=nslprocs
        call mpe_send(icombuf,ilen,mintet,nprcids(1),
     &                itag,0,0,0,ierr)
        if (ierr.lt.0) then
          call abor1(' slrset: Error in mpe_send nslprocs slave')
        endif
        itag=mtagslag+2
        call mpe_recv(icombuf,ilen,mintet,nprcids(1),
     &                itag,0,0,0,ilrecv,ircvid,ircvtg,ierr)
        if (ierr.lt.0) then
          call abor1(' slrset: Error in mpe_recv nslprocs slave')
        endif
        nslprocsmx=icombuf(1)
      endif

      if( nproc.gt.1.and.nslprocsmx.le.0 )then
        call abor1(' slrset: Error, nslprocsmx.le.0')
      endif

      if( nproc.gt.1 ) then
        nslmpbufsz=NCOMBFLEN/(3*nslprocsmx-1)
      else
        nslmpbufsz=0
      endif

      if (loutput) then
        write(nulout,'(" slrset: nslprocs=",i6)')nslprocs
        write(nulout,'(" slrset: nslprocsmx=",i6)')nslprocsmx
        write(nulout,'(" slrset: nslmpbufsz=",i9)')nslmpbufsz
      endif

      return
      end
