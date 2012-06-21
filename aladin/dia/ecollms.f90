      subroutine ecollms(pvnorm,pdnorm,penorm,pspnorm,pthern,prpassn,
     &                   pauxn,pspnormder,pthernder,ktag1,klevx,kfaux1)

!**** *ecollms* - collect (m,ilev)-entries for norm calculation

!     Purpose.
!     --------
!        collect (m,ilev)-entries for norm calculation

!**   Interface.
!     ----------
!        *call* ecollms(pvnorm,pdnorm,penorm,pspnorm,pthern,prpassn,
!                       pauxn,pspnormder,pthernder,ktag1,klevx,kfaux1)

!        Explicit arguments :
!        --------------------

!  pvnorm   :  sums over n for norm calculation of vorticity
!  pdnorm   :  sums over n for norm calculation of divergence
!  penorm   :  sums over n for norm calculation of energy
!  pspnorm   :  sums over n for norm calculation of surface pressure
!  pthern   :  sums over n for norm calculation of thermodyn. variables
!  prpassn   :  sums over n for norm calculation of passive variables
!  pauxn    :  sums over n for norm calculation of auxiliary variables
!  pspnormder: sums over n for norm calculation of surface pressure derivatives
!  pthernder:  sums over n for norm calculation of derivatives variables

!  ktag1    :  tag for messages
!  klevx    :  number of levels
!  kfaux1   :  number of auxiliary variables


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01 
!        98-12-09 : C.Fischer phase with cy20 (remove nproca etc ...)
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NSPPR    ,NPROC    ,NPRTRW   ,NPRTRV
      USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NUMLL    ,NPTRLL   ,
     &            NPSURF   ,NPSP
      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NFPP3M   ,
     &            NMSMAX   ,NUMP
      USE YOMMPI   , ONLY : MREALT
      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL (L)
      real pvnorm(0:nmsmax,klevx), pdnorm(0:nmsmax,klevx)
      real penorm(0:nmsmax,klevx), pspnorm(0:nmsmax)
      real pspnormder(0:nmsmax)
      real pthern(0:nmsmax,nflevg,0:nfther)
      real pthernder(0:nmsmax,nflevg,0:nfther)
      real prpassn(0:nmsmax,nflevg,0:nfpass)
      real pauxn(0:nmsmax,nflevg,0:nfpp3m)
      real zbuf(
     &  (nmsmax+1)*(8*nflevg+1)+(3+nmsmax/nprtrw)*(nprtrw*nprtrv-1) )

      LLPRTAL=NSPPR.GE.2

      ibuflen=(nmsmax+1)*(8*nflevg+1)+
     &           (3+nmsmax/nprtrw)*(nprtrw*nprtrv-1)
      if (myproc.eq.1) then
        imyfather=-1
        insons=nproc-1
      else
        imyfather=1
        insons=0
      endif
      if (imyfather.ne.-1) then

!*       send to father process
!*       ibflst : last occupied entry in integer buffer
!*       istams : start address for 'm'-entries in integer buffer
!*       irblst : start address for real entries in real buffer

        ibfpos = 1
        illev1 = nptrll(mysetv)
        illev2 = illev1 + numll(mysetv) - 1
        ibflst = (ibfpos-1)
        zbuf(ibflst+1) = nump
        zbuf(ibflst+2) = myproc
        ipos = 0
        istams = ibflst+2
        irblst = ibfpos-2+3 + nump
        do jmloc=1,nump
          im = myms(jmloc)
          zbuf(istams+jmloc) = im
          do jlev=illev1,illev2
            ipos = ipos + 1
            zbuf(irblst+ipos) = pvnorm(im,jlev)
            ipos = ipos + 1
            zbuf(irblst+ipos) = pdnorm(im,jlev)
            ipos = ipos + 1
            zbuf(irblst+ipos) = penorm(im,jlev)
            do jvar=1,nfther
              ipos = ipos + 1
              zbuf(irblst+ipos) = pthern(im,jlev,jvar)
            enddo
            if (llprtal) then
              do jvar=1,nfther
                ipos = ipos + 1
                zbuf(irblst+ipos) = pthernder(im,jlev,jvar)
              enddo
            endif
            do jvar=1,nfpass
              ipos = ipos + 1
              zbuf(irblst+ipos) = prpassn(im,jlev,jvar)
            enddo
            do jvar=1,kfaux1
              ipos = ipos + 1
              zbuf(irblst+ipos) = pauxn(im,jlev,jvar)
            enddo
          enddo
          if (npsp.eq.1) then
            ipos = ipos + 1
            zbuf(irblst+ipos)=pspnorm(im)
            if (llprtal) then
              ipos = ipos + 1
              zbuf(irblst+ipos)=pspnorm(im)
            endif
          endif
        enddo

        ibfpos = irblst+ipos+1
        do json=1,insons
          ibflen = ibuflen-ibfpos+1
          call mpe_recv(zbuf(ibfpos),ibflen,mrealt,-1,ktag1,0,0,0,
     &     imsgln,isendr,itagr,ierr)
          if (ierr.lt.0) call abor1(' ecollms : Error in mpe_recv')
          if (imsgln.gt.ibflen.or.imsgln.le.0)
     &     call abor1('ecollms : zbuf too small')
          ibfpos = ibfpos + imsgln
        enddo

        if( ibfpos-1.gt.ibuflen )then
          call abor1(' ecollms: send buffer too small')
        endif

        call mpe_send(zbuf,ibfpos-1,mrealt,imyfather,ktag1,0,0,0,ierr)
        if (ierr.lt.0) call abor1(' ecollms : Error in mpe_send')
      else

!*  unpack data from buffer

        ibfpos = 1
        do json=1,insons
          ibflen = ibuflen-ibfpos+1
          call mpe_recv(zbuf(ibfpos),ibflen,mrealt,-1,ktag1,0,0,0,
     &     imsgln,isendr,itagr,ierr)
          if (ierr.lt.0) call abor1(' ecollms : Error in mpe_recv')
          if (imsgln.gt.ibflen.or.imsgln.le.0)
     &     call abor1('ecollms : zbuf too small')
          ibfpos = ibfpos + imsgln
        enddo

        if( ibfpos-1.gt.ibuflen )then
          call abor1(' ecollms: receive buffer too small')
        endif

        ibflst = 0
        irblst = 0
        do jroc=1,nproc-1
          inofms = zbuf(ibflst+1)
          isproc = zbuf(ibflst+2)
          isprocb = (isproc - 1) / nprtrw + 1
          ilev1 = nptrll(isprocb)
          ilev2 = ilev1 + numll(isprocb) - 1
          ipos = 0
          istams = ibflst+2
          irblst = irblst + 3-1 + inofms
          do jmloc=1,inofms
            im = zbuf(istams+jmloc)
            do jlev=ilev1,ilev2
              ipos = ipos + 1
              pvnorm(im,jlev) = zbuf(irblst+ipos)
              ipos = ipos + 1
              pdnorm(im,jlev) = zbuf(irblst+ipos)
              ipos = ipos + 1
              penorm(im,jlev) = zbuf(irblst+ipos)
              do jvar=1,nfther
                ipos = ipos + 1
                pthern(im,jlev,jvar) = zbuf(irblst+ipos)
              enddo
              if (llprtal) then
                do jvar=1,nfther
                  ipos = ipos + 1
                  pthernder(im,jlev,jvar) = zbuf(irblst+ipos)
                enddo
              endif
              do jvar=1,nfpass
                ipos = ipos + 1
                prpassn(im,jlev,jvar) = zbuf(irblst+ipos)
              enddo
              do jvar=1,kfaux1
                ipos = ipos + 1
                pauxn(im,jlev,jvar) = zbuf(irblst+ipos)
              enddo
            enddo
            if (npsurf(isprocb) .eq. 1) then
              ipos = ipos + 1
              pspnorm(im) = zbuf(irblst+ipos)
              if (llprtal) then
                ipos = ipos + 1
                pspnormder(im) = zbuf(irblst+ipos)
              endif
            endif
          enddo
          irblst = irblst + ipos
          ibflst = irblst
        enddo
      endif

      end subroutine ecollms
