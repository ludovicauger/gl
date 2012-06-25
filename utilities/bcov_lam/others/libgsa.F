      SUBROUTINE diacov(pcov,kdim,nflev,nsmax,ndgl,ppdeltax,
     s                  jlogmax,kintlev,kintl,cdtit,cdtag)
c
c          diagnose a set of vertical covariances=f(n)
c          where n is the total wave number, usually noted kstar.
c
c        kintlev(klev) = a list of levels at which to produce cross-sections.
c                cdtit = comment string for the cov matrix
c                cdtag = short string to name output files
c        if kdim>nflev we assume index nflev+1 is the ln of surf pressure.
c
c        Author : F. Bouttier ECMWF Oct 96     upgraded Apr 97
c        Modification: 98-03-03 L. Berre: adaptation to ALADIN
c

      real ppL
c new array for logarithmic plot
      real pcovlog(kdim,kdim,0:jlogmax)

      parameter(jplun=67)
      real pcov(kdim,kdim,0:nsmax)
      real zcorsp(0:nsmax),zvar
      real zpp(nflev,nflev)
      integer kintl,kintlev(nflev)
      integer nsdiag
      character(len=*) :: cdtit,cdtag
      character clev*2,cfile*20

c new variables for the length scales calculations
      real pcovlap(0:nsmax)
      real zk
c
c     ccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      nsdiag=nsmax    
c
      ppL=ndgl*ppdeltax/1000.
c
c        0. Calculate 3D-logarithmic arrays
c
      print*,'!!!PB diacov : jlogmax : ',jlogmax
      do jlog=0,jlogmax
        zk=exp(jlog/10.)
        ik=int(zk)
      print*,'!!!PB diacov : jlog, ik, nsmax : ',jlog,ik,nsmax
        if (ik.lt.nsmax) then
          pcovlog(:,:,jlog)= (ik+1-zk) * pcov(:,:,ik  ) +
     1                       (zk-ik)   * pcov(:,:,ik+1)
        else
          pcovlog(:,:,jlog)= pcov(:,:,ik)
        endif
      enddo

c
c        1. Plot spectral average of vertical correlations
c

      do jj=1,nflev
        do jk=1,nflev
          zpp(jj,jk)=sum(pcov(jj,jk,:))
          print*,' jj jk zpp ',jj,jk,zpp(jj,jk)
         enddo
      enddo
      cfile='cor'//cdtag//'.xy'
      print*,'   write average vertical correls on file ',cfile
      open(jplun,file=cfile)
      write(jplun,*) nflev,nflev,1,1,nflev,nflev
      write(jplun,*) ' ''model level'',''model level'', ',
     1               ' ''average ',cdtit,' cors'''
      do jj=1,nflev
        write(jplun,*) (zpp(jj,jk)/
     1           sqrt(zpp(jj,jj)*zpp(jk,jk)),jk=nflev,1,-1)
      enddo
      close(jplun)

c
c        1.5. Plot vertical standard deviation profile
c
      cfile='stdav'//cdtag//'.y'
      print*,'   write total vert stdev profile on ',cfile
      open(jplun,file=cfile)
      write(jplun,*) ' ''model level'','' standard dev '' '
      write(jplun,*) ' ''vert stdev profile of ',cdtit,''' '
      do jl=1,nflev
        write(jplun,fmt='(i4,2x,g15.6)')
     1            jl,sqrt(zpp(jl,jl))
      enddo
      close(jplun)
      if(kdim==nflev+1)then
        print*,' Ps stdev (hPa):',
     1         sqrt(sum(pcov(nflev+1,nflev+1,:)) )*1013.
      endif
c
c        1.75. Plot length scale profile
c

      cfile='lsc'//cdtag//'.y'
      print*,'   write length scale profile on ',cfile
      open(jplun,file=cfile)
      write(jplun,*) ' '' Model level '','' Length scale (km)'' '
      write(jplun,*) ' ''length scale profile of ',cdtit,''' '
      do jl=1,nflev

        zvar=2.*sum(pcov(jl,jl,:))

        do jn=0,nsmax
          pcovlap(jn)= (float(jn)**2) * pcov(jl,jl,jn)
        enddo

        zvarlap=sum(pcovlap(:))

        zlsc = ( (2.*nsmax+2.)*ppdeltax/(4.*asin(1.)) )
     1       * sqrt(zvar/zvarlap)

        write(jplun,fmt='(i4,2x,g15.6)')
     1            jl,zlsc
      enddo

      if(kdim==nflev+1)then
        zvar=2.*sum(pcov(nflev+1,nflev+1,:))
        do jn=0,nsmax
          pcovlap(jn)= (float(jn)**2) * pcov(nflev+1,nflev+1,jn)
        enddo
        zvarlap=sum(pcovlap(:))
        zlsc = ( (2.*nsmax+2.)*ppdeltax/(4.*asin(1.)) ) 
     1       * sqrt(zvar/zvarlap)
        write(jplun,fmt='(i4,2x,g15.6)')
     1            nflev,zlsc
      endif

      close(jplun)

c
c
c        2. Plot standard error spectral and vertical distribution
c
      cfile='stdev'//cdtag//'.xy'
      print*,'   write standard errors on file ',cfile
      open(jplun,file=cfile)
      write(jplun,*) nsmax+1,nflev,0,1,nsmax,nflev
      if((cdtag=='v').or.(cdtag=='d').or.(cdtag=='du'))then
        zunit=1.E-6
        write(jplun,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''',cdtit,' stdev/1.E-6'''
      else
        if((cdtag=='q').or.(cdtag=='qu'))then
          zunit=1.E-5
          write(jplun,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''',cdtit,' stdev/1.E-5'''
        else
          zunit=1.
          write(jplun,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''',cdtit,' stdev'''
        endif
      endif
      do jj=1,nflev
        write(jplun,*) (sqrt(pcov(jj,jj,jn))/zunit,jn=0,nsmax)
      enddo
      close(jplun)

c
c        2.75 Plot standard error spectral and vertical distribution
c             as a function of logarithmic horizontal scale
c
      cfile='stdevlog'//cdtag//'.xy'
      print*,'   write standard errors on file ',cfile
      open(jplun,file=cfile)
      write(jplun,*) jlogmax+1,nflev,
     1                ppL/4.,1,ppL/(4.*exp(jlogmax/10.)),nflev
      if((cdtag=='v').or.(cdtag=='d').or.(cdtag=='du'))then
        zunit=1.E-6
        write(jplun,*) ' ''horizontal scale in km'',''model level'', ',
     1               ' ''',cdtit,' stdev/1.E-6'''
      else
        if((cdtag=='q').or.(cdtag=='qu'))then
          zunit=1.E-5
          write(jplun,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''',cdtit,' stdev/1.E-5'''
        else
          zunit=1.
          write(jplun,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''',cdtit,' stdev'''
        endif
      endif
      do jj=1,nflev
        write(jplun,*) (sqrt(pcovlog(jj,jj,jn))/zunit,jn=0,jlogmax)
      enddo
      close(jplun)


c
c         3. Plot cross-sections of scale-dependent vertical correlations
c

      do jl=1,kintl
        il=kintlev(jl)
        write(clev,fmt='(i2.2)') il
        cfile='cor'//cdtag//clev//'.xy'
        print*,'   write correls with lev ',clev,', file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) nsmax+1,nflev,0,1,nsmax,nflev
        write(jplun,*) ' ''wavenumber n'',''model level'', ', 
     1                 ' ''',cdtit,' cors at lev ',clev,''''
        do jj=1,nflev
          write(jplun,*) (pcov(jj,il,jn)/
     1      max(tiny(zzz),sqrt(pcov(jj,jj,jn)
     2          *pcov(il,il,jn))),jn=0,nsmax)
        enddo
        close(jplun)
      enddo
c

c
c         3.75.1 Plot cross-sections of logarithmic
c                scale-dependent vertical correlations
c

c 
      do jl=1,kintl
        il=kintlev(jl)
        write(clev,fmt='(i2.2)') il
        cfile='corlog'//cdtag//clev//'.xy'
        print*,'   write correls with lev ',clev,', file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) jlogmax+1,nflev,
     1           ppL/4.,1,ppL/(4.*exp(jlogmax/10.)),nflev
        write(jplun,*) ' ''horizontal scale in km'',''model level'', ', 
     1           ' ''',cdtit,' cors at lev ',clev,''''
        do jj=1,nflev
          write(jplun,*) (pcovlog(jj,il,jn)/
     1           max(tiny(zzz),sqrt(pcovlog(jj,jj,jn)
     2              *pcovlog(il,il,jn))),jn=0,jlogmax)
        enddo
        close(jplun)
      enddo

c
c       4. Plot Ps info if applicable (convert from lnps to ps)
c
      if(kdim==nflev+1)then
        cfile='stdevps.y'
        print*,'   write Ps (not lnPs) stdevs on file ',cfile
        open(jplun,file=cfile)
        do jn=0,nsmax
          write(jplun,*) jn,1013.*sqrt(pcov(nflev+1,nflev+1,jn))
        enddo
        close(jplun)
c
        cfile='corps.y'
        print*,'   write average T,Ps correls on file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) ' ''L27 model level'','' correlation '' '
        write(jplun,*) ' ''average (T,ps) correlations'' '
        zvarp=sum(pcov(nflev+1,nflev+1,:))
        do jl=1,nflev
          write(jplun,*) jl,sum(pcov(jl,nflev+1,:))/
     1                sqrt(sum(pcov(jl,jl,:))*zvarp)
        enddo
        close(jplun)
c
        cfile='corps.xy'
        print*,'    write T,Ps correls on file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) nsmax+1,nflev,0,1,nsmax,nflev
        write(jplun,*) ' ''wavenumber n'',''model level'', ',
     1                 ' ''T,ps cors'''
        do jj=1,nflev
          write(jplun,*) (pcov(jj,nflev+1,max(jn,1))/
     1     max(tiny(zzz),sqrt(pcov(jj,jj,max(jn,1))
     2          *pcov(nflev+1,nflev+1,max(jn,1)))),jn=0,nsmax)
        enddo
        close(jplun)
      endif
c
c        5. Plot horizontal variance spectra
c
c            5.1 Horizontal variance spectra at selected levels
c                as a function of kstar
c

      do jl=1,kintl
        il=kintlev(jl)
        write(clev,fmt='(i2.2)') il
        zcorsp(:)=0.
        zcorsp(0:min(nsmax,nsdiag))=pcov(il,il,0:min(nsmax,nsdiag))
c
ccf no rescaling by total variance
c       zvar=sum(zcorsp(:))
        zvar=1.
c
c         convert variance spectrum into representation of correlation
        do jn=0,nsdiag
          zcorsp(jn)=zcorsp(jn)/zvar
        enddo
        write(clev,fmt='(i2.2)') il

        cfile='varsp'//cdtag//clev//'.y'
        print*,'   write horiz spec correl at lev ',clev,', file ',cfile
        open(jplun,file=cfile)
        do jn=0,nsmax
          write(jplun,*) jn,zcorsp(jn)
        enddo
        close(jplun)
      enddo

c
cc         5.2 Horizontal variance spectra for ps if applicable
c
      if(kdim==nflev+1)then
        zcorsp(:)=0.
        zcorsp(0:min(nsmax,nsdiag))=
     1      pcov(nflev+1,nflev+1,0:min(nsmax,nsdiag))
c
ccf no rescaling by total variance
c       zvar=sum(zcorsp(:))
        zvar=1.
c
c         convert variance spectrum into representation of correlation
        do jn=0,nsdiag
          zcorsp(jn)=zcorsp(jn)/zvar
        enddo

        cfile='varspsp.y'
        print*,'   write spec ps horiz correl on file ',cfile
        open(jplun,file=cfile)
        do jn=0,nsmax
          write(jplun,*) jn,zcorsp(jn)
        enddo
        close(jplun)

      endif
c
      return
      end
c----------------------------------------------------------------------
      subroutine rdgsacov(pcov,kdim,nsmax,kpar,cfile,kret)
c
c         read a set of nonsep matrices for the requested parameter
c         from a GSA file
c                                               F. Bouttier Oct 96
c      input : cfile = GSAfilename
c               kpar = GSA parameter selector (IPAR coding)
c      output : pcov = covariance matrices
c               kret = ok if 0, not found if 1
c
      parameter(jplun=67)
      real pcov(kdim,kdim,0:nsmax)
      character(len=*) :: cfile
      character clid*8,clcom*70
      logical llverb,llfound
c
c         1. Open and read GSA header
c
      llverb=.true.
      open(jplun,file=cfile,form='unformatted',status='old',
     s access='sequential')
      print*,'   searching parameter ',kpar,' in GSA file ',cfile,'...'
      read(jplun) clid
      print*,'   clid =  ',clid
      read(jplun) clcom
      print*,'   clcom =  ',clcom
      read(jplun) iorig,idate,itime,inbset
      if (llverb) print*,'    ID=',clid
      if (llverb) print*,'    comment=',clcom
      if (llverb) print*,'    ',iorig,idate,itime,inbset
c
c         2. Look for the right set
c
      llfound=.false.
      do jset=1,inbset
        read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
        if (llverb) print*,'    scanning set no.',jset
        if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
        read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
        if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
        if ((ipar1==kpar).and.(ipar2==kpar)) llfound=.true.
c         skip coordinate records
        read(jplun)
        read(jplun)
        if (llfound) then
          print*,'   ...found in set no.',jset,'. Reading the data.'
c              If you wanna cheat, just comment this out.
          if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
          if (itypmat/=1) call abor1('Error - not vert cov matrices')
          if (isetdist/=2) call abor1('Error - not distrib by wave n')
          if (ilendef/=1) call abor1('Error - bad def list length')
          if (idim1/=kdim) call abor1('Error - bad 1st dimension')
          if (idim2/=kdim) call abor1('Error - bad 2nd dimension')
          if (icor1/=icor2) call abor1('Error - coords differ')
          do jn=0,nsmax
            read(jplun) 
            read(jplun) ((pcov(jj,jk,jn),jk=1,kdim),jj=1,kdim),icheck
            if (icheck/=3141592) call abor1('Error - wrong check word')
          enddo
          exit
        else
c              skip the set
          do jn=1,inbmat
            if(ilendef>0) read(jplun)
            read(jplun)
          enddo
        endif
      enddo
      close(jplun)
      if (llfound) then
        kret=0
      else
        print*,' Warning - could not find matrix set.'
        pcov(:,:,:)=0.
        kret=1
      endif
      return
      end
c----------------------------------------------------------------------
      subroutine rdgsabal(fact1,sdiv,stps,sq,
     1               nflev,nsmax,nspec2,cfile,kret)
c
c         read a set of nonsep matrices for the requested parameter
c         from a GSA file
c                                               F. Bouttier Oct 96
c                                               L. Berre    Mar 98: add sq
c      input : kpar = GSA parameter selector
c              cfile = GSAfilename
c      output : pcov = covariance matrices
c               kret = ok if 0, not found if 1
c
      parameter(jplun=67)
      real fact1(nspec2)
      real   sq(nflev  ,3*nflev+1,0:nsmax)
      real stps(nflev+1,2*nflev  ,0:nsmax),sdiv(nflev,nflev,0:nsmax)
      character(len=*) :: cfile
      character clid*10,clcom*70
      logical llverb
c
c         1. Open and read GSA header
c
      iret=0
      llverb=.true.
      open(jplun,file=cfile,form='unformatted')
      read(jplun) clid
      read(jplun) clcom
      read(jplun) iorig,idate,itime,inbset
      if (llverb) print*,'    ID=',clid
      if (llverb) print*,'    comment=',clcom
      if (llverb) print*,'    ',iorig,idate,itime,inbset
c
c           This program assumes a certain order of sets in the GSA file.
c           You need to implement a search facility if the order changes.
c
c      if (inbset/=4) call abor1('Error - not assumed set number')
      if (inbset/=8) call abor1('Error - not assumed set number')
c
c         1. Read model geometry
c
      read(jplun)
      read(jplun)
      read(jplun)
      read(jplun)
      read(jplun) zlon1,zlat1,zlon2,zlat2,zlon0,zlat0,
     1             idgl,idlon,idgux,idlux,iismax,imsmax,iflev,ippi
      if (ippi/=3141592) call abor1('Error - bad pi indicator')
      if (iismax/=nsmax) call abor1('Error - nsmax does not match')
      if (iflev/=nflev) call abor1('Error - nflev does not match')
c
c         2. Read set 1 : horizontal balance coeff
c
      print*,'     Reading fact1 array'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=2) call abor1('Error - bad matrix number')
c      if (inbmat/=1) call abor1('Error - bad matrix number')
      if (itypmat/=4) call abor1('Error - not horiz bal matrices')
      if (isetdist/=4) call abor1('Error - not subdiagonals')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=1) call abor1('Error - bad 1st dimension')
      if (idim2/=nspec2) call abor1('Error - bad truncation')
      if (ipar1/=15) call abor1('Error - not Pb on output')
      if (ipar2/=4) call abor1('Error - not vor on input')
      if (icor2/=3) call abor1('Error - not in IFS spectral space')
      read(jplun)
      read(jplun) (fact1(jj),jj=1,nspec2),icheck
      if (icheck/=3141592) call abor1('Error - wrong check word')
ccc      read(jplun)
ccc      read(jplun) (fact2(jj),jj=1,nspec2),icheck
ccc      if (icheck/=3141592) call abor1('Error - wrong check word')
c
c         3. Read set 2 : vertical Pb->divb balance matrices
c
      print*,'     Reading sdiv arrays'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
      if (itypmat/=5) call abor1('Error - not vert bal matrices')
      if (isetdist/=2) call abor1('Error - not distrib with wave n')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=nflev) call abor1('Error - bad nb of levels')
      if (idim2/=nflev) call abor1('Error - bad nb of levels')
      if (ipar1/=11) call abor1('Error - not divb on output')
      if (ipar2/=15) call abor1('Error - not Pb on input')
c
c         3. Read set 2: vertical Pb->divb balance matrix
c
      do jn=0,nsmax
        read(jplun)
        read(jplun) ((sdiv(jj,jk,jn),jk=1,nflev),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
c
c         4. Read set 3 : vertical Pb->Tpsb balance matrices
c
      print*,'     Reading stps arrays, Pb part'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
      if (itypmat/=5) call abor1('Error - not vert bal matrices')
      if (isetdist/=2) call abor1('Error - not distrib with wave n')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=nflev+1) call abor1('Error - bad nb of levels')
      if (idim2/=nflev) call abor1('Error - bad nb of levels')
      if (ipar1/=13) call abor1('Error - not Tpsb on output')
      if (ipar2/=15) call abor1('Error - not Pb on input')
      do jn=0,nsmax
        read(jplun)
        read(jplun) ((stps(jj,jk,jn),jk=1,nflev),jj=1,nflev+1),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
c
c         5. Read set 4 : vertical divu->Tpsb balance matrices
c
      print*,'     Reading stps arrays, divu part'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
      if (itypmat/=5) call abor1('Error - not vert bal matrices')
      if (isetdist/=2) call abor1('Error - not distrib with wave n')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=nflev+1) call abor1('Error - bad nb of levels')
      if (idim2/=nflev) call abor1('Error - bad nb of levels')
      if (ipar1/=13) call abor1('Error - not Tpsb on output')
      if (ipar2/=12) call abor1('Error - not divu on input')
      do jn=0,nsmax
        read(jplun)
        read(jplun)
     1        ((stps(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev+1),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
c
c
c         6. Read set 5 : vertical Pb->qb balance matrices
c
      print*,'     Reading sq arrays, Pb part'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
      if (itypmat/=5) call abor1('Error - not vert bal matrices')
      if (isetdist/=2) call abor1('Error - not distrib with wave n')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=nflev) call abor1('Error - bad nb of levels')
      if (idim2/=nflev) call abor1('Error - bad nb of levels')
      if (ipar1/=16) call abor1('Error - not qb on output')
      if (ipar2/=15) call abor1('Error - not Pb on input')
      do jn=0,nsmax
        read(jplun)
        read(jplun) ((sq(jj,jk,jn),jk=1,nflev),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
c
c         7. Read set 6 : vertical divu->qb balance matrices
c
      print*,'     Reading sq arrays, divu part'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
      if (itypmat/=5) call abor1('Error - not vert bal matrices')
      if (isetdist/=2) call abor1('Error - not distrib with wave n')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=nflev) call abor1('Error - bad nb of levels')
      if (idim2/=nflev) call abor1('Error - bad nb of levels')
      if (ipar1/=16) call abor1('Error - not qb on output')
      if (ipar2/=12) call abor1('Error - not divu on input')
      do jn=0,nsmax
        read(jplun)
        read(jplun)
     1        ((sq(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
c
c         8. Read set 7 : vertical Tpsu->qb balance matrices
c
      print*,'     Reading sq arrays, Tpsu part'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=nsmax+1) call abor1('Error - bad matrix number')
      if (itypmat/=5) call abor1('Error - not vert bal matrices')
      if (isetdist/=2) call abor1('Error - not distrib with wave n')
      if (ilendef/=1) call abor1('Error - bad def list length')
      if (idim1/=nflev) call abor1('Error - bad nb of levels')
      if (idim2/=nflev+1) call abor1('Error - bad nb of levels')
      if (ipar1/=16) call abor1('Error - not qb on output')
      if (ipar2/=14) call abor1('Error - not Tpsu on input')
      do jn=0,nsmax
        read(jplun)
        read(jplun)
     1        ((sq(jj,2*nflev+jk,jn),jk=1,nflev+1),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
c
      close(jplun)
      print*,'#DBUG# sum stps32=',sum(stps(:,:,32))
      return
      end
c----------------------------------------------------------------------
