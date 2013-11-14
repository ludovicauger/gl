      SUBROUTINE diacov(pcov,kdim,nflev,nsmax,ndgl,ppdeltax,            &
     &                  jlogmax,kintlev,kintl,cdtit,cdtag)
!
!          diagnose a set of vertical covariances=f(n)
!          where n is the total wave number, usually noted kstar.
!
!        kintlev(klev) = a list of levels at which to produce cross-sections.
!                cdtit = comment string for the cov matrix
!                cdtag = short string to name output files
!        if kdim>nflev we assume index nflev+1 is the ln of surf pressure.
!
!        Author : F. Bouttier ECMWF Oct 96     upgraded Apr 97
!        Modification: 98-03-03 L. Berre: adaptation to ALADIN
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      REAL(KIND=JPRB) :: ppL
! new array for logarithmic plot
      REAL(KIND=JPRB) :: pcovlog(kdim,kdim,0:jlogmax)

      INTEGER(KIND=JPIM),PARAMETER :: jplun=67
      INTEGER(KIND=JPIM) :: KDIM
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NDGL
      INTEGER(KIND=JPIM) :: JLOGMAX
      REAL(KIND=JPRB) :: pcov(kdim,kdim,0:nsmax)
      REAL(KIND=JPRB) :: zcorsp(0:nsmax),zvar
      REAL(KIND=JPRB) :: zpp(nflev,nflev)
      INTEGER(KIND=JPIM) :: kintl
      INTEGER(KIND=JPIM) :: kintlev(nflev)
      INTEGER(KIND=JPIM) :: nsdiag
      CHARACTER(LEN=*) :: cdtit
      CHARACTER(LEN=*) :: cdtag
      CHARACTER(LEN=2) :: clev
      CHARACTER(LEN=20) :: cfile
      INTEGER(KIND=JPIM) :: IK,IL,JJ,JK,JL,JLOG,JN
      REAL(KIND=JPRB) :: PPDELTAX
      REAL(KIND=JPRB) :: ZLSC,ZUNIT,ZVARP,ZVARLAP,ZZZ

! new variables for the length scales calculations
      REAL(KIND=JPRB) :: pcovlap(0:nsmax)
      REAL(KIND=JPRB) :: zk
!
!     ccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
      nsdiag=nsmax
!
      ppL=ndgl*ppdeltax/1000.0_JPRB
!
!        0. Calculate 3D-logarithmic arrays
!
      print*,'!!!PB diacov : jlogmax : ',jlogmax
      do jlog=0,jlogmax
        zk=exp(jlog/10.0_JPRB)
        ik=int(zk)
      print*,'!!!PB diacov : jlog, ik, nsmax : ',jlog,ik,nsmax
        if (ik.lt.nsmax) then
          pcovlog(:,:,jlog)= (ik+1-zk) * pcov(:,:,ik  ) +               &
     &                       (zk-ik)   * pcov(:,:,ik+1)
        else
          pcovlog(:,:,jlog)= pcov(:,:,ik)
        endif
      enddo

!
!        1. Plot spectral average of vertical correlations
!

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
      write(jplun,*) ' ''model level'',''model level'', ',              &
     &               ' ''average ',cdtit,' cors'''
      do jj=1,nflev
        write(jplun,*) (zpp(jj,jk)/                                     &
     &           sqrt(zpp(jj,jj)*zpp(jk,jk)),jk=nflev,1,-1)
      enddo
      close(jplun)

!
!        1.5. Plot vertical standard deviation profile
!
      cfile='stdav'//cdtag//'.y'
      print*,'   write total vert stdev profile on ',cfile
      open(jplun,file=cfile)
      write(jplun,*) ' ''model level'','' standard dev '' '
      write(jplun,*) ' ''vert stdev profile of ',cdtit,''' '
      do jl=1,nflev
        write(jplun,fmt='(i4,2x,g15.6)')                                &
     &            jl,sqrt(zpp(jl,jl))
      enddo
      close(jplun)
      if(kdim==nflev+1)then
        print*,' Ps stdev (hPa):',                                      &
     &         sqrt(sum(pcov(nflev+1,nflev+1,:)) )*1013.0_JPRB
      endif
!
!        1.75. Plot length scale profile
!

      cfile='lsc'//cdtag//'.y'
      print*,'   write length scale profile on ',cfile
      open(jplun,file=cfile)
      write(jplun,*) ' '' Model level '','' Length scale (km)'' '
      write(jplun,*) ' ''length scale profile of ',cdtit,''' '
      do jl=1,nflev

        zvar=2.0_JPRB*sum(pcov(jl,jl,:))

        do jn=0,nsmax
          pcovlap(jn)= (REAL(jn,KIND=JPRB)**2) * pcov(jl,jl,jn)
        enddo

        zvarlap=sum(pcovlap(:))

        zlsc = ( (2.0_JPRB*nsmax+2.0_JPRB)*                             &
     &            ppdeltax/(4.0_JPRB*asin(1.0_JPRB)) )                  &
     &       * sqrt(zvar/zvarlap)

        write(jplun,fmt='(i4,2x,g15.6)')                                &
     &            jl,zlsc
      enddo

      if(kdim==nflev+1)then
        zvar=2.0_JPRB*sum(pcov(nflev+1,nflev+1,:))
        do jn=0,nsmax
          pcovlap(jn)= (REAL(jn,KIND=JPRB)**2)*pcov(nflev+1,nflev+1,jn)
        enddo
        zvarlap=sum(pcovlap(:))
        zlsc = ( (2.0_JPRB*nsmax+2.0_JPRB)*                             &
     &            ppdeltax/(4.0_JPRB*asin(1.0_JPRB)) )                  &
     &       * sqrt(zvar/zvarlap)
        write(jplun,fmt='(i4,2x,g15.6)')                                &
     &            nflev,zlsc
      endif

      close(jplun)

!
!
!        2. Plot standard error spectral and vertical distribution
!
      cfile='stdev'//cdtag//'.xy'
      print*,'   write standard errors on file ',cfile
      open(jplun,file=cfile)
      write(jplun,*) nsmax+1,nflev,0,1,nsmax,nflev
      if((cdtag=='v').or.(cdtag=='d').or.(cdtag=='du'))then
        zunit=1.E-6_JPRB
        write(jplun,*) ' ''wavenumber n'',''model level'', ',           &
     &               ' ''',cdtit,' stdev/1.E-6'''
      else
        if((cdtag=='q').or.(cdtag=='qu'))then
          zunit=1.E-5_JPRB
          write(jplun,*) ' ''wavenumber n'',''model level'', ',         &
     &               ' ''',cdtit,' stdev/1.E-5'''
        else
          zunit=1.0_JPRB
          write(jplun,*) ' ''wavenumber n'',''model level'', ',         &
     &               ' ''',cdtit,' stdev'''
        endif
      endif
      do jj=1,nflev
        write(jplun,*) (sqrt(pcov(jj,jj,jn))/zunit,jn=0,nsmax)
      enddo
      close(jplun)

!
!        2.75 Plot standard error spectral and vertical distribution
!             as a function of logarithmic horizontal scale
!
      cfile='stdevlog'//cdtag//'.xy'
      print*,'   write standard errors on file ',cfile
      open(jplun,file=cfile)
      write(jplun,*) jlogmax+1,nflev,                                   &
     &                ppL/4.0_JPRB,1,ppL/                               &
     ^                   (4.0_JPRB*exp(jlogmax/10.0_JPRB)),nflev
      if((cdtag=='v').or.(cdtag=='d').or.(cdtag=='du'))then
        zunit=1.E-6_JPRB
        write(jplun,*) ' ''horizontal scale in km'',''model level'', ', &
     &               ' ''',cdtit,' stdev/1.E-6'''
      else
        if((cdtag=='q').or.(cdtag=='qu'))then
          zunit=1.E-5_JPRB
          write(jplun,*) ' ''wavenumber n'',''model level'', ',         &
     &               ' ''',cdtit,' stdev/1.E-5'''
        else
          zunit=1.0_JPRB
          write(jplun,*) ' ''wavenumber n'',''model level'', ',         &
     &               ' ''',cdtit,' stdev'''
        endif
      endif
      do jj=1,nflev
        write(jplun,*) (sqrt(pcovlog(jj,jj,jn))/zunit,jn=0,jlogmax)
      enddo
      close(jplun)


!
!         3. Plot cross-sections of scale-dependent vertical correlations
!

      do jl=1,kintl
        il=kintlev(jl)
        write(clev,fmt='(i2.2)') il
        cfile='cor'//cdtag//clev//'.xy'
        print*,'   write correls with lev ',clev,', file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) nsmax+1,nflev,0,1,nsmax,nflev
        write(jplun,*) ' ''wavenumber n'',''model level'', ',           &
     &                 ' ''',cdtit,' cors at lev ',clev,''''
        do jj=1,nflev
          write(jplun,*) (pcov(jj,il,jn)/                               &
     &      max(tiny(zzz),sqrt(pcov(jj,jj,jn)                           &
     &          *pcov(il,il,jn))),jn=0,nsmax)
        enddo
        close(jplun)
      enddo
!

!
!         3.75.1 Plot cross-sections of logarithmic
!                scale-dependent vertical correlations
!

!
      do jl=1,kintl
        il=kintlev(jl)
        write(clev,fmt='(i2.2)') il
        cfile='corlog'//cdtag//clev//'.xy'
        print*,'   write correls with lev ',clev,', file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) jlogmax+1,nflev,                                 &
     &           ppL/4.0_JPRB,1,ppL/                                    &
     &              (4.0_JPRB*exp(jlogmax/10.0_JPRB)),nflev
        write(jplun,*) ' ''horizontal scale in km'',''model level'', ', &
     &           ' ''',cdtit,' cors at lev ',clev,''''
        do jj=1,nflev
          write(jplun,*) (pcovlog(jj,il,jn)/                            &
     &           max(tiny(zzz),sqrt(pcovlog(jj,jj,jn)                   &
     &              *pcovlog(il,il,jn))),jn=0,jlogmax)
        enddo
        close(jplun)
      enddo

!
!       4. Plot Ps info if applicable (convert from lnps to ps)
!
      if(kdim==nflev+1)then
        cfile='stdevps.y'
        print*,'   write Ps (not lnPs) stdevs on file ',cfile
        open(jplun,file=cfile)
        do jn=0,nsmax
          write(jplun,*) jn,1013.0_JPRB*sqrt(pcov(nflev+1,nflev+1,jn))
        enddo
        close(jplun)
!
        cfile='corps.y'
        print*,'   write average T,Ps correls on file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) ' ''L27 model level'','' correlation '' '
        write(jplun,*) ' ''average (T,ps) correlations'' '
        zvarp=sum(pcov(nflev+1,nflev+1,:))
        do jl=1,nflev
          write(jplun,*) jl,sum(pcov(jl,nflev+1,:))/                    &
     &                sqrt(sum(pcov(jl,jl,:))*zvarp)
        enddo
        close(jplun)
!
        cfile='corps.xy'
        print*,'    write T,Ps correls on file ',cfile
        open(jplun,file=cfile)
        write(jplun,*) nsmax+1,nflev,0,1,nsmax,nflev
        write(jplun,*) ' ''wavenumber n'',''model level'', ',           &
     &                 ' ''T,ps cors'''
        do jj=1,nflev
          write(jplun,*) (pcov(jj,nflev+1,max(jn,1))/                   &
     &     max(tiny(zzz),sqrt(pcov(jj,jj,max(jn,1))                     &
     &          *pcov(nflev+1,nflev+1,max(jn,1)))),jn=0,nsmax)
        enddo
        close(jplun)
      endif
!
!        5. Plot horizontal variance spectra
!
!            5.1 Horizontal variance spectra at selected levels
!                as a function of kstar
!

      do jl=1,kintl
        il=kintlev(jl)
        write(clev,fmt='(i2.2)') il
        zcorsp(:)=0.0_JPRB
        zcorsp(0:min(nsmax,nsdiag))=pcov(il,il,0:min(nsmax,nsdiag))
!
!cf no rescaling by total variance
!       zvar=sum(zcorsp(:))
        zvar=1.
!
!         convert variance spectrum into representation of correlation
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

!
!c         5.2 Horizontal variance spectra for ps if applicable
!
      if(kdim==nflev+1)then
        zcorsp(:)=0.0_JPRB
        zcorsp(0:min(nsmax,nsdiag))=                                    &
     &      pcov(nflev+1,nflev+1,0:min(nsmax,nsdiag))
!
!cf no rescaling by total variance
!       zvar=sum(zcorsp(:))
        zvar=1.0_JPRB
!
!         convert variance spectrum into representation of correlation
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
!
      return
      ENDSUBROUTINE DIACOV
!----------------------------------------------------------------------
      subroutine rdgsacov(pcov,kdim,nsmax,kpar,cfile,kret)
!
!         read a set of nonsep matrices for the requested parameter
!         from a GSA file
!                                               F. Bouttier Oct 96
!      input : cfile = GSAfilename
!               kpar = GSA parameter selector (IPAR coding)
!      output : pcov = covariance matrices
!               kret = ok if 0, not found if 1
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM),PARAMETER :: jplun=67
      INTEGER(KIND=JPIM) :: KDIM
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: KPAR
      INTEGER(KIND=JPIM) :: KRET
      REAL(KIND=JPRB) :: pcov(kdim,kdim,0:nsmax)
      CHARACTER(LEN=*) :: cfile
      CHARACTER(LEN=8) :: clid
      CHARACTER(LEN=70) :: clcom
      LOGICAL :: llverb,llfound
      INTEGER(KIND=JPIM) :: ICHECK,ICOR1,ICOR2,IDATE
      INTEGER(KIND=JPIM) :: IDIM1,IDIM2,ILENDEF
      INTEGER(KIND=JPIM) :: INBMAT,INBSET,IORIG
      INTEGER(KIND=JPIM) :: IPAR1,IPAR2,ISETDIST
      INTEGER(KIND=JPIM) :: ITIME,ITYPMAT,IWEIGHT
      INTEGER(KIND=JPIM) :: JJ,JK,JN,JSET
!
!         1. Open and read GSA header
!
      llverb=.true.
      open(jplun,file=cfile,form='unformatted',status='old',            &
     & access='sequential')
      print*,'   searching parameter ',kpar,' in GSA file ',cfile,'...'
      read(jplun) clid
      print*,'   clid =  ',clid
      read(jplun) clcom
      print*,'   clcom =  ',clcom
      read(jplun) iorig,idate,itime,inbset
      if (llverb) print*,'    ID=',clid
      if (llverb) print*,'    comment=',clcom
      if (llverb) print*,'    ',iorig,idate,itime,inbset
!
!         2. Look for the right set
!
      llfound=.false.
      do jset=1,inbset
        read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
        if (llverb) print*,'    scanning set no.',jset
        if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
        read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
        if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
        if ((ipar1==kpar).and.(ipar2==kpar)) llfound=.true.
!         skip coordinate records
        read(jplun)
        read(jplun)
        if (llfound) then
          print*,'   ...found in set no.',jset,'. Reading the data.'
!              If you wanna cheat, just comment this out.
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
!              skip the set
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
        pcov(:,:,:)=0.0_JPRB
        kret=1
      endif
      return
      ENDSUBROUTINE RDGSACOV
!----------------------------------------------------------------------
      subroutine rdgsabal(fact1,sdiv,stps,sq,                           &
     &               nflev,nsmax,nspec2,cfile,kret)
!
!         read a set of nonsep matrices for the requested parameter
!         from a GSA file
!                                               F. Bouttier Oct 96
!                                               L. Berre    Mar 98: add sq
!      input : kpar = GSA parameter selector
!              cfile = GSAfilename
!      output : pcov = covariance matrices
!               kret = ok if 0, not found if 1
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM),PARAMETER :: jplun=67
      INTEGER(KIND=JPIM) :: NSPEC2
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: KRET
      REAL(KIND=JPRB) :: fact1(nspec2)
      REAL(KIND=JPRB) :: sq(nflev  ,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
      CHARACTER(LEN=*) :: cfile
      CHARACTER(LEN=10) :: clid
      CHARACTER(LEN=70) :: clcom
      LOGICAL :: llverb
      INTEGER(KIND=JPIM) :: ICHECK,ICOR1,ICOR2,IDATE,IDGL,IDGUX
      INTEGER(KIND=JPIM) :: IDIM1,IDIM2
      INTEGER(KIND=JPIM) :: IDLON,IDLUX,IFLEV,IISMAX,ILENDEF,IMSMAX
      INTEGER(KIND=JPIM) :: INBMAT,INBSET,IORIG,IPAR1,IPAR2,IPPI,IRET
      INTEGER(KIND=JPIM) :: ISETDIST,ITIME,ITYPMAT,IWEIGHT
      INTEGER(KIND=JPIM) :: JJ,JK,JN
      REAL(KIND=JPRB) :: ZLAT0,ZLAT1,ZLAT2,ZLON0,ZLON1,ZLON2
!
!         1. Open and read GSA header
!
      iret=0
      llverb=.true.
      open(jplun,file=cfile,form='unformatted')
      read(jplun) clid
      read(jplun) clcom
      read(jplun) iorig,idate,itime,inbset
      if (llverb) print*,'    ID=',clid
      if (llverb) print*,'    comment=',clcom
      if (llverb) print*,'    ',iorig,idate,itime,inbset
!
!           This program assumes a certain order of sets in the GSA file.
!           You need to implement a search facility if the order changes.
!
!      if (inbset/=4) call abor1('Error - not assumed set number')
      if (inbset/=8) call abor1('Error - not assumed set number')
!
!         1. Read model geometry
!
      read(jplun)
      read(jplun)
      read(jplun)
      read(jplun)
      read(jplun) zlon1,zlat1,zlon2,zlat2,zlon0,zlat0,                  &
     &             idgl,idlon,idgux,idlux,iismax,imsmax,iflev,ippi
      if (ippi/=3141592) call abor1('Error - bad pi indicator')
      if (iismax/=nsmax) call abor1('Error - nsmax does not match')
      if (iflev/=nflev) call abor1('Error - nflev does not match')
!
!         2. Read set 1 : horizontal balance coeff
!
      print*,'     Reading fact1 array'
      read(jplun) inbmat,iweight,itypmat,isetdist,ilendef
      read(jplun) idim1,idim2,ipar1,ipar2,icor1,icor2
      read(jplun)
      read(jplun)
      if (llverb) print*,'   ',inbmat,iweight,itypmat,isetdist,ilendef
      if (llverb) print*,'   ',idim1,idim2,ipar1,ipar2,icor1,icor2
      if (inbmat/=2) call abor1('Error - bad matrix number')
!      if (inbmat/=1) call abor1('Error - bad matrix number')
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
!cc      read(jplun)
!cc      read(jplun) (fact2(jj),jj=1,nspec2),icheck
!cc      if (icheck/=3141592) call abor1('Error - wrong check word')
!
!         3. Read set 2 : vertical Pb->divb balance matrices
!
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
!
!         3. Read set 2: vertical Pb->divb balance matrix
!
      do jn=0,nsmax
        read(jplun)
        read(jplun) ((sdiv(jj,jk,jn),jk=1,nflev),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
!
!         4. Read set 3 : vertical Pb->Tpsb balance matrices
!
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
!
!         5. Read set 4 : vertical divu->Tpsb balance matrices
!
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
        read(jplun)                                                     &
     &        ((stps(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev+1),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
!
!
!         6. Read set 5 : vertical Pb->qb balance matrices
!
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
!
!         7. Read set 6 : vertical divu->qb balance matrices
!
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
        read(jplun)                                                     &
     &        ((sq(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
!
!         8. Read set 7 : vertical Tpsu->qb balance matrices
!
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
        read(jplun)                                                     &
     &        ((sq(jj,2*nflev+jk,jn),jk=1,nflev+1),jj=1,nflev),icheck
        if (icheck/=3141592) call abor1('Error - wrong check word')
      enddo
!
      close(jplun)
      print*,'#DBUG# sum stps32=',sum(stps(:,:,32))
      return
      ENDSUBROUTINE RDGSABAL
!----------------------------------------------------------------------
