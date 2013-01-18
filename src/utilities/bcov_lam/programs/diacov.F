      program chief

c     Modifictions
c     03-12-2007  
c     Read Variable from a file created by olive expirement 
c     
      real ppdeltax
      integer nflev,nsmax,ndgl
      character cjbtype*8
c
      open(1,file="nam_stat",form="formatted")

      read(1,*) nflev
      read(1,*) nsmax
      read(1,*) ndgl
      read(1,*) ppdeltax
      read(1,*) cjbtype
      close(1)    
 
      print*,'nflev ',nflev
      print*,'nsmax ',nsmax
      print*,'ndgl  ',ndgl
      print*,'ppdeltax ',ppdeltax
      print*,'cjbtype ',cjbtype
c
c
      call DIAGCOV(nflev,nsmax,ndgl,ppdeltax,cjbtype)
c
      print*, 'fin de traitement'
      stop
      end
c
c

      subroutine DIAGCOV(nflev,nsmax,ndgl,ppdeltax,cjbtype)
c
c     Diagnose what's in covariance files (John's or Erik's or whatever)
c
c           F. Bouttier ECMWF Oct 96
c           L. Berre Meteo-France Mar 98: adaptation to ALD and add q
c     ------------------------------------------------------------------
      real ppdeltax
      integer nflev,nsmax,ndgl,jlogmax
      character cjbtype*8

      parameter (jplun=67)
      real,allocatable :: zcov(:,:,:)
c
c     intl is a number of vertical levels 
c     for which diagnostics will be produced
      parameter (intl=11)
c
      integer intlev(nflev)
      integer jl
      logical llgsa
      character cvfile*80
c     ------------------------------------------------------------------
      jlogmax=int(10.*log(real(nsmax)))

      llgsa=.true.
      if (cjbtype=='NONSEP93') then
        cvfile='stabal.cvt'
      elseif (cjbtype=='STABAL96') then
        cvfile='stabal.cv'
      else
        call abor1('Unknown Jb configuration.')
      endif
      print*,'Program DIACOV started, Jb conf=',cjbtype
c
c          1. Internal initializations
c
c      list of 'interesting' levels for vert matrix cross-sections
c
      do jl=1,intl
        intlev(jl)=jl*nflev/intl
      enddo

c
c         2. Read and diagnose covfiles (NONSEP93 set)
c
      if(cjbtype=='NONSEP93') then
        print*,'Reading covariance files, set=',cjbtype
        allocate(zcov(nflev,nflev,0:nsmax))
c
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,3,cvfile,iret)
          if (iret/=0) goto 231
        else
          open(jplun,file='covq',form='unformatted',
     1       status='old',err=231)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'specific humidity','q')
        call chkcov(zcov,nflev,nsmax,'q')
231     continue
c
        if (allocated(zcov)) deallocate(zcov)
        allocate (zcov(nflev+1,nflev+1,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev+1,nsmax,2,cvfile,iret)
          if (iret/=0) goto 241
        else
          open(jplun,file='covtps',form='unformatted',
     1       status='old',err=241)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev+1,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'temperature,lnPs','t')
        call chkcov(zcov,nflev+1,nsmax,'tps')
241     continue
c
c          Note : the following sets are not normally in the file.
c                 anyway we try and diagnose them if they are there.
c
        if (allocated(zcov)) deallocate(zcov)
        allocate (zcov(nflev,nflev,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,4,cvfile,iret)
          if (iret/=0) goto 251
        else
          open(jplun,file='covv',form='unformatted',
     1       status='old',err=251)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'vorticity','v')
        call chkcov(zcov,nflev,nsmax,'v')
251     continue
c
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,5,cvfile,iret)
          if (iret/=0) goto 261
        else
          open(jplun,file='covd',form='unformatted',
     1       status='old',err=261)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'divergence','d')
        call chkcov(zcov,nflev,nsmax,'d')
261     continue
c
c
c         3. Read and diagnose covfiles           (STABAL96 set)
c
      elseif (cjbtype=='STABAL96') then
        print*,'Reading covariance files, set=',cjbtype
        allocate(zcov(nflev,nflev,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,4,cvfile,iret)
          if (iret/=0) goto 311
        else
          open(jplun,file='covv',form='unformatted',
     1       status='old',err=311)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'total vorticity','v')
        call chkcov(zcov,nflev,nsmax,'v')
311     continue
c
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,12,cvfile,iret)
          if (iret/=0) goto 321
        else
          open(jplun,file='covd',form='unformatted',
     1       status='old',err=321)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'unbal divergence','du')
        call chkcov(zcov,nflev,nsmax,'du')
321     continue
c
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,17,cvfile,iret)
          if (iret/=0) goto 331
        else
          open(jplun,file='covqu',form='unformatted',
     1       status='old',err=331)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'unbal specific humidity','qu')
        call chkcov(zcov,nflev,nsmax,'qu')
331     continue
c
        if (allocated(zcov)) deallocate(zcov)
        allocate (zcov(nflev+1,nflev+1,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev+1,nsmax,14,cvfile,iret)
          if (iret/=0) goto 341
        else
          open(jplun,file='covtps',form='unformatted',
     1       status='old',err=341)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev+1,nflev,nsmax,ndgl,ppdeltax,jlogmax,
     1              intlev,intl,'unbal T,lnps','tu')
        call chkcov(zcov,nflev+1,nsmax,'tpsu')
341     continue
c
c                Other file types
c
      else
        call abor1('Unknown Jb configuration.')
      endif
c
      end
c----------------------------------------------------------------------
      subroutine chkcov(pcov,kdim,nsmax,cdtag)
c
c       Check the good behaviour of a set of covariances
c
c                          F. Bouttier ECMWF Oct 96
c
      parameter(jplun=67)
      real pcov(kdim,kdim,0:nsmax)
      real zmat(kdim,kdim),zvec(kdim,kdim),zval(kdim)
      character(len=*) :: cdtag
      character cfile*20
c
c         1. Check symmetry
c
      print*,'    checking symmetry'
      do jn=0,nsmax
        zmax=0.
        zavg=0.
        do j1=1,kdim
          zavg=zavg+pcov(j1,j1,jn)/float(kdim)
          do j2=1,j1-1
            zmax=max(zmax, abs(pcov(j1,j2,jn)-pcov(j2,j1,jn)) )
          enddo
        enddo
        if (zmax>zavg*1.E-4) print*,' Warning :',
     1    ' nonsymmetric at n=',jn,' maxdiff=',zmax
      enddo
c
c         2. Check positive definiteness & condition number
c
      print*,'   checking positive definiteness'
      cfile='conum'//cdtag//'.y'
      print*,'   & writing condition numbers on file ',cfile
      open(jplun,file=cfile)
      do jn=0,nsmax
        zmat(:,:)=pcov(:,:,jn)
        call eigenmd(zmat,zvec,zval,kdim)
        if (zval(kdim)<tiny(zzz)) then
          if(abs(zval(kdim))<zval(1)*1.E-4)then
            print*,' Warning: weakly nondefpos n=',jn,
     1             ' mineigval=',zval(kdim)
            write(jplun,*) jn,999.
          elseif(abs(zval(kdim)*zval(1))<tiny(zzz))then
            print*,' ERROR - null covariances at n=',jn
            write(jplun,*) jn,0.
          else
            print*,' ERROR - strongly negative at n=',jn,
     1             ' minaxeigvals=',zval(kdim),zval(1)
            write(jplun,*) jn,999.
          endif
        else
          write(jplun,*) jn,zval(1)/zval(kdim)
        endif
      enddo
      close(jplun)
c
      return
      end
c----------------------------------------------------------------------
      subroutine eigenmd(pmatrix,pmodes,peigenv,kdim)
C
C      provides an IFS-like interface to SSYEV (LAPACK/BLAS library)
C
C           Input:
C                   PMATRIX  -  Square matrix of dimension KDIM
C                   KDIM     -  Dimension of square matrix PMATRIX
C           Output:
C                   PMODES   -  Matrix of normalized eigenvectors of the
C                               matrix PMATRIX
C                   PEIGENV  -  Sorted square roots of the eigenvalues
C                               in descending order
      integer, intent(in) :: kdim
      real, intent(in)  :: pmatrix(kdim,kdim)
      real, intent(out) :: pmodes(kdim,kdim),peigenv(kdim)
      real za(kdim,kdim),zwork(kdim*kdim),zeigval(kdim)
C
C       1. Solve eigenproblem
C
      za(:,:)=pmatrix(:,:)
      iwork=kdim*kdim
#if (defined RS6K)
C     IBM version of ssyev.
      call dsyev('V','U',kdim,za,kdim,zeigval,zwork,iwork,info)
#else
      call ssyev('V','U',kdim,za,kdim,zeigval,zwork,iwork,info)
#endif
      if (info/=0) call abor1('ABORT IN EIGENMD AFTER CALL TO SSYEV')
C
C       2. Reorder the modes
C          Fix their signs like eigenmd
C
      do j1=1,kdim
        j2=kdim-j1+1
        if(zeigval(j2).gt.0.)then
          peigenv(j1)=sqrt(zeigval(j2))
        else
          peigenv(j1)=-sqrt(-zeigval(j2))
        endif
        pmodes(:,j1)=za(:,j2)
        if(pmodes(kdim,j1)<0.) pmodes(:,j1)=-pmodes(:,j1)
      enddo
C
      return
      end
c----------------------------------------------------------------------
