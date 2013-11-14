      program chief

!     Modifictions
!     03-12-2007
!     Read Variable from a file created by olive expirement
!
      IMPLICIT NONE
!
      REAL(KIND=8) :: ppdeltax
      integer nflev,nsmax,ndgl
      character cjbtype*8
!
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
!
!
      call DIAGCOV(nflev,nsmax,ndgl,ppdeltax,cjbtype)
!
      print*, 'fin de traitement'
      stop
      ENDPROGRAM CHIEF
!
!

      subroutine DIAGCOV(nflev,nsmax,ndgl,ppdeltax,cjbtype)
!
!     Diagnose what's in covariance files (John's or Erik's or whatever)
!
!           F. Bouttier ECMWF Oct 96
!           L. Berre Meteo-France Mar 98: adaptation to ALD and add q
!     ------------------------------------------------------------------
      IMPLICIT NONE
!
      REAL(KIND=8) :: ppdeltax
      integer nflev,nsmax,ndgl,jlogmax
      character cjbtype*8

      INTEGER, PARAMETER :: jplun=67
      INTEGER :: IRET
      REAL(KIND=8),allocatable :: zcov(:,:,:)
!
!     intl is a number of vertical levels
!     for which diagnostics will be produced
      INTEGER, PARAMETER :: intl=11
!
      integer intlev(nflev)
      integer jl
      logical llgsa
      character cvfile*80
!     ------------------------------------------------------------------
      jlogmax=int(10.0_8*log(REAL(nsmax,KIND=8)))

      llgsa=.true.
      if (cjbtype=='NONSEP93') then
        cvfile='stabal.cvt'
      elseif (cjbtype=='STABAL96') then
        cvfile='stabal.cv'
      else
        call abor1('Unknown Jb configuration.')
      endif
      print*,'Program DIACOV started, Jb conf=',cjbtype
!
!          1. Internal initializations
!
!      list of 'interesting' levels for vert matrix cross-sections
!
      do jl=1,intl
        intlev(jl)=jl*nflev/intl
      enddo

!
!         2. Read and diagnose covfiles (NONSEP93 set)
!
      if(cjbtype=='NONSEP93') then
        print*,'Reading covariance files, set=',cjbtype
        allocate(zcov(nflev,nflev,0:nsmax))
!
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,3,cvfile,iret)
          if (iret/=0) goto 231
        else
          open(jplun,file='covq',form='unformatted',                    &
     &       status='old',err=231)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,       &
     &              intlev,intl,'specific humidity','q')
        call chkcov(zcov,nflev,nsmax,'q')
231     continue
!
        if (allocated(zcov)) deallocate(zcov)
        allocate (zcov(nflev+1,nflev+1,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev+1,nsmax,2,cvfile,iret)
          if (iret/=0) goto 241
        else
          open(jplun,file='covtps',form='unformatted',                  &
     &       status='old',err=241)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev+1,nflev,nsmax,ndgl,ppdeltax,jlogmax,     &
     &              intlev,intl,'temperature,lnPs','t')
        call chkcov(zcov,nflev+1,nsmax,'tps')
241     continue
!
!          Note : the following sets are not normally in the file.
!                 anyway we try and diagnose them if they are there.
!
        if (allocated(zcov)) deallocate(zcov)
        allocate (zcov(nflev,nflev,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,4,cvfile,iret)
          if (iret/=0) goto 251
        else
          open(jplun,file='covv',form='unformatted',                    &
     &       status='old',err=251)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,       &
     &              intlev,intl,'vorticity','v')
        call chkcov(zcov,nflev,nsmax,'v')
251     continue
!
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,5,cvfile,iret)
          if (iret/=0) goto 261
        else
          open(jplun,file='covd',form='unformatted',                    &
     &       status='old',err=261)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,       &
     &              intlev,intl,'divergence','d')
        call chkcov(zcov,nflev,nsmax,'d')
261     continue
!
!
!         3. Read and diagnose covfiles           (STABAL96 set)
!
      elseif (cjbtype=='STABAL96') then
        print*,'Reading covariance files, set=',cjbtype
        allocate(zcov(nflev,nflev,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,4,cvfile,iret)
          if (iret/=0) goto 311
        else
          open(jplun,file='covv',form='unformatted',                    &
     &       status='old',err=311)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,       &
     &              intlev,intl,'total vorticity','v')
        call chkcov(zcov,nflev,nsmax,'v')
311     continue
!
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,12,cvfile,iret)
          if (iret/=0) goto 321
        else
          open(jplun,file='covd',form='unformatted',                    &
     &       status='old',err=321)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,       &
     &              intlev,intl,'unbal divergence','du')
        call chkcov(zcov,nflev,nsmax,'du')
321     continue
!
        if (llgsa) then
          call rdgsacov(zcov,nflev,nsmax,17,cvfile,iret)
          if (iret/=0) goto 331
        else
          open(jplun,file='covqu',form='unformatted',                   &
     &       status='old',err=331)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev,nflev,nsmax,ndgl,ppdeltax,jlogmax,       &
     &              intlev,intl,'unbal specific humidity','qu')
        call chkcov(zcov,nflev,nsmax,'qu')
331     continue
!
        if (allocated(zcov)) deallocate(zcov)
        allocate (zcov(nflev+1,nflev+1,0:nsmax))
        if (llgsa) then
          call rdgsacov(zcov,nflev+1,nsmax,14,cvfile,iret)
          if (iret/=0) goto 341
        else
          open(jplun,file='covtps',form='unformatted',                  &
     &       status='old',err=341)
          read(jplun) zcov
          close(jplun)
        endif
        call diacov(zcov,nflev+1,nflev,nsmax,ndgl,ppdeltax,jlogmax,     &
     &              intlev,intl,'unbal T,lnps','tu')
        call chkcov(zcov,nflev+1,nsmax,'tpsu')
341     continue
!
!                Other file types
!
      else
        call abor1('Unknown Jb configuration.')
      endif
!
      ENDSUBROUTINE DIAGCOV
!----------------------------------------------------------------------
      subroutine chkcov(pcov,kdim,nsmax,cdtag)
!
!       Check the good behaviour of a set of covariances
!
!                          F. Bouttier ECMWF Oct 96
!
      IMPLICIT NONE
!
      INTEGER, PARAMETER :: jplun=67
      INTEGER :: KDIM,NSMAX
      REAL(KIND=8) :: pcov(kdim,kdim,0:nsmax)
      REAL(KIND=8) :: zmat(kdim,kdim),zvec(kdim,kdim),zval(kdim)
      character(len=*) :: cdtag
      character cfile*20
      INTEGER :: J1,J2,JN
      REAL(KIND=8) :: ZAVG,ZMAX,ZZZ
!
!         1. Check symmetry
!
      print*,'    checking symmetry'
      do jn=0,nsmax
        zmax=0.0_8
        zavg=0.0_8
        do j1=1,kdim
          zavg=zavg+pcov(j1,j1,jn)/REAL(kdim,KIND=8)
          do j2=1,j1-1
            zmax=max(zmax, abs(pcov(j1,j2,jn)-pcov(j2,j1,jn)) )
          enddo
        enddo
        if (zmax>zavg*1.E-4_8) print*,' Warning :',                       &
     &    ' nonsymmetric at n=',jn,' maxdiff=',zmax
      enddo
!
!         2. Check positive definiteness & condition number
!
      print*,'   checking positive definiteness'
      cfile='conum'//cdtag//'.y'
      print*,'   & writing condition numbers on file ',cfile
      open(jplun,file=cfile)
      do jn=0,nsmax
        zmat(:,:)=pcov(:,:,jn)
        call eigenmd(zmat,zvec,zval,kdim)
        if (zval(kdim)<tiny(zzz)) then
          if(abs(zval(kdim))<zval(1)*1.E-4_8)then
            print*,' Warning: weakly nondefpos n=',jn,                  &
     &             ' mineigval=',zval(kdim)
            write(jplun,*) jn,999.0_8
          elseif(abs(zval(kdim)*zval(1))<tiny(zzz))then
            print*,' ERROR - null covariances at n=',jn
            write(jplun,*) jn,0.0_8
          else
            print*,' ERROR - strongly negative at n=',jn,               &
     &             ' minaxeigvals=',zval(kdim),zval(1)
            write(jplun,*) jn,999.0_8
          endif
        else
          write(jplun,*) jn,zval(1)/zval(kdim)
        endif
      enddo
      close(jplun)
!
      return
      ENDSUBROUTINE CHKCOV
!----------------------------------------------------------------------
      subroutine eigenmd(pmatrix,pmodes,peigenv,kdim)
!
!      provides an IFS-like interface to SSYEV (LAPACK/BLAS library)
!
!           Input:
!                   PMATRIX  -  Square matrix of dimension KDIM
!                   KDIM     -  Dimension of square matrix PMATRIX
!           Output:
!                   PMODES   -  Matrix of normalized eigenvectors of the
!                               matrix PMATRIX
!                   PEIGENV  -  Sorted square roots of the eigenvalues
!                               in descending order
      IMPLICIT NONE
!
      integer, intent(in) :: kdim
      REAL(KIND=8), intent(in)  :: pmatrix(kdim,kdim)
      REAL(KIND=8), intent(out) :: pmodes(kdim,kdim),peigenv(kdim)
      REAL(KIND=8) :: za(kdim,kdim),zwork(kdim*kdim),zeigval(kdim)
      INTEGER :: INFO,IWORK
      INTEGER :: J1,J2
!
!       1. Solve eigenproblem
!
      za(:,:)=pmatrix(:,:)
      iwork=kdim*kdim
!RJ: autodouble version!!!
!RJ #if (defined RS6K)
!RJ !     IBM version of ssyev.
      call dsyev('V','U',kdim,za,kdim,zeigval,zwork,iwork,info)
!RJ #else
!RJ       call ssyev('V','U',kdim,za,kdim,zeigval,zwork,iwork,info)
!RJ #endif
      if (info/=0) call abor1('ABORT IN EIGENMD AFTER CALL TO SSYEV')
!
!       2. Reorder the modes
!          Fix their signs like eigenmd
!
      do j1=1,kdim
        j2=kdim-j1+1
        if(zeigval(j2).gt.0.0_8)then
          peigenv(j1)=sqrt(zeigval(j2))
        else
          peigenv(j1)=-sqrt(-zeigval(j2))
        endif
        pmodes(:,j1)=za(:,j2)
        if(pmodes(kdim,j1)<0.0_8) pmodes(:,j1)=-pmodes(:,j1)
      enddo
!
      return
      ENDSUBROUTINE EIGENMD
!----------------------------------------------------------------------
