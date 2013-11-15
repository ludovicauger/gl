      MODULE biasfields

      implicit none
      save

      real, allocatable ::zbvor(:,:)
      real, allocatable ::zbdiv(:,:)
      real, allocatable ::zbt(:,:)
      real, allocatable ::zbq(:,:)
      real, allocatable ::zbsp(:)
      real, allocatable ::zbub(:)
      real, allocatable ::zbvb(:)

      end module biasfields

c---------------------------------------------------------
c     ##############
      PROGRAM FESTAT
c     ##############
c
c       Modifications :
c       ---------------
c     06-10-17 S. Stefanescu: nam_stat added
c     11-05-03 T. Montmerle and L. Berre: some cleaning
c
       logical lstabal,lanafbal
       character*40 outbal,outcvt,outcvu
       real    elon1,elat1,elon2,elat2,elon0,elat0,edelx
       integer nmsmax,nsmax,ndgl,ndlon,ndgux,ndlux,nflev,ncases
c---------------------------------------------------------

c* Reading of the namelist
c*------------------------

      open(1,file="nam_stat",form="formatted")

      read(1,*) nflev
      read(1,*) ncases
      read(1,*) lstabal
      read(1,*) lanafbal
      read(1,*) outbal
      read(1,*) outcvt
      read(1,*) outcvu
      read(1,*) elon1
      read(1,*) elat1
      read(1,*) elon2
      read(1,*) elat2
      read(1,*) elon0
      read(1,*) elat0
      read(1,*) nmsmax
      read(1,*) nsmax
      read(1,*) ndgl
      read(1,*) ndlon
      read(1,*) ndgux
      read(1,*) ndlux
      read(1,*) edelx
      close(1)     
c
      print*,'** FESTAT **'
      print*,'Reading of the namelist:'
      print*,'nflev',  nflev
      print*,'ncases', ncases
      print*,'lstabal',lstabal
      print*,'lanafbal',lanafbal
      print*,'outbal', outbal
      print*,'outcvt', outcvt
      print*,'outcvu', outcvu
      print*,'elon1' , elon1
      print*,'elat1' , elat1
      print*,'elon2' , elon2
      print*,'elat2' , elat2
      print*,'elon0' , elon0
      print*,'elat0' , elat0
      print*,'nmsmax', nmsmax
      print*,'nsmax' , nsmax
      print*,'ndgl'  , ndgl
      print*,'ndlon' , ndlon
      print*,'ndgux' , ndgux
      print*,'ndlux' , ndlux
      print*,'edelx' , edelx  
c
      call NMCSTAT(nflev,nsmax,nmsmax,ncases,lstabal,
     &             lanafbal,outbal,outcvt,outcvu,
     &             elon1,elat1,elon2,elat2,elon0,elat0,
     &             ndgl,ndlon,ndgux,ndlux,edelx)
c
      print*,'** FESTAT ENDS PROPERLY **'
      stop
      end
c
c------------------------------------------------------------------------

c     #######################################################
      subroutine NMCSTAT(nflev,nsmax,nmsmax,ncases,lstabal,
     &                   lanafbal,outbal,outcvt,outcvu,
     &                   elon1,elat1,elon2,elat2,elon0,elat0,
     &                   ndgl,ndlon,ndgux,ndlux,edelx)
c     #######################################################

      
c
c      Compute Jb covariances using NMC forecast differences
c      Non-sequential version
c
c       Modifications :
c       ---------------
c     93-12-06 E. Andersson : write original for NONSEP93 Jb   at ECMWF
c     96-10-14 J. Derber    : statistical balance for STABAL96 Jb
c     96-10-18 F. Bouttier  : f90 rewrite and big cleaning
c     97-04-25 F. Bouttier  : remove bin-files, support ozone
c     97-05-02 F. Bouttier  : def ozone balance
c     98-03-03 L. Berre     : adaptation to ALADIN and q balance
!     98-04-10 C. Fischer   : add Aladin mean wind
c     11-05-03 T. Montmerle and L. Berre: some cleaning, storage of biaises in module
c
c       Externals :   
c       -----------
c     pbopen,pbgrib,gribex,pbclose : EMOS library (GRIB code I/O)
c     sposv : LAPACK library (symposdef Cholesky linear system solver)
c
c     ------------------------------------------------------------------
      use biasfields

      parameter (ppdjkstar=1.5)

      real stps(nflev+1,2*nflev,0:nsmax)
      real stpsuv(nflev+1,4*nflev,0:nsmax)
      real sdiv(nflev,nflev,0:nsmax)
      real sq(nflev,3*nflev+1,0:nsmax)
      real, allocatable :: fact1(:)
c     fields
      real, allocatable :: spvor(:,:)
      real, allocatable :: spq(:,:)
      real, allocatable :: spdiv(:,:)
      real, allocatable :: spt(:,:)
      real, allocatable :: spsp(:)
      real, allocatable :: spub(:)
      real, allocatable :: spvb(:)
      integer kntmp(0:nmsmax),kmtmp(0:nsmax),
     1        nesm0(0:nmsmax),ncpl4m(0:nmsmax)                  
      logical lstabal,luvbal,lanafbal
      character*40 outbal,outcvt,outcvu
      real zwt,ppL
      integer jlogmax

c     ------------------------------------------------------------------
      print*,'====> Program NMCSTAT started for ncases:',ncases
      if (.not.lstabal) print*,'  Warning : computing only total covs'
      luvbal=.false.
      if (luvbal) then
        if (.not.lstabal) call abor1('LUVBAL requires LSTABAL.')
      endif
c
c The subroutine ellips is taken from the library XRD04,
c and is located in fa/ellips.F
      call ellips(nsmax,nmsmax,kntmp,kmtmp)
c The following commands were ~copied from ald/setup/suelap.F
c ncpl4m indicates the number of (jn,jm) couples linked with each jm
      do jm=0,nmsmax
        ncpl4m(jm)=4*(kntmp(jm)+1)
      enddo
c nesm0 indicates the position of the first (jn,jm) couple linked
c with jm, on the vector of length nspec2
      nesm0(0)=1
      do jm=1,nmsmax
        nesm0(jm)=nesm0(jm-1)+ncpl4m(jm-1)
      enddo
c
c nspec2 corresponds to the position of the last
c of the four elements linked with the last (jn,jm) couple = (0,nmsmax).
c (NB: ncpl4m(nmsmax)=4 because (0,nmsmax) is the only couple linked 
c with jm=nmsmax ). 
      nspec2=nesm0(nmsmax)+ncpl4m(nmsmax)-1
      print*,'nspec2=',nspec2,', nesm0(nmsmax)=',nesm0(nmsmax),
     1  ', ncpl4m(nmsmax)=',ncpl4m(nmsmax)

c Bias correction
c------------------
      allocate(spvor(nflev,nspec2))
      allocate(spdiv(nflev,nspec2))
      allocate(spt(nflev,nspec2))
      allocate(spsp(nspec2))
      allocate(spq(nflev,nspec2))
      allocate(spub(nflev))
      allocate(spvb(nflev))

c Allocation of bias fields
      allocate(zbvor(nflev,nspec2))
      allocate(zbdiv(nflev,nspec2))
      allocate(zbt(nflev,nspec2))
      allocate(zbsp(nspec2))
      allocate(zbq(nflev,nspec2))
      allocate(zbub(nflev))
      allocate(zbvb(nflev))
c
c  Compute biases of vor,div,T,sp,q
c 
      print*,'NMCSTAT: computing biases **'
      zbvor(:,:)=0.
      zbt(:,:)=0.
      zbdiv(:,:)=0.
      zbsp(:)=0.
      zbq(:,:)=0.
      zbub(:)=0.
      zbvb(:)=0.
      zwt=float(ncases)
      loopbias : do jcase=1,ncases
        print*,'NMCSTAT: reading data for bias, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,
     $         spub,spvb,jcase)

        zbvor(:,:)=zbvor(:,:)+spvor(:,:)/zwt
        zbt(:,:)  =  zbt(:,:)+  spt(:,:)/zwt
        zbdiv(:,:)=zbdiv(:,:)+spdiv(:,:)/zwt
        zbq(:,:)  =  zbq(:,:)+  spq(:,:)/zwt
        zbsp(:)   =   zbsp(:)+   spsp(:)/zwt
        zbub(:)   =   zbub(:)+   spub(:)/zwt
        zbvb(:)   =   zbvb(:)+   spvb(:)/zwt

      enddo loopbias

c
c calculation of the meridional length of the domain,
c for diagnostic purposes     
      ppL=ndgl*edelx/1000.
c
c calculation of a maximum logarithm of wave number,
c for diagnostic purposes
      jlogmax=int(10.*log(real(nsmax)))
c
      allocate(fact1(nspec2))
      fact1(:) = 0.
      stps(:,:,:) = 0.
      stpsuv(:,:,:) = 0.
      sdiv(:,:,:) = 0.
      sq(:,:,:) = 0.

      if (lstabal) then
        print*,'NMCSTAT: Computing linear regression vor->P'
        print*,'NMCSTAT: lstabal = ',lstabal
        print*,'NMCSTAT: lanafbal = ',lanafbal
        print*,'NMCSTAT: luvbal = ',luvbal

        if(lanafbal) then
         print*,'NMCSTAT: Using analytic f-plane hztal balance for Vor'
          call analvorp(nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1               edelx,fact1,elat1,elat2)
        else
          call abor1(' lanafbal must be set equal to true')
        endif
c
        print*,'NMCSTAT: Computing linear regression P->div'
        call regpdiv(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                 ncases,ppdjkstar,sdiv,fact1) 
        print*,'           regpdiv CPU time=',it2-it1
c
        print*,'NMCSTAT: Computing linear regression P,div->T,ps'
        call regpdt(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,ncases,
     1    ppdjkstar,stps,sdiv,fact1) 
        print*,'           regtps CPU time=',it2-it1
c
        if (luvbal) then
          print*,'NMCSTAT:Computing linear regression P,div,Ub,Vb->T,ps'
          call regpdtuv(nflev,nsmax,nmsmax,nspec2,
     $      nesm0,ncpl4m,ncases,ppdjkstar,stpsuv,sdiv,fact1)
          print*,'           regtpsuv CPU time=',it2-it1
        endif
!
        print*,'NMCSTAT: Computing linear regression P,div,T,ps->q'
        call regpdtq(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                 ncases,ppdjkstar,sq,stps,sdiv,fact1) 
        print*,'           regq CPU time=',it2-it1
c

        print*,'NMCSTAT: write the balance linear regression coeffs'
        call wgsabal(fact1,sq,stps,sdiv,nflev,nsmax,nmsmax,nspec2,
     &               outbal, elon1,elat1,elon2,elat2,elon0,elat0,
     &               ndgl,ndlon,ndgux,ndlux,ncases)

      endif

c 
      print*,'NMCSTAT: Computing vertical error covariances'

      call calcov(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1            ncases,ppdjkstar,stps,sq,sdiv,
     2            fact1,lstabal,
     3            elon1,elat1,elon2,elat2,elon0,elat0,
     4            ndgl,ndlon,ndgux,ndlux,outcvt,outcvu,ppL,
     5            jlogmax)

c
      print*,'NMCSTAT: Program NMCSTAT terminating ok.'
      return
      end
c
c----------------------------------------------------------------------
c     #######################################################
      subroutine analvorp(nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1               ppdeltax,fact1,elat1,elat2)
c     #######################################################
c
c
c       Calculate analytic horizontal balance coefficients(fact1,fact2)
c       corresponding to linear balance :
c
c       Author : L. Berre MF May 2007 (based on regvorp and fediabal)
c
c     Output :
c      fact1 - horizontal balance coeffient (f1)
C     ------------------------------------------------------------------
      real fact1(nspec2)
      real elat1,elat2,ppmeanlat
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
C     ------------------------------------------------------------------
      print*,'====> ANALVORP'
c
      fact1(:)=0.
      pppi=2*asin(1.)
      romega=0.7292115E-04
      ppmeanlat=(elat1+elat2)/2.
      zcc=-2.*romega*sin(ppmeanlat*pppi/180.)
c
      pply=(2*nsmax+2)*ppdeltax*1000.
      zfact1n=zcc*(( pply/(2.*pppi) )**2)
c
      mloop : do jm=0,nmsmax
        do jn=0,ncpl4m(jm)-1
          in=int(jn/4)
          inm=nesm0(jm)+jn
          zkstar=nsmax * sqrt( (float(in)/nsmax )**2 +
     1                         (float(jm)/nmsmax)**2 )
          if ( (jm.eq.0).and.(in.eq.0) ) then
            fact1(inm)=0.
          else
            fact1(inm)=zfact1n/(zkstar**2)
          endif
        enddo
      enddo mloop
c
      print*,'analvorp: end'
      return
      end
c
c----------------------------------------------------------------------
c     ##########################################################
      subroutine regpdiv(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                     ncases,ppdjkstar,pmat,fact1) 
c     ##########################################################
c
c      Estimate empirical vertical balance matrix pmat
c      by a linear regression between balanced mass Pb and div
c        Convert  Pb = [A].vor
c        Calibrate reglin div = [B].Pb
c              with [B]=[cov(Pb,Pb)]^-1 . [cov(div,Pb)]
c              and [B] restricted to be a vertical nflev x nflev matrix 
c              each jkstar : div(n,m) = [B(jkstar)].Pb(n,m) 
c
c      Author : J. Derber ECMWF Oct 96
c       Oct 96 F. Bouttier : cleaning
c       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
c       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
c
c    Input :
c      fact1  - horizontal balance coeffient (Beta 1)
c    Output :
c      pmat   - vertical coefficient matrix for creating balanced Div
c     ------------------------------------------------------------------
      use biasfields, only: zbvor, zbdiv

c            fields
      real spvor(nflev,nspec2),spt (nflev,nspec2),spdiv(nflev,nspec2)
      real spq  (nflev,nspec2),spsp(nspec2)
      real spub(nflev),spvb(nflev)
c            statistics
      real fact1(nspec2)
      real spp(nflev,nspec2)
      real covpp(nflev,nflev,0:nsmax),rhs(nflev,nflev,0:nsmax)
      real rhs_int(nflev,nflev,0:nsmax)
      real pmat(nflev,nflev,0:nsmax)
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
c new variables used for the bi-Fourier isotropy
c Total wave number
      real zkstar
c Number of (jn,jm) pairs of the WHOLE ellipse
c that are linked with each interval jkstar+/-ppdjkstar,
c multiplied by 4 
      real zink(0:nsmax)
c Pi parameter
      real pppi
c     --------------------------------------------------------------
      print*,'====> REGPDIV'

c Initialising the pi value
      pppi=2*asin(1.)
      
       pmat(:,:,:)=0.
        rhs(:,:,:)=0.
      covpp(:,:,:)=0.

      loopcase : do jcase=1,ncases
c
c            1.0 Read unbiased increments of vor,div
c
        print*,'regpdiv: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,
     2              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
c
c          1.5 Compute (Pb,Pb) and (Pb,div) covariances
c
c       Generate balanced mass (only) from vorticity
c
        mloop : do jm=0,nmsmax
         do jn=0,ncpl4m(jm)-1
           inm=nesm0(jm)+jn
           spp(:,inm)=fact1(inm)*spvor(:,inm)
         enddo
        enddo mloop

        zink(:)=0.
        kstarloop : do jkstar=0,nsmax

          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)

              zkstar=float(nsmax)*sqrt( (float(in)/float(nsmax ))**2 + 
     1                                  (float(jm)/float(nmsmax))**2 )

              if ( ( zkstar.ge.(float(jkstar)-ppdjkstar) ).and.
     1             ( zkstar.le.(float(jkstar)+ppdjkstar) ) ) then

                zink(jkstar)=zink(jkstar)+
     1              float(2**(min(1,in))) * float(2**(min(1,jm)))

                zmf=float(2**(min(1,in))) * float(2**(min(1,jm))) 
     1                / float(ncases)

                inm=nesm0(jm)+jn

c               --- Summing the jkstar-covariances  ---

                  do jlev=1,nflev
                    do ilev=1,nflev

                  covpp(ilev,jlev,jkstar)=covpp(ilev,jlev,jkstar)
     1              +zmf*spp(ilev,inm)*spp(jlev,inm)

                  rhs(ilev,jlev,jkstar)=rhs(ilev,jlev,jkstar)
     1              +zmf*spp(ilev,inm)*spdiv(jlev,inm)
                    enddo
                  enddo

              endif
            enddo
          enddo
        enddo kstarloop

      enddo loopcase

c normalization of spectral covariances by zink ;
c this is important only when one is interested
c by the physical order of magnitude of the covariances ;
c note that this normalization factor disappears 
c in the balance operator itself.
      do jkstar=0,nsmax
        covpp(:,:,jkstar)=covpp(:,:,jkstar)/zink(jkstar)
          rhs(:,:,jkstar)=  rhs(:,:,jkstar)/zink(jkstar)
      enddo


c
c          1.5 Writing total cross-covariance matrices
c

c calculating integrated spectral cross-covariances
      do jn=0,nsmax
          rhs_int(:,:,jn) = rhs(:,:,jn)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jn
      enddo

c writing the total cross-covariance matrix
      open(unit=27,file='covdp.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'',''Div model level'', ',
     1                 ' ''Div - Pb total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,
     1                 jj=nflev,1,-1)
      enddo
      close(27)
c
c          2. Empirical correction for ill-defined cov matrices
c
      if(ncases<nflev)then
        print*,'regpdiv : correcting ',nflev/ncases+1,
     1         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zs=0.
          do jl=1,nflev
            zs=zs+covpp(jl,jl,jn)/float(nflev)
          enddo
c           this formula goes to zero as ncases approaches nflev
          zs=zs*float(nflev-ncases)/float(nflev*ncases)/10.
          do jl=1,nflev
            covpp(jl,jl,jn)=covpp(jl,jl,jn)+zs
          enddo
        enddo
      endif
c
c         3. Solve linear regression problem div=f(Pb)
c
      do jn=1,nsmax
        call sposv('U',nflev,nflev,covpp(1,1,jn),nflev,
     1      rhs(1,1,jn),nflev,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          call abor1(' REGPDIV failed on SPOSV solver')
        endif
        do ilev=1,nflev
          do jlev=1,nflev
            pmat(ilev,jlev,jn)=rhs(jlev,ilev,jn)
          enddo
        enddo
      enddo
c
c
      print*,'regpdiv: end'
      return
      end
c
c------------------------------------------------------------------
c     #########################################################
      subroutine regpdt(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                  ncases,ppdjkstar,stps,sdiv,fact1) 
c     #########################################################
c
c        Estimate empirical vertical balance matrix stps by a linear
c      regression between (balanced mass, unbalanced div) and (T,ps):
c        Convert  divu = div - [B].Pb
c        Calibrate reglin (T,ps) = [C|D] [ Pb   ]
c                                        [ divu ]
c              with the usual reglin formula and C and D restricted to b
c              vertical nflev+1 x nflev matrices for each jkstar :
c                 (T,ps)(n,m) = [C(jkstar)].Pb(n,m) + [D(jkstar)].divu(n
c      Actually STPS is the set of block matrices [C|D], (nflev+1) x (2*
c
c      Author : J. Derber ECMWF Oct 96
c       Cleaned by F. Bouttier, Oct 96
c       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
c       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
c
c    Input :
c      fact1  - horizontal balance coeffient (Beta 1)
c      sdiv   - vertical coefficient matrix for creating balanced Div 
c    Output :
c      stps   - vertical coefficient matrix for creating balanced T,LnPs
c     ------------------------------------------------------------------
      use biasfields, only: zbvor, zbdiv, zbt, zbsp

c            fields
      real spvor(nflev,nspec2),spt (nflev,nspec2),spdiv(nflev,nspec2)
      real spq  (nflev,nspec2),spsp(nspec2)
      real spp(nflev,nspec2)
      real spub(nflev),spvb(nflev)
c            statistics
      real  covpd(2*nflev  ,2*nflev  ,0:nsmax)
      real    rhs(2*nflev  ,  nflev+1,0:nsmax)
      real covtps(  nflev+1,  nflev+1,0:nsmax)
c            isotropically integrated statistics
      real    covpd_int(2*nflev  ,2*nflev  ,0:nsmax)
      real covpdtps_int(2*nflev  ,  nflev+1,0:nsmax)
      real   covtps_int(  nflev+1,  nflev+1,0:nsmax)
      real stps(nflev+1,2*nflev,0:nsmax),sdiv(nflev,nflev,0:nsmax)
      real zxpd1(2*nflev)
      real fact1(nspec2)
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
c new variables used for the bi-Fourier isotropy
c Total wave number
      real zkstar
c Number of (jn,jm) pairs of the WHOLE ellipse
c that are linked with each interval jkstar+/-ppdjkstar,
c multiplied by 4 
      real zink(0:nsmax)
c Pi parameter
      real pppi
c     --------------------------------------------------------------
      print*,'====> REGPDT : computing (P|div,T|ps) covariances'

c Initialising the pi value
      pppi=2*asin(1.)

        stps(:,:,:)=0.
       covpd(:,:,:)=0.
         rhs(:,:,:)=0.
      covtps(:,:,:)=0.

      loopcase : do jcase=1,ncases

c
c            1.0 Read unbiased increments of vor,div,T,sp
c
        print*,'regpdt: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,
     $              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)
c
c          1.5 Compute (Pb|divu,Pb|divu) and (Tps,Pb|divu) covariances
c
c       Generate balanced mass (only) from vorticity
        mloop : do jm=0,nmsmax
         do jn=0,ncpl4m(jm)-1
           inm=nesm0(jm)+jn
           spp(:,inm)=fact1(inm)*spvor(:,inm)
         enddo
        enddo mloop

        kstarloop : do jkstar=0,nsmax
          zink(jkstar)=0.
          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)
              ipos=mod(jn,4)
              zkstar=float(nsmax)*sqrt( (float(in)/float(nsmax ))**2 + 
     1                                  (float(jm)/float(nmsmax))**2 )
              ikstar=int(zkstar)
              if ( ( zkstar.ge.(float(jkstar)-ppdjkstar) ).and.
     1             ( zkstar.le.(float(jkstar)+ppdjkstar) ) ) then
c the couple (0,0) is not mixed with the others since its energy is zero
                if ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) then
                  zink(jkstar)=zink(jkstar)+
     1                float(2**(min(1,in))) * float(2**(min(1,jm)))
                  zmf=float(2**(min(1,in))) * float(2**(min(1,jm))) 
     1                / float(ncases)
                  inm=nesm0(jm)+jn
c                                        Build 1 vectors of (Pb,divu)
                    zxpd1(1:nflev)=spp(:,inm)
cc the case nsmax is treated differently because nsmax+1 does not exist,
cc the case 0     is treated differently because pmat(:,:,0)=0.
                    if (( ikstar.lt.nsmax ).and.( ikstar.ne.0 )) then
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)
     1 -(float(ikstar)+1.-zkstar)*matmul(sdiv(:,:,ikstar)  ,spp(:,inm))
     1 -   (zkstar-float(ikstar))*matmul(sdiv(:,:,ikstar+1),spp(:,inm))
                    else
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)
     1                  -matmul(sdiv(:,:,ikstar),spp(:,inm))
                    endif
c                                        Covariances of (Pb,divu)
                    do j1=1,2*nflev
                      do j2=1,2*nflev
                        covpd(j1,j2,jkstar)=covpd(j1,j2,jkstar)+
     1                  zmf*zxpd1(j1)*zxpd1(j2)
                      enddo
                    enddo
c                                        Covariances of (Pb|divu,T|ps)
                    do j1=1,2*nflev
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)
     1                         +zmf*zxpd1(j1)*spt(j2,inm)
                      enddo
              rhs(j1,nflev+1,jkstar)=rhs(j1,nflev+1,jkstar)
     1                         +zmf*zxpd1(j1)*spsp(inm)
                    enddo

c                                        Covariances of (T,ps)
c                              and cross-covariances of (Pt,TPs)
                    do j1=1,nflev
                      do j2=1,nflev
              covtps(j1,j2,jkstar)=covtps(j1,j2,jkstar)
     1                         +zmf*spt(j1,inm)*spt(j2,inm)
                      enddo
              covtps(j1,nflev+1,jkstar)=covtps(j1,nflev+1,jkstar)
     1                         +zmf*spt(j1,inm)*spsp(inm)
                    enddo

                    do j2=1,nflev
              covtps(nflev+1,j2,jkstar)=covtps(nflev+1,j2,jkstar)
     1                         +zmf*spsp(inm)*spt(j2,inm)
                    enddo

              covtps(nflev+1,nflev+1,jkstar)=
     1                         covtps(nflev+1,nflev+1,jkstar)
     1                         +zmf*spsp(inm)*spsp(inm)

                endif
              endif
            enddo
          enddo

        enddo kstarloop

      enddo loopcase


c normalization of spectral covariances by zink ;
c this is important only when one is interested
c by the physical order of magnitude of the covariances ;
c note that this normalization factor disappears 
c in the balance operator itself.
      do jkstar=0,nsmax
        covtps(:,:,jkstar)=covtps(:,:,jkstar)/zink(jkstar)
         covpd(:,:,jkstar)= covpd(:,:,jkstar)/zink(jkstar)
           rhs(:,:,jkstar)=   rhs(:,:,jkstar)/zink(jkstar)
      enddo
c
c            1.5 Write cross-cov matrices between (T,Ps) and Pb
c
         covpd_int(:,:,:)=0.
      covpdtps_int(:,:,:)=0.
        covtps_int(:,:,:)=0.

      do jkstar=1,nsmax
           covpd_int(:,:,jkstar)= covpd(:,:,jkstar)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jkstar
        covpdtps_int(:,:,jkstar)=   rhs(:,:,jkstar)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jkstar
          covtps_int(:,:,jkstar)=covtps(:,:,jkstar)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jkstar
      enddo

      print*,'regpdt: writing covariances'
      open(unit=27,file='covtp.xy')
      print*,'   write average T-Pb covars '
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'', ''T model level'',',
     1               ' ''average T-Pb covs'''
      do jk=1,nflev
        write(27,*) (sum(covpdtps_int(jj,jk,:)),jj=nflev,1,-1)
      enddo
      close(27)

      open(unit=27,file='cortp.xy')
      print*,'   write average T-Pb correls '
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'', ''T model level'',',
     1               ' ''average T-Pb cors'''
      do jk=1,nflev
        write(27,*) (sum(covpdtps_int(jj,jk,:))/
     1          sqrt(sum(   covpd_int(jj,jj,:))*
     1               sum(  covtps_int(jk,jk,:))),jj=nflev,1,-1)
      enddo
      close(27)
c 
      open(unit=27,file='covpsp.y')
      do jj=1,nflev
        write(27,*)    jj ,
     1                 sum(covpdtps_int(jj,nflev+1,:))
      enddo
      close(27)
c
c            1.75 Write cross-cov matrices between (T,Ps) and divu
c

      open(unit=27,file='covtd.xy')
      print*,'   write average T-du covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''du model level'', ''T model level'',',
     1               ' ''average T-du covs'''
      do jk=1,nflev
        write(27,*) (sum(covpdtps_int(jj,jk,:)),
     1                 jj=2*nflev,nflev+1,-1)
      enddo 
      close(27)
c
      open(unit=27,file='covpsd.y')
      write(27,*) ' ''L27 model level of divu'',
     1              '' covariance (Pa.s-1) '' '
      write(27,*) ' '' covariance Ps/divu '' '
      do jj=nflev+1,2*nflev
        write(27,*)    jj-nflev ,
     1                 sum(covpdtps_int(jj,nflev+1,:))
      enddo
      close(27)

c
c            2. Empirical correction for ill-defined cov matrices
c
      if(ncases<nflev)then
        print*,'regpdt: correcting ',nflev/ncases+1,
     1         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zsp=0.
          zsd=0.
          do jl=1,nflev
            zsp=zsp+covpd(jl,jl,jn)/float(nflev)
            zsd=zsd+covpd(nflev+jl,nflev+jl,jn)/float(nflev)
          enddo
c           this formula goes to zero as ncases approaches nflev
          zsp=zsp*float(nflev-ncases)/float(nflev*ncases)/10.
          zsd=zsd*float(nflev-ncases)/float(nflev*ncases)/10.
          do jl=1,nflev
            covpd(jl,jl,jn)=covpd(jl,jl,jn)+zsp
            covpd(nflev+jl,nflev+jl,jn)=covpd(nflev+jl,nflev+jl,jn)+zsd
          enddo
        enddo
      endif
c
c           3. Solve linear regression problem (T,ps)=f(Pb,divu)
c
      print*,'regpdt: solving n-block (P,div)->T,ps linear regression'
      do jn=1,nsmax
        call sposv('U',2*nflev,nflev+1,covpd(1,1,jn),2*nflev,
     1      rhs(1,1,jn),2*nflev,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          print*,'  at jn=',jn
          call abor1(' REGPDT failed on SPOSV solver')
        endif
        stps(:,:,jn)=transpose(rhs(:,:,jn))
      enddo
c
      print*,'regpdt: end'
      return
      end
!
!--------------------------------------------------------------------
c     ###########################################################
      subroutine regpdtuv(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                    ncases,ppdjkstar,stpsuv,sdiv,fact1) 
c     ###########################################################
c
c        Estimate empirical vertical balance matrix stps by a linear
c      regression between (balanced mass, unbalanced div) and (T,ps):
c        Convert  divu = div - [B].Pb
c        Calibrate reglin (T,ps) = [C|D|S|T] [ Pb   ]
c                                            [ divu ]
!                                            [ Ubase]
!                                            [ Vbase]
c              with the usual reglin formula and C, D, S, T restricted t
c              vertical nflev+1 x nflev matrices for each jkstar :
c                 (T,ps)(n,m) = [C(jkstar)].Pb(n,m) + [D(jkstar)].divu(n
!                             + [S(jkstar)].Ub(0,0) + [T(jkstar)].Vb(0,0
c      Actually STPSUV is the set of block matrices 
!      [C|D|S|T], (nflev+1) x (4*nflev)
c
c      Author : J. Derber ECMWF Oct 96
c       Cleaned by F. Bouttier, Oct 96
c       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
!       Apr 98 C. Fischer  : add Aladin mean wind
c       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
c
c    Input :
c      fact1  - horizontal balance coeffient (Beta 1)
c      sdiv   - vertical coefficient matrix for creating balanced Div 
c    Output :
c      stpsuv - vertical coefficient matrix for creating balanced T,LnPs
!               including the mean wind
c     ------------------------------------------------------------------
      use biasfields, only: zbvor, zbdiv, zbt, zbsp, zbub, zbvb

c            fields
      real spvor(nflev,nspec2),spt (nflev,nspec2),spdiv(nflev,nspec2)
      real spq  (nflev,nspec2),spsp(nspec2)
      real spp(nflev,nspec2),spub(nflev),spvb(nflev)
c            statistics
      real covpduv(4*nflev  ,4*nflev  ,0:nsmax)
      real     rhs(4*nflev  ,  nflev+1,0:nsmax)
      real  covtps(  nflev+1,  nflev+1,0:nsmax)
c            isotropically integrated statistics
      real    covpduv_int(4*nflev  ,4*nflev  ,0:nsmax)
      real covpduvtps_int(4*nflev  ,  nflev+1,0:nsmax)
      real   covtps_int(  nflev+1,  nflev+1,0:nsmax)
      real covubvb(2*nflev,2*nflev)
      real stps(nflev+1,2*nflev,0:nsmax)
      real stpsuv(nflev+1,4*nflev,0:nsmax),sdiv(nflev,nflev,0:nsmax)
      real zxpd1(2*nflev),zxuv(2*nflev)
      real fact1(nspec2)
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
c new variables used for the bi-Fourier isotropy
c Total wave number
      real zkstar
c Number of (jn,jm) pairs of the WHOLE ellipse
c that are linked with each interval jkstar+/-ppdjkstar,
c multiplied by 4 
      real zink(0:nsmax)
c Pi parameter
      real pppi
c     --------------------------------------------------------------

c Initialising the pi value
      pppi=2*asin(1.)
!
      zxpd1(:)=0.

      print*,'====> REGPDTUV : computing (P|div|Ub|Vb,T|ps) cov'
         stps(:,:,:)=0.
       stpsuv(:,:,:)=0.
      covpduv(:,:,:)=0.
          rhs(:,:,:)=0.
       covtps(:,:,:)=0.
      loopcase : do jcase=1,ncases

c
c            1.0 Read unbiased increments of vor,div,T,sp,Ub,Vb
c
        print*,'regpdtuv: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,
     $              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)
           spub(:)=   spub(:)-   zbub(:)
           spvb(:)=   spvb(:)-   zbvb(:)
c
c          1.5 Compute (Pb|divu|Ub|Vb,Pb|divu|Ub|Vb) 
!              and (T|ps,Pb|divu|Ub|Vb) covariances
c
c       Generate balanced mass (only) from vorticity
        mloop : do jm=0,nmsmax
         do jn=0,ncpl4m(jm)-1
           inm=nesm0(jm)+jn
           spp(:,inm)=fact1(inm)*spvor(:,inm)
         enddo
        enddo mloop

        kstarloop : do jkstar=0,nsmax
          zink(jkstar)=0.
          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)
              ipos=mod(jn,4)
              zkstar=float(nsmax)*sqrt( (float(in)/float(nsmax ))**2 + 
     1                                  (float(jm)/float(nmsmax))**2 )
              ikstar=int(zkstar)
              if ( ( zkstar.ge.(float(jkstar)-ppdjkstar) ).and.
     1             ( zkstar.le.(float(jkstar)+ppdjkstar) ) ) then
c the couple (0,0) is not mixed with the others since its energy is zero
                if ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) then
                  zink(jkstar)=zink(jkstar)+
     1                float(2**(min(1,in))) * float(2**(min(1,jm)))
                  zmf=float(2**(min(1,in))) * float(2**(min(1,jm))) 
     1                / float(ncases)
                  inm=nesm0(jm)+jn
c                                        Build 2 vectors of (Pb,divu)
                    zxpd1(1:nflev)=spp(:,inm)
cc the case nsmax is treated differently because nsmax+1 does not exist,
cc the case 0     is treated differently because pmat(:,:,0)=0.
                    if (( ikstar.lt.nsmax ).and.( ikstar.ne.0 )) then
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)
     1 -(float(ikstar)+1.-zkstar)*matmul(sdiv(:,:,ikstar)  ,spp(:,inm))
     1 -   (zkstar-float(ikstar))*matmul(sdiv(:,:,ikstar+1),spp(:,inm))
                    else
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)
     1                  -matmul(sdiv(:,:,ikstar),spp(:,inm))
                    endif
!
!! mean wind: special case since there is only one real coefficient
                    if (ipos.eq.0) then
                      zxuv(1:nflev)=spub(:)
                      zxuv(nflev+1:2*nflev)=spvb(:)
                    else
                      zxuv(1:nflev)=0.
                      zxuv(nflev+1:2*nflev)=0.
                    endif
c                                  Covariances of (Pb,divu)
                    do j1=1,2*nflev
                      do j2=1,2*nflev
                        covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+
     1                  zmf*zxpd1(j1)*zxpd1(j2)
                      enddo
                    enddo
!
!                                  Covariances of (Pb,divu|Ub,Vb)
                    do j1=2*nflev+1,4*nflev
                      do j2=1,2*nflev
                        covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+
     $                  zmf*zxuv(j1-2*nflev)*zxpd1(j2)
                        covpduv(j2,j1,jkstar)=covpduv(j1,j2,jkstar)
                      enddo
                    enddo
c                                  Covariances of (Pb|divu,T|ps)
                    do j1=1,2*nflev
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)
     1                         +zmf*zxpd1(j1)*spt(j2,inm)
                      enddo
              rhs(j1,nflev+1,jkstar)=rhs(j1,nflev+1,jkstar)
     1                         +zmf*zxpd1(j1)*spsp(inm)
                    enddo
!                                  Covariances of (Ub|Vb,T|ps)
                    do j1=2*nflev+1,4*nflev
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)
     $                  +zmf*zxuv(j1-2*nflev)*spt(j2,inm)
                      enddo
              rhs(j1,nflev+1,jkstar)=rhs(j1,nflev+1,jkstar)
     $                  +zmf*zxuv(j1-2*nflev)*spsp(inm)
                    enddo
c                                        Covariances of (T,ps)
                    do j1=1,nflev
                      do j2=1,nflev
              covtps(j1,j2,jkstar)=covtps(j1,j2,jkstar)
     1                         +zmf*spt(j1,inm)*spt(j2,inm)
                      enddo
              covtps(j1,nflev+1,jkstar)=covtps(j1,nflev+1,jkstar)
     1                         +zmf*spt(j1,inm)*spsp(inm)
                    enddo

                    do j2=1,nflev
              covtps(nflev+1,j2,jkstar)=covtps(nflev+1,j2,jkstar)
     1                         +zmf*spsp(inm)*spt(j2,inm)
                    enddo

              covtps(nflev+1,nflev+1,jkstar)=
     1                         covtps(nflev+1,nflev+1,jkstar)
     1                         +zmf*spsp(inm)*spsp(inm)

                endif
              endif
            enddo
          enddo
!
!! mean wind: add the (Ub|Vb) covariance matrix for every jkstar
! multiplication by zink(jkstar) is necessary to keep consistent
! with the definitions of the spectral covariances by simple
! averages
          do j1=2*nflev+1,3*nflev
            do j2=2*nflev+1,3*nflev
              covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+
     $        zink(jkstar)*1.*
     $        spub(j1-2*nflev)*spub(j2-2*nflev)/float(ncases)
            enddo
          enddo
          do j1=2*nflev+1,3*nflev
            do j2=3*nflev+1,4*nflev
              covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+
     $        zink(jkstar)*1.*
     $        spub(j1-2*nflev)*spvb(j2-3*nflev)/float(ncases)
              covpduv(j2,j1,jkstar)=covpduv(j1,j2,jkstar)
            enddo
          enddo
          do j1=3*nflev+1,4*nflev
            do j2=3*nflev+1,4*nflev
              covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+
     $        zink(jkstar)*1.*
     $        spvb(j1-3*nflev)*spvb(j2-3*nflev)/float(ncases)
            enddo
          enddo

        enddo kstarloop

!
! compute the physical (Ub|Vb) cov matrix for prints
!
        do j1=1,nflev
          do j2=1,nflev
            covubvb(j1,j2)=covubvb(j1,j2)+
     $      spub(j1)*spub(j2)/float(ncases)
          enddo
        enddo
        do j1=1,nflev
          do j2=nflev+1,2*nflev
            covubvb(j1,j2)=covubvb(j1,j2)+
     $      spub(j1)*spvb(j2-nflev)/float(ncases)
            covubvb(j2,j1)=covubvb(j1,j2)
          enddo
        enddo
        do j1=nflev+1,2*nflev
          do j2=nflev+1,2*nflev
            covubvb(j1,j2)=covubvb(j1,j2)+
     $      spvb(j1-nflev)*spvb(j2-nflev)/float(ncases)
          enddo
        enddo

      enddo loopcase

!
! check for symmetry in covpduv
!
      print*,'regpdtuv: Print covpduv jkstar = 1'
      do jk=1,4*nflev
        print*,'level jk = ',jk
        print*,(covpduv(jk,jl,1),jl=1,4*nflev)
      enddo

c normalization of spectral covariances by zink ;
c this is important only when one is interested
c by the physical order of magnitude of the covariances ;
c note that this normalization factor disappears 
c in the balance operator itself.
      do jkstar=0,nsmax
        covtps(:,:,jkstar)= covtps(:,:,jkstar)/zink(jkstar)
       covpduv(:,:,jkstar)=covpduv(:,:,jkstar)/zink(jkstar)
           rhs(:,:,jkstar)=    rhs(:,:,jkstar)/zink(jkstar)
      enddo



c
c            1.5 Write cross-cov matrices between (T,Ps) and Pb
c
         covpduv_int(:,:,:)=0.
      covpduvtps_int(:,:,:)=0.
        covtps_int(:,:,:)=0.
      do jkstar=1,nsmax
           covpduv_int(:,:,jkstar)= covpduv(:,:,jkstar)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jkstar
        covpduvtps_int(:,:,jkstar)=   rhs(:,:,jkstar)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jkstar
          covtps_int(:,:,jkstar)=covtps(:,:,jkstar)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jkstar
      enddo

      open(unit=27,file='covtp.xy')
      print*,'   write average T-Pb covars '
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'', ''T model level'',',
     1               ' ''average T-Pb covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),jj=nflev,1,-1)
      enddo
      close(27)
cc
      open(unit=27,file='covpsp.y')
      do jj=1,nflev
        write(27,*)    jj ,
     1                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
c
c            1.75 Write cross-cov matrices between (T,Ps) and divu
c

      open(unit=27,file='covtd.xy')
      print*,'   write average T-du covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''du model level'', ''T model level'',',
     1               ' ''average T-du covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),
     1                 jj=2*nflev,nflev+1,-1)
      enddo 
      close(27)
c
      open(unit=27,file='covpsd.y')
      write(27,*) ' ''L27 model level of divu'',
     1              '' covariance (Pa.s-1) '' '
      write(27,*) ' '' covariance Ps/divu '' '
      do jj=nflev+1,2*nflev
        write(27,*)    jj-nflev ,
     1                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
c
c            1.8 Write cross-cov matrices between (T,Ps) and Ub
c
      open(unit=27,file='covtu.xy')
      print*,'   write average T-Ub covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Ub model level'', ''T model level'',',
     1               ' ''average T-Ub covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),
     1                 jj=3*nflev,2*nflev+1,-1)
      enddo 
      close(27)
c
      open(unit=27,file='covpsu.y')
      write(27,*) ' ''L27 model level of Ub'',
     1              '' covariance (Pa.m.s-1) '' '
      write(27,*) ' '' covariance Ps/Ub '' '
      do jj=2*nflev+1,3*nflev
        write(27,*)    jj-2*nflev ,
     1                 sum(covpduvtps_int(jj,nflev+1,:)) 
      enddo
      close(27)
c
c            1.85 Write cross-cov matrices between (T,Ps) and Vb
c
      open(unit=27,file='covtv.xy')
      print*,'   write average T-Vb covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Vb model level'', ''T model level'',',
     1               ' ''average T-Vb covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),
     1                 jj=4*nflev,3*nflev+1,-1)
      enddo 
      close(27)
c
      open(unit=27,file='covpsv.y')
      write(27,*) ' ''L27 model level of Vb'',
     1              '' covariance (Pa.m.s-1) '' '
      write(27,*) ' '' covariance Ps/Vb '' '
      do jj=3*nflev+1,4*nflev
        write(27,*)    jj-3*nflev ,
     1                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
!
!           1.9 Write cross-cov matrices between (Ub,Vb)
!
      open(unit=27,file='covuu.xy')
      print*,' Write average Ub-Ub covariances'
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Ub model level'', ''Ub model level'',',
     1               ' ''average Ub-Ub covs'''
      do jk=1,nflev
        write(27,*) (covubvb(jj,jk),
     1                 jj=nflev,1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covuv.xy')
      print*,' Write average Ub-Vb covariances'
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Ub model level'', ''Vb model level'',',
     1               ' ''average Ub-Vb covs'''
      do jk=1,nflev
        write(27,*) (covubvb(jj,jk),
     1                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covvv.xy')
      print*,' Write average Vb-Vb covariances'
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Vb model level'', ''Vb model level'',',
     1               ' ''average Vb-Vb covs'''
      do jk=nflev+1,2*nflev
        write(27,*) (covubvb(jj,jk),
     1                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)
c
c            2. Empirical correction for ill-defined cov matrices
c
      if(ncases<nflev)then
        print*,' regpdtuv : correcting ',nflev/ncases+1,
     1         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zsp=0.
          zsd=0.
          zsu=0.
          zsv=0.
          do jl=1,nflev
            zsp=zsp+covpduv(jl,jl,jn)/float(nflev)
            zsd=zsd+covpduv(nflev+jl,nflev+jl,jn)/float(nflev)
            zsu=zsu+covpduv(2*nflev+jl,2*nflev+jl,jn)/float(nflev)
            zsv=zsv+covpduv(3*nflev+jl,3*nflev+jl,jn)/float(nflev)
          enddo
c           this formula goes to zero as ncases approaches nflev
          zsp=zsp*float(nflev-ncases)/float(nflev*ncases)/10.
          zsd=zsd*float(nflev-ncases)/float(nflev*ncases)/10.
          zsu=zsu*float(nflev-ncases)/float(nflev*ncases)/10.
          zsv=zsv*float(nflev-ncases)/float(nflev*ncases)/10.
          do jl=1,nflev
            covpduv(jl,jl,jn)=covpduv(jl,jl,jn)+zsp
            covpduv(nflev+jl,nflev+jl,jn)=
     $             covpduv(nflev+jl,nflev+jl,jn)+zsd
            covpduv(2*nflev+jl,2*nflev+jl,jn)=
     $             covpduv(2*nflev+jl,2*nflev+jl,jn)+zsu
            covpduv(3*nflev+jl,3*nflev+jl,jn)=
     $             covpduv(3*nflev+jl,3*nflev+jl,jn)+zsv
          enddo
        enddo
      endif
c
c           3. Solve linear regression problem (T,ps)=f(Pb,divu,Ub,Vb)
c
!
! save cov matrix for a later check on the eigenvalues
!
      open(unit=20,file='covpduv.dat',form='unformatted')
      do j1=1,4*nflev
        do j2=1,4*nflev
          write (20) covpduv(j1,j2,1)
        enddo
      enddo
      close (20)

      print*,'regpdtuv: solving n-block (P,div,Ub,Vb)',
     $       '->T,ps linear regression'
      info = 0
      do jn=1,nsmax
        call sposv('U',4*nflev,nflev+1,covpduv(1,1,jn),4*nflev,
     1      rhs(1,1,jn),4*nflev,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          print*,'  at jn=',jn
          call abor1(' REGPDTUV failed on SPOSV solver')
        endif
        stpsuv(:,:,jn)=transpose(rhs(:,:,jn))
      enddo
c
      print*,'regpdtuv: end'
      return
      end
c------------------------------------------------------------------
c     #############################################################
      subroutine regpdtq(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                     ncases,ppdjkstar,sq,stps,sdiv,fact1) 
c     #############################################################
c
c      Estimate empirical vertical balance matrix pmat
c      by a linear regression between (Pb, divu, Tpsu) and q
c        Convert  Pb = [A].vor
c        Convert  divu = div - [B].Pb
c        Convert (T,ps)u = (T,Ps) - [C|D] [ Pb   ]
c                                         [ divu ]
c        Calibrate reglin q = [E|F|G] [ Pb   ]
c                                     [ divu ]
c                                     [ Tpsu ]
c              with the usual reglin formula and E,F,G restricted to be
c              vertical nflev x nflev(+1) matrices for each jkstar :
c      q(n,m) = [E(jkstar)].Pb(n,m) + [F(jkstar)].divu(n,m)+ [G(jkstar)]
c      Actually sq is the set of block matrices [E|F|G], (nflev) x (3*nf
c
c      Author : J. Derber ECMWF Oct 96
c      January 98 L.Berre : adaptation of regpdt for humidity
c      May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
c
c    Input :
c      fact1    - horizontal balance coeffient (Beta 1)
C      sdiv,stps- vertical coeff matrix to define balanced div and T,lnP
c    Output :
c      sq     - vertical coefficient matrix for creating balanced q
c     --------------------------------------------------------------
      use biasfields, only: zbvor, zbdiv, zbt, zbq, zbsp

c            fields
      real spvor(nflev,nspec2),spt (nflev,nspec2),spdiv(nflev,nspec2)
      real spq  (nflev,nspec2),spsp(nspec2)
      real spp(nflev,nspec2),spub(nflev),spvb(nflev)
c            statistics
      real  covpdt(3*nflev+1,3*nflev+1,0:nsmax)
      real     rhs(3*nflev+1,  nflev  ,0:nsmax)
      real rhs_int(3*nflev+1,  nflev  ,0:nsmax)
      real    stps(  nflev+1,2*nflev  ,0:nsmax)
      real    sdiv(  nflev  ,  nflev  ,0:nsmax)
      real      sq(  nflev  ,3*nflev+1,0:nsmax)
      real zxpd1(3*nflev+1)
      real fact1(nspec2)
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
c new variables used for the bi-Fourier isotropy
c Total wave number
      real zkstar
c Number of (jn,jm) pairs of the WHOLE ellipse
c that are linked with each interval jkstar+/-ppdjkstar,
c multiplied by 4 
      real zink(0:nsmax)
c Pi parameter
      real pppi
c     --------------------------------------------------------------
c Initialising the pi value
      pppi=2*asin(1.)

      print*,'====> REGPDTQ: computing (P|div|Tps,q) covariances'
          sq(:,:,:)=0.
      covpdt(:,:,:)=0.
         rhs(:,:,:)=0.

      loopcase : do jcase=1,ncases

c
c            1.0 Read unbiased increments of vor,div,T,sp
c
        print*,'regpdtq: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,
     $              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spq(:,:)=  spq(:,:)-  zbq(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)
c
c          1.5 Compute (Pb|divu|Tpsu,Pb|divu|Tpsu) and (q,PB|divu|Tpsu) 
c
c       Generate balanced mass (only) from vorticity
        mloop : do jm=0,nmsmax
         do jn=0,ncpl4m(jm)-1
           inm=nesm0(jm)+jn
           spp(:,inm)=fact1(inm)*spvor(:,inm)
         enddo
        enddo mloop

        kstarloop : do jkstar=0,nsmax
          zink(jkstar)=0.
          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)
              ipos=mod(jn,4)
              zkstar=float(nsmax)*sqrt( (float(in)/float(nsmax ))**2 + 
     1                                  (float(jm)/float(nmsmax))**2 )
              ikstar=int(zkstar)
              if ( ( zkstar.ge.(float(jkstar)-ppdjkstar) ).and.
     1             ( zkstar.le.(float(jkstar)+ppdjkstar) ) ) then
c the couple (0,0) is not mixed with the others since its energy is zero
                if ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) then
                  zink(jkstar)=zink(jkstar)+
     1                float(2**(min(1,in))) * float(2**(min(1,jm)))
                  zmf=float(2**(min(1,in))) * float(2**(min(1,jm))) 
     1                / float(ncases)
                  inm=nesm0(jm)+jn
c                                        Build 2 vectors of (Pb,divu,Tps
                    zxpd1(1:nflev)=spp(:,inm)
cc the case nsmax is treated differently because nsmax+1 does not exist,
cc the case 0     is treated differently because pmat(:,:,0)=0.
                    if (( ikstar.lt.nsmax ).and.( ikstar.ne.0 )) then

                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)
     1 -(float(ikstar)+1.-zkstar)*matmul(sdiv(:,:,ikstar)  ,spp(:,inm))
     1 -   (zkstar-float(ikstar))*matmul(sdiv(:,:,ikstar+1),spp(:,inm))

                      zxpd1(2*nflev+1:3*nflev)=spt(:,inm)
     1 -(float(ikstar)+1.-zkstar)*
     1   matmul( stps(1:nflev,1:nflev,ikstar),
     1            spp(:,inm) )
     1 -   (zkstar-float(ikstar))*
     1   matmul( stps(1:nflev,1:nflev,ikstar+1),
     1            spp(:,inm) )
     1 -(float(ikstar)+1.-zkstar)*
     1   matmul( stps(1:nflev,nflev+1:2*nflev,ikstar),
     1            zxpd1(nflev+1:2*nflev) )
     1 -   (zkstar-float(ikstar))*
     1   matmul( stps(1:nflev,nflev+1:2*nflev,ikstar+1),
     1            zxpd1(nflev+1:2*nflev) )


                      zxpd1(3*nflev+1)=spsp(inm)
     1 -(float(ikstar)+1.-zkstar)*
     1   sum( stps(nflev+1,1:nflev,ikstar)*
     1            spp(:,inm) )
     1 -   (zkstar-float(ikstar))*
     1   sum( stps(nflev+1,1:nflev,ikstar+1)*
     1            spp(:,inm) )
     1 -(float(ikstar)+1.-zkstar)*
     1   sum( stps(nflev+1,nflev+1:2*nflev,ikstar)*
     1            zxpd1(nflev+1:2*nflev) )
     1 -   (zkstar-float(ikstar))*
     1   sum( stps(nflev+1,nflev+1:2*nflev,ikstar+1)*
     1            zxpd1(nflev+1:2*nflev) )

                    else

                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)
     1                  -matmul(sdiv(:,:,ikstar),spp(:,inm))


                      zxpd1(2*nflev+1:3*nflev)=spt(:,inm)
     1 -matmul(stps(1:nflev,1:nflev        ,ikstar),spp(:,inm))
     1 -matmul(stps(1:nflev,nflev+1:2*nflev,ikstar)
     1         ,zxpd1(nflev+1:2*nflev))


                      zxpd1(3*nflev+1)=spsp(inm)
     1 -sum(stps(nflev+1,1:nflev        ,ikstar)*spp(:,inm))
     1 -sum(stps(nflev+1,nflev+1:2*nflev,ikstar)*zxpd1(nflev+1:2*nflev))

                    endif
c                                        Covariances of (Pb,divu,Tpsu)
                    do j1=1,3*nflev+1
                      do j2=1,3*nflev+1
                        covpdt(j1,j2,jkstar)=covpdt(j1,j2,jkstar)+
     1                  zmf*zxpd1(j1)*zxpd1(j2)
                      enddo
                    enddo
c                                        Covariances of (Pb|divu|Tpsu,q)
                    do j1=1,3*nflev+1
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)
     1                         +zmf*zxpd1(j1)*spq(j2,inm)
                      enddo
                    enddo

                endif
              endif
            enddo
          enddo

        enddo kstarloop

      enddo loopcase


c normalization of spectral covariances by zink ;
c this is important only when one is interested
c by the physical order of magnitude of the covariances ;
c note that this normalization factor disappears 
c in the balance operator itself.
      do jkstar=0,nsmax
         covpdt(:,:,jkstar)= covpdt(:,:,jkstar)/zink(jkstar)
            rhs(:,:,jkstar)=    rhs(:,:,jkstar)/zink(jkstar)
      enddo

c
c          1.5 Writing total cross-covariance matrices
c

c calculating integrated spectral cross-covariances
      do jn=0,nsmax
          rhs_int(:,:,jn) = rhs(:,:,jn)*
     1                   (float(nmsmax)/float(nsmax))*8.*pppi*jn
      enddo

c writing the total cross-covariance matrix
      print*,'regpdtq: writing covariances'
      open(unit=27,file='covqp.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'',''q model level'', ',
     1                 ' ''q - Pb total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,
     1                 jj=nflev,1,-1)
      enddo
      close(27)

c writing the total cross-covariance matrix
      open(unit=27,file='covqd.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''divu model level'',''q model level'', ',
     1                 ' ''q - divu total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,
     1                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)

c writing the total cross-covariance matrix
      open(unit=27,file='covqt.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Tu model level'',''q model level'', ',
     1                 ' ''q - Tu total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,
     1                 jj=3*nflev,2*nflev+1,-1)
      enddo
      close(27)
c
c            2. Empirical correction for ill-defined cov matrices
c
      if(ncases<nflev)then
        print*,' regpdt : correcting ',nflev/ncases+1,
     1         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zsp=0.
          zsd=0.
          zst=0.
          do jl=1,nflev
            zsp=zsp+covpdt(jl,jl,jn)/float(nflev)
            zsd=zsd+covpdt(nflev+jl,nflev+jl,jn)/float(nflev)
            zst=zst+covpdt(2*nflev+jl,2*nflev+jl,jn)/float(nflev+1)
          enddo
            zst=zst+covpdt(3*nflev+1 ,3*nflev+1 ,jn)/float(nflev+1)
c           this formula goes to zero as ncases approaches nflev
          zsp=zsp*float(nflev-ncases)/float(nflev*ncases)/10.
          zsd=zsd*float(nflev-ncases)/float(nflev*ncases)/10.
          zst=zst*float(nflev+1-ncases)/float((nflev+1)*ncases)/10.
          do jl=1,nflev
            covpdt(jl,jl,jn)=covpdt(jl,jl,jn)+zsp
            covpdt(nflev+jl,nflev+jl,jn)=
     1        covpdt(nflev+jl,nflev+jl,jn)+zsd
            covpdt(2*nflev+jl,2*nflev+jl,jn)=
     1        covpdt(2*nflev+jl,2*nflev+jl,jn)+zst
          enddo
            covpdt(3*nflev+1,3*nflev+1,jn)=
     1        covpdt(3*nflev+1,3*nflev+1,jn)+zst
        enddo
      endif
c
c           3. Solve linear regression problem (q)=f(Pb,divu,Tpsu)
c
      print*,'regpdtq: ',
     1       'solving n-block (P,div,Tps)->q linear regression'
      do jn=1,nsmax
        call sposv('U',3*nflev+1,nflev,covpdt(1,1,jn),3*nflev+1,
     1      rhs(1,1,jn),3*nflev+1,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          print*,'  at jn=',jn
          call abor1(' REGPDTQ failed on SPOSV solver')
        endif
        sq(:,:,jn)=transpose(rhs(:,:,jn))
      enddo
c
      print*,'regpdtq: end'
      return
      end

c------------------------------------------------------------------
c     #########################################################
      subroutine calcov(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,
     1                  ncases,ppdjkstar,stps,sq,sdiv,
     2                  fact1,ldbal,
     3                  elon1,elat1,elon2,elat2,elon0,elat0,
     4                  ndgl,ndlon,ndgux,ndlux,outcvt,outcvu,ppL,
     5                  jlogmax)
c     #########################################################

c
c     Compute biases
c     Compute covariances as defined by the balance
c     Write them on stat-files
c
c       Author : J. Derber ECMWF Oct 96
c       Cleaned by F. Bouttier, Oct 96
c       L. Berre adapted to bi-Fourier ALADIN and added humidity, Mar 98
c       May 11 T. Montmerle and L. Berre: some cleaning, use of pre-computed biaises
C
C      Input:
C    fact1        - horizontal balance coeffient (f1)
C    sq           - vertical coeff matrix to define balanced q
C    sdiv,stps    - vertical coeff matrix to define balanced div and T,l
C    ldbal        - true if a balance is applied
C     ------------------------------------------------------------------
       use biasfields, only: zbvor, zbdiv, zbt, zbq, zbsp

       real    elon1,elat1,elon2,elat2,elon0,elat0
       integer nmsmax,nsmax,ndgl,ndlon,ndgux,ndlux,nflev,
     &         ncases
       character*40 outcvt,outcvu
c            fields
      real spvor(nflev,nspec2),spq(nflev,nspec2)
      real spdiv(nflev,nspec2),spt(nflev,nspec2),spsp(nspec2)
      real spub(nflev),spvb(nflev)
c             balance coeffs
      real fact1(nspec2)
      real stps(nflev+1,2*nflev,0:nsmax),sq(nflev,3*nflev+1,0:nsmax)
      real sdiv(nflev,nflev,0:nsmax)
c             total variances
      real zvarv(nflev),zvarq(nflev)
      real zvard(nflev),zvart(nflev)
      real zvarqu(nflev),zvardu(nflev),zvartu(nflev)
c              balanced/unbalanced internal variables
      real   zdivb(nflev,nspec2)
      real     zqb(nflev,nspec2),  zqbpb(nflev,nspec2),
     1     zqbdivu(nflev,nspec2),zqbtpsu(nflev,nspec2)
      real     ztb(nflev,nspec2),  ztbpb(nflev,nspec2),
     1     ztbdivu(nflev,nspec2)
      real zspb(nspec2),zspbpb(nspec2),zspbdivu(nspec2)
      real zqu(nflev,nspec2),zdivu(nflev,nspec2)
      real ztu(nflev,nspec2),zspu(nspec2)
c             total jkstar-covariances 
c             that are finally isotropically integrated 
      real      zcv(nflev,nflev,0:nsmax),     zcq(nflev,nflev,0:nsmax)
      real      zcd(nflev,nflev,0:nsmax)
      real   zcqbpb(nflev,nflev,0:nsmax),zcqbdivu(nflev,nflev,0:nsmax)
      real zcqbtpsu(nflev,nflev,0:nsmax)
      real      zct(nflev+1,nflev+1,0:nsmax),
     1       zctbpb(nflev+1,nflev+1,0:nsmax),
     1     zctbdivu(nflev+1,nflev+1,0:nsmax)
      real zcqu(nflev,nflev,0:nsmax)
      real zcdu(nflev,nflev,0:nsmax)
      real zctu(nflev+1,nflev+1,0:nsmax)
c
      real ppL
      integer jlogmax
c
      real     ratiologqbpb(nflev  ,0:jlogmax)
      real   ratiologqbdivu(nflev  ,0:jlogmax)
      real   ratiologqbtpsu(nflev  ,0:jlogmax)
      real     ratiologtbpb(nflev+1,0:jlogmax)
      real   ratiologtbdivu(nflev+1,0:jlogmax)
c Total wave number
      real zmf, zkstar
c Number of (jn,jm) pairs of the WHOLE ellipse
c that are linked with each interval jkstar+/-ppdjkstar,
c multiplied by 4 ; the "representativeness" of each (jm,in) couple of t
c quarter of ellipse relative to the whole ellipse is taken into account
c *1 for (0,0), *2 for (*,0) and (0,*), *4 for (*,*),
c where * is any positive number different from 0.
      real zink(0:nsmax)
c Pi parameter
      real pppi
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
      logical ldbal
c-----------------------------------------------------------

      print*,'===> CALCOV:  dkstar=',ppdjkstar

c Initialising the pi value
      pppi=2*asin(1.)

c
      print*,'calcov : computing all vertical covariance matrices'
           zcv(:,:,:)=0.
           zcq(:,:,:)=0.
        zcqbpb(:,:,:)=0.
      zcqbdivu(:,:,:)=0.
      zcqbtpsu(:,:,:)=0.
           zcd(:,:,:)=0.
           zct(:,:,:)=0.
        zctbpb(:,:,:)=0.
      zctbdivu(:,:,:)=0.
          zcqu(:,:,:)=0.
          zcdu(:,:,:)=0.
          zctu(:,:,:)=0.

      zwt=float(ncases)

      loopcov : do jcase=1,ncases
c
c            2. Read unbiased increments of vor,div,T,ps,q
c            and deduce unbiased increments of vor,qu,divu,Tu,psu
c
        print*,'calcov: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,
     $         spub,spvb,jcase)

        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spq(:,:)=  spq(:,:)-  zbq(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)

        if (ldbal) then
          call balstat(nflev,nsmax,nmsmax,nesm0,ncpl4m,nspec2,
     1     spvor,spdiv,spt,spsp,spq,
     1     zqb,zdivb,ztb,zspb,
     1     zqbpb,zqbdivu,zqbtpsu,ztbpb,ztbdivu,zspbpb,zspbdivu,
     1     fact1,sq,sdiv,stps)

            zqu(:,:)=  spq(:,:)-  zqb(:,:)
          zdivu(:,:)=spdiv(:,:)-zdivb(:,:)
            ztu(:,:)=  spt(:,:)-  ztb(:,:)
             zspu(:)=   spsp(:)-   zspb(:)
        endif

c              3. Compute jkstar-covariances of 
c                 q,div,T,Pb,vor,divb,qb
c Calculating the mean value of each jkstar-covariance 
c in the interval jkstar+/-ppdjkstar;
c and the weights to be given to the different couples (in,jm) when
c calculating the global variance ; the zink array must take these
c weights into account too)
        print*,'calcov: summing covariances'
        loopstar : do jkstar=0,nsmax
          zink(jkstar)=0.
          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)
              ipos=mod(jn,4)
c additional test to avoid mixing the wave number (0,0)
c with the other spectral couples
             IF ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) THEN
              zkstar=float(nsmax)*sqrt( (float(in)/float(nsmax ))**2 +
     1                                  (float(jm)/float(nmsmax))**2 )
              if ( ( zkstar.ge.(float(jkstar)-ppdjkstar) ).and.
     1             ( zkstar.le.(float(jkstar)+ppdjkstar) ) ) then
                zink(jkstar)=zink(jkstar)+
     1              float(2**(min(1,in))) * float(2**(min(1,jm)))
                zmf=float(2**(min(1,in))) * float(2**(min(1,jm)))/zwt
                inm=nesm0(jm)+jn

c               --- Summing the jkstar-covariances of total variables --
                    do jl=1,nflev
                      do jk=1,jl

          zcv(jk,jl,jkstar)=zcv(jk,jl,jkstar)+
     1                      zmf*spvor(jl,inm)*spvor(jk,inm)
          zcq(jk,jl,jkstar)=zcq(jk,jl,jkstar)+
     1                      zmf*spq(jl,inm)*spq(jk,inm)
          zcqbpb(jk,jl,jkstar)=zcqbpb(jk,jl,jkstar)+
     1                      zmf*zqbpb(jl,inm)*zqbpb(jk,inm)
          zcqbdivu(jk,jl,jkstar)=zcqbdivu(jk,jl,jkstar)+
     1                      zmf*zqbdivu(jl,inm)*zqbdivu(jk,inm)
          zcqbtpsu(jk,jl,jkstar)=zcqbtpsu(jk,jl,jkstar)+
     1                      zmf*zqbtpsu(jl,inm)*zqbtpsu(jk,inm)
          zcd(jk,jl,jkstar)=zcd(jk,jl,jkstar)+
     1                      zmf*spdiv(jl,inm)*spdiv(jk,inm)
          zct(jk,jl,jkstar)=zct(jk,jl,jkstar)+
     1                      zmf*spt(jl,inm)*spt(jk,inm)
          zctbpb(jk,jl,jkstar)=zctbpb(jk,jl,jkstar)+
     1                      zmf*ztbpb(jl,inm)*ztbpb(jk,inm)
          zctbdivu(jk,jl,jkstar)=zctbdivu(jk,jl,jkstar)+
     1                      zmf*ztbdivu(jl,inm)*ztbdivu(jk,inm)
                      enddo
                    enddo
                    do jl=1,nflev
                      zct(jl,nflev+1,jkstar)=
     1                  zct(jl,nflev+1,jkstar)+
     1                  zmf*spsp(inm)*spt(jl,inm)
                      zctbpb(jl,nflev+1,jkstar)=
     1                  zctbpb(jl,nflev+1,jkstar)+
     1                  zmf*zspbpb(inm)*ztbpb(jl,inm)
                      zctbdivu(jl,nflev+1,jkstar)=
     1                  zctbdivu(jl,nflev+1,jkstar)+
     1                  zmf*zspbdivu(inm)*ztbdivu(jl,inm)
                    enddo
                    zct(nflev+1,nflev+1,jkstar)=
     1                zct(nflev+1,nflev+1,jkstar)+
     1                zmf*spsp(inm)*spsp(inm)
                    zctbpb(nflev+1,nflev+1,jkstar)=
     1                zctbpb(nflev+1,nflev+1,jkstar)+
     1                zmf*zspbpb(inm)*zspbpb(inm)
                    zctbdivu(nflev+1,nflev+1,jkstar)=
     1                zctbdivu(nflev+1,nflev+1,jkstar)+
     1                zmf*zspbdivu(inm)*zspbdivu(inm)

c               --- Covariances of unbalanced variables ---
                 if (ldbal) then
                    do jl=1,nflev
                      do jk=1,jl
          zcqu(jl,jk,jkstar)=zcqu(jl,jk,jkstar)+
     1                       zmf*zqu(jl,inm)*zqu(jk,inm)
          zcdu(jl,jk,jkstar)=zcdu(jl,jk,jkstar)+
     1                       zmf*zdivu(jl,inm)*zdivu(jk,inm)
          zctu(jl,jk,jkstar)=zctu(jl,jk,jkstar)+
     1                       zmf*ztu(jl,inm)*ztu(jk,inm)
                      enddo
                    zctu(nflev+1,jl,jkstar)=
     1                zctu(nflev+1,jl,jkstar)+
     1                zmf*zspu(inm)*ztu(jl,inm)
                    enddo
                  zctu(nflev+1,nflev+1,jkstar)=
     1              zctu(nflev+1,nflev+1,jkstar)+
     1              zmf*zspu(inm)*zspu(inm)
                  endif
              endif
             ENDIF
            enddo
          enddo

        enddo loopstar
      enddo loopcov


c                      3.bis Contribution of each kstar to the total
c                            variance or covariance

c Integrating along jkstar-"elementary disks"
c NB:2*pppi*jkstar/(zink(jkstar)/4.)=8*jkstar*pppi/zink(jkstar)
c (be careful with the calculation of zink(jkstar)) 


c Case jkstar=0: dS=pppi/4.
       zfact=(float(nmsmax)/float(nsmax))*pppi/zink(0)

            zcv(:,:,0)=     zcv(:,:,0)*zfact
            zcq(:,:,0)=     zcq(:,:,0)*zfact
         zcqbpb(:,:,0)=  zcqbpb(:,:,0)*zfact
       zcqbdivu(:,:,0)=zcqbdivu(:,:,0)*zfact
       zcqbtpsu(:,:,0)=zcqbtpsu(:,:,0)*zfact
            zcd(:,:,0)=     zcd(:,:,0)*zfact
            zct(:,:,0)=     zct(:,:,0)*zfact
         zctbpb(:,:,0)=  zctbpb(:,:,0)*zfact
       zctbdivu(:,:,0)=zctbdivu(:,:,0)*zfact
           zcqu(:,:,0)=    zcqu(:,:,0)*zfact
           zcdu(:,:,0)=    zcdu(:,:,0)*zfact
           zctu(:,:,0)=    zctu(:,:,0)*zfact

c Case jkstar between 1 and nsmax-1: dS=2*pppi*jkstar.

       do jkstar=1,nsmax-1

          zfact=(float(nmsmax)/float(nsmax))*
     1           8.*float(jkstar)*pppi/zink(jkstar)

               zcv(:,:,jkstar)=     zcv(:,:,jkstar)*zfact
               zcq(:,:,jkstar)=     zcq(:,:,jkstar)*zfact
            zcqbpb(:,:,jkstar)=  zcqbpb(:,:,jkstar)*zfact
          zcqbdivu(:,:,jkstar)=zcqbdivu(:,:,jkstar)*zfact
          zcqbtpsu(:,:,jkstar)=zcqbtpsu(:,:,jkstar)*zfact
               zcd(:,:,jkstar)=     zcd(:,:,jkstar)*zfact
               zct(:,:,jkstar)=     zct(:,:,jkstar)*zfact
            zctbpb(:,:,jkstar)=  zctbpb(:,:,jkstar)*zfact
          zctbdivu(:,:,jkstar)=zctbdivu(:,:,jkstar)*zfact
              zcqu(:,:,jkstar)=    zcqu(:,:,jkstar)*zfact
              zcdu(:,:,jkstar)=    zcdu(:,:,jkstar)*zfact
              zctu(:,:,jkstar)=    zctu(:,:,jkstar)*zfact

       enddo

c Case jkstar=nsmax: dS=pppi*(nsmax-1./4.).

       zfact=(float(nmsmax)/float(nsmax))*
     1           4.*(float(nsmax)-1./4.)*pppi/zink(nsmax)

            zcv(:,:,nsmax)=     zcv(:,:,nsmax)*zfact
            zcq(:,:,nsmax)=     zcq(:,:,nsmax)*zfact
         zcqbpb(:,:,nsmax)=  zcqbpb(:,:,nsmax)*zfact
       zcqbdivu(:,:,nsmax)=zcqbdivu(:,:,nsmax)*zfact
       zcqbtpsu(:,:,nsmax)=zcqbtpsu(:,:,nsmax)*zfact
            zcd(:,:,nsmax)=     zcd(:,:,nsmax)*zfact
            zct(:,:,nsmax)=     zct(:,:,nsmax)*zfact
         zctbpb(:,:,nsmax)=  zctbpb(:,:,nsmax)*zfact
       zctbdivu(:,:,nsmax)=zctbdivu(:,:,nsmax)*zfact
           zcqu(:,:,nsmax)=    zcqu(:,:,nsmax)*zfact
           zcdu(:,:,nsmax)=    zcdu(:,:,nsmax)*zfact
           zctu(:,:,nsmax)=    zctu(:,:,nsmax)*zfact

c
c                      3.5 Symmetrize covariances      


      do jl=1,nflev-1
        do jk=jl+1,nflev
               zcv(jk,jl,:)=     zcv(jl,jk,:)
               zcq(jk,jl,:)=     zcq(jl,jk,:)
            zcqbpb(jk,jl,:)=  zcqbpb(jl,jk,:)
          zcqbdivu(jk,jl,:)=zcqbdivu(jl,jk,:)
          zcqbtpsu(jk,jl,:)=zcqbtpsu(jl,jk,:)
               zcd(jk,jl,:)=     zcd(jl,jk,:)
               zct(jk,jl,:)=     zct(jl,jk,:)
            zctbpb(jk,jl,:)=  zctbpb(jl,jk,:)
          zctbdivu(jk,jl,:)=zctbdivu(jl,jk,:)
              zcqu(jk,jl,:)=    zcqu(jl,jk,:)
              zcdu(jk,jl,:)=    zcdu(jl,jk,:)
              zctu(jk,jl,:)=    zctu(jl,jk,:)
        enddo
      enddo

      do jl=1,nflev
             zct(nflev+1,jl,:)=     zct(jl,nflev+1,:)
          zctbpb(nflev+1,jl,:)=  zctbpb(jl,nflev+1,:)
        zctbdivu(nflev+1,jl,:)=zctbdivu(jl,nflev+1,:)
            zctu(nflev+1,jl,:)=    zctu(jl,nflev+1,:)
      enddo
c
c           4. Diagnostic of NMC variances and balance performance
c
      print*,'calcov: diagnostics:'
      do jl=1,nflev
        print*,jl
        zvarv(jl)=sum(zcv(jl,jl,0:nsmax))
        zvarq(jl)=sum(zcq(jl,jl,0:nsmax))
        zvard(jl)=sum(zcd(jl,jl,0:nsmax))
        zvart(jl)=sum(zct(jl,jl,0:nsmax))
        zvarqu(jl)=sum(zcqu(jl,jl,0:nsmax))
        zvardu(jl)=sum(zcdu(jl,jl,0:nsmax))
        zvartu(jl)=sum(zctu(jl,jl,0:nsmax))
      enddo
      zvarps=sum(zct(nflev+1,nflev+1,0:nsmax))*1000000.
      zvarpsu=sum(zctu(nflev+1,nflev+1,0:nsmax))*1000000.
      print*,'total std dev : vor,q=',
     1         sqrt(sum(zvarv(:))),sqrt(sum(zvarq(:)))
      print*,'total std dev : div,T,ps=',
     1         sqrt(sum(zvard(:))),sqrt(sum(zvart(:))),sqrt(zvarps)
      print*,'global std dev : qu=',
     1         sqrt(sum(zvarqu(:)))
      print*,'global std dev : divu,Tu,psu=',
     1         sqrt(sum(zvardu(:))),sqrt(sum(zvartu(:))),sqrt(zvarpsu)
      print*,'total unexplained var ratio q=',
     1         sum(zvarqu(:))/(sum(zvarq(:)+tiny(zzz)))
      print*,'total unexplained var ratio div=',
     1         sum(zvardu(:))/(sum(zvard(:)+tiny(zzz)))
      print*,'total unexplained var ratio   T=',
     1         sum(zvartu(:))/(sum(zvart(:)+tiny(zzz)))
      print*,'total unexplained var ratio  ps=',
     1         zvarpsu/(zvarps+tiny(zzz))
      print*,' total variance profiles :'
      print*,'       Vor          Q          Qu  '//
     1       '    Div          Divu  '//
     1       '    T          Tu  '
      do jl=1,nflev
        print*,'(i3.3,7(1x,g10.4))',jl,zvarv(jl),zvarq(jl),
     1         zvarqu(jl),zvard(jl),
     1         zvardu(jl),zvart(jl),zvartu(jl)
      enddo
      print*,' vertical distribution of unexplained var ratio :'
      print*,'   Qu/Q           Divu/Div        Tu/T   '
      do jl=1,nflev
        print*,'(i3.3,3(1x,g11.4))',jl,zvarqu(jl)/(zvarq(jl)+tiny(zzz)),
     1                             zvardu(jl)/(zvard(jl)+tiny(zzz)),
     1                             zvartu(jl)/(zvart(jl)+tiny(zzz))
      enddo


c
c           4.5 Print ratio of explained variance
c               that can be superposed to the corresponding
c               profile of the learning file
c
      print*,' vertical distribution of t explained var ratio :'
      open(27,file='expltlev.y')
      do jl=1,nflev
        write(27,*) jl,1-zvartu(jl)/(zvart(jl)+tiny(zzz))
      enddo
      close(27)

      print*,' vertical distribution of div explained var ratio :'
      open(27,file='expldlev.y')
      do jl=1,nflev
        write(27,*) jl,1-zvardu(jl)/(zvard(jl)+tiny(zzz))
      enddo
      close(27)

      print*,' vertical distribution of q explained var ratio :'
      open(27,file='explqlev.y')
      do jl=1,nflev
        write(27,*) jl,1-zvarqu(jl)/(zvarq(jl)+tiny(zzz))
      enddo
      close(27)

c
c           4.75 Calculate and print ratio of explained variance
c                by different predictors as a function of logarithmic
c                total wave number
c
      do jlog=0,jlogmax
        zk=exp(jlog/10.)
        ik=int(zk)
        if (ik.lt.nsmax) then
          do jj=1,nflev
            ratiologqbpb(jj,jlog)=
     1   (ik+1-zk) * zcqbpb(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz)) +
     1     (zk-ik) * zcqbpb(jj,jj,ik+1)/(zcq(jj,jj,ik+1)+tiny(zzz))
            ratiologqbdivu(jj,jlog)=
     1   (ik+1-zk) * zcqbdivu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz)) +
     1     (zk-ik) * zcqbdivu(jj,jj,ik+1)/(zcq(jj,jj,ik+1)+tiny(zzz))
            ratiologqbtpsu(jj,jlog)=
     1   (ik+1-zk) * zcqbtpsu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz)) +
     1     (zk-ik) * zcqbtpsu(jj,jj,ik+1)/(zcq(jj,jj,ik+1)+tiny(zzz))
          enddo
          do jj=1,nflev+1
            ratiologtbpb(jj,jlog)=
     1   (ik+1-zk) * zctbpb(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz)) +
     1     (zk-ik) * zctbpb(jj,jj,ik+1)/(zct(jj,jj,ik+1)+tiny(zzz))
            ratiologtbdivu(jj,jlog)=
     1   (ik+1-zk) * zctbdivu(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz)) +
     1     (zk-ik) * zctbdivu(jj,jj,ik+1)/(zct(jj,jj,ik+1)+tiny(zzz))
          enddo
        else
          do jj=1,nflev
            ratiologqbpb(jj,jlog)=
     1                   zcqbpb(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz))
            ratiologqbdivu(jj,jlog)=
     1                 zcqbdivu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz))
            ratiologqbtpsu(jj,jlog)=
     1                 zcqbtpsu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz))
          enddo
          do jj=1,nflev+1
            ratiologtbpb(jj,jlog)=
     1                   zctbpb(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz))
            ratiologtbdivu(jj,jlog)=
     1                 zctbdivu(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz))
          enddo
        endif
      enddo

c
      print*,'calcov:   write ratio of q variance explained by Pb'
      open(27,file='explq_pb.xy')
      write(27,*) jlogmax+1,nflev,ppL/4.,1,
     1           ppL/(4.*exp(jlogmax/10.)),nflev
      write(27,*) ' ''log wavenumber n'',''model level'', ',
     1               ' ''Ratio of q var explained by Pb'' '
      do jj=1,nflev
        write(27,*) (ratiologqbpb(jj,jlog)
     1                  ,jlog=0,jlogmax)
      enddo
      close(27)
c
      print*,'calcov:   write ratio of q variance explained by divu'
      open(27,file='explq_divu.xy')
      write(27,*) jlogmax+1,nflev,ppL/4.,1,
     1           ppL/(4.*exp(jlogmax/10.)),nflev
      write(27,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''Ratio of q var explained by divu'' '
      do jj=1,nflev
        write(27,*) (ratiologqbdivu(jj,jlog)
     1                  ,jlog=0,jlogmax)
      enddo
      close(27)
c
      print*,'calcov:   write ratio of q variance explained by tpsu'
      open(27,file='explq_tpsu.xy')
      write(27,*) jlogmax+1,nflev,ppL/4.,1,
     1           ppL/(4.*exp(jlogmax/10.)),nflev
      write(27,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''Ratio of q var explained by Tu'' '
      do jj=1,nflev
        write(27,*) (ratiologqbtpsu(jj,jlog)
     1                  ,jlog=0,jlogmax)
      enddo
      close(27)
c
      print*,'calcov:   write mean spectral pofiles of ratios of',
     1       ' q variance explained by different predictors'
      open(27,file='explq_wave.y')
      write(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
      write(27,*) ' '' '' '
      do jlog=0,jlogmax
        write(27,*) ppL/(4.*exp(jlog/10.)),
     1                   (sum(ratiologqbpb  (:,jlog))+
     1                    sum(ratiologqbdivu(:,jlog))+
     1                    sum(ratiologqbtpsu(:,jlog)))/nflev,
     1                    sum(ratiologqbpb  (:,jlog)) /nflev,
     1                    sum(ratiologqbdivu(:,jlog)) /nflev,
     1                    sum(ratiologqbtpsu(:,jlog)) /nflev
      enddo
      close(27)
c
      print*,'calcov:   write mean vertical pofiles of ratios of',
     1       ' q variance explained by different predictors'
      open(27,file='explq_lev.y')
      write(27,*) ' ''q - Model level'',''Ratios'' '
      write(27,*) ' '' '' '
      do jj=1,nflev
        write(27,*)   jj,(sum(zcqbpb  (jj,jj,:))+
     1                    sum(zcqbdivu(jj,jj,:))+
     1                    sum(zcqbtpsu(jj,jj,:)))/sum(zcq(jj,jj,:)),
     1                    sum(zcqbpb  (jj,jj,:)) /sum(zcq(jj,jj,:)),
     1                    sum(zcqbdivu(jj,jj,:)) /sum(zcq(jj,jj,:)),
     1                    sum(zcqbtpsu(jj,jj,:)) /sum(zcq(jj,jj,:))
      enddo
      close(27)
cc
      print*,'calcov:   write ratio of tps variance explained by Pb'
      open(27,file='expltps_pb.xy')
      write(27,*) jlogmax+1,nflev+1,ppL/4.,1,
     1           ppL/(4.*exp(jlogmax/10.)),nflev+1
      write(27,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''Ratio of T var explained by Pb'' '
      do jj=1,nflev+1
        write(27,*) (ratiologtbpb(jj,jlog)
     1                  ,jlog=0,jlogmax)
      enddo
      close(27)
c
      print*,'calcov:   write ratio of tps variance explained by divu'
      open(27,file='expltps_divu.xy')
      write(27,*) jlogmax+1,nflev+1,ppL/4.,1,
     1           ppL/(4.*exp(jlogmax/10.)),nflev+1
      write(27,*) ' ''wavenumber n'',''model level'', ',
     1               ' ''Ratio of T var explained by divu'' '
      do jj=1,nflev+1
        write(27,*) (ratiologtbdivu(jj,jlog)
     1                  ,jlog=0,jlogmax)
      enddo
      close(27)

c
      print*,'calcov:   write mean spectral pofiles of ratios of',
     1       ' t variance explained by different predictors'
      open(27,file='explt_wave.y')
      write(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
      write(27,*) ' '' '' '
      do jlog=0,jlogmax
        write(27,*) ppL/(4.*exp(jlog/10.)),
     1                   (sum(ratiologtbpb  (1:nflev,jlog))+
     1                    sum(ratiologtbdivu(1:nflev,jlog)))/nflev,
     1                    sum(ratiologtbpb  (1:nflev,jlog)) /nflev,
     1                    sum(ratiologtbdivu(1:nflev,jlog)) /nflev
      enddo
      close(27)
c
      print*,'calcov:   write mean spectral pofiles of ratios of',
     1       ' ps variance explained by different predictors'
      open(27,file='explps_wave.y')
      write(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
      write(27,*) ' '' '' '
      do jlog=0,jlogmax
        write(27,*) ppL/(4.*exp(jlog/10.)),
     1                    ratiologtbpb(nflev+1,jlog),
     1                    ratiologtbdivu(nflev+1,jlog)
      enddo
      close(27)
      print*,'calcov:   write mean vertical pofiles of ratios of',
     1       ' T variance explained by different predictors'
      open(27,file='explt_lev.y')
      write(27,*) ' ''T - Model level'',''Ratios'' '
      write(27,*) ' '' '' '
      do jj=1,nflev
        write(27,*)   jj,(sum(zctbpb  (jj,jj,:))+
     1                    sum(zctbdivu(jj,jj,:)))/sum(zct(jj,jj,:)),
     1                    sum(zctbpb  (jj,jj,:)) /sum(zct(jj,jj,:)),
     1                    sum(zctbdivu(jj,jj,:)) /sum(zct(jj,jj,:))
      enddo
      close(27)

c
c           5. Write out covariance files
c

        call wgsacov(zcv,zcd,zct,zcq,nflev,nsmax,nmsmax,
     1                   outcvt,'nonsep93',
     2                   elon1,elat1,elon2,elat2,elon0,elat0,
     3                   ndgl,ndlon,ndgux,ndlux,ncases)

      if (ldbal) then
        call wgsacov(zcv,zcdu,zctu,zcqu,nflev,nsmax,nmsmax,
     1                   outcvu,'ALADIN98',
     2                   elon1,elat1,elon2,elat2,elon0,elat0,
     3                   ndgl,ndlon,ndgux,ndlux,ncases)

      endif

c
      print*,'calcov: end'
      return
      end


c-------------------------------------------------------------------
c     #########################################################
      subroutine balstat(nflev,nsmax,nmsmax,nesm0,ncpl4m,nspec2,
     1     pvor,pdiv,pt,psp,pq,
     1     pqb,pdivb,ptb,pspb,
     1     pqbpb,pqbdivu,pqbtpsu,ptbpb,ptbdivu,pspbpb,pspbdivu,
     1     fact1,sq,sdiv,stps)
c     #########################################################
c
c         statistical balance,      vor->P   (diagonal matrix for each m
c                      then           P->divb(vertical matrix for each j
c                      then      P,divu->Tb  (vertical matrix for each j
c                      then P,divu,Tpsu->qb  (vertical matrix for each j
c     Input :
c        pvor,pdiv                     vorticity,divergence
c        pq                            humidity
c        fact1(nspec2)                 balance coefficient
c        sdiv(nflev,nflev,0:nsmax)     balance matrices
c        stps(nflev+1,2*nflev,0:nsmax) balance matrices
c        sq(nflev,3*nflev+1,0:nsmax)   balance matrices
c        pqb,pdivb,ptb,pspb            balanced q,div,T,lnps
c        pqbpb,pqbdivu,pqbtpsu         different parts of pqb
c        ptbpb,ptbdivu                 different parts of ptb
c        pspbpb,pspbdivu               different parts of pspb
c
c       Author : J. Derber ECMWF Oct 96
c       F. Bouttier, Oct 96 : cleaned
c       F. Bouttier, May 97 : added ozone
c       L. Berre   , Jan 98 : adapted to bi-Fourier ALADIN, added humidi
c                             and the different balanced parts
c       T. Montmerle, L. Berre, may 2011: some cleaning
c     ----------------------------------------------
      real      pvor(nflev,nspec2),   pdiv(nflev,nspec2)
      real        pq(nflev,nspec2),     pt(nflev,nspec2),   psp(nspec2)
c
      real     pdivb(nflev,nspec2)
      real       pqb(nflev,nspec2),    ptb(nflev,nspec2),  pspb(nspec2)
      real     pqbpb(nflev,nspec2),  ptbpb(nflev,nspec2),pspbpb(nspec2)
      real   pqbdivu(nflev,nspec2),ptbdivu(nflev,nspec2)
      real   pqbtpsu(nflev,nspec2),     pspbdivu(nspec2)
c
      real   zpb(nflev,nspec2),zqu(nflev),zdivu(nflev),ztu(nflev),zspu
      real fact1(nspec2)
      real stps(nflev+1,2*nflev,0:nsmax)
      real   sq(nflev,3*nflev+1,0:nsmax)
      real sdiv(nflev,nflev,0:nsmax)
      integer nesm0(0:nmsmax),ncpl4m(0:nmsmax)
c------------------------------------------------------------
      print*,'====> BALSTAT'
c
c            1. Vort->Pb diagonal balance
c
      mloop : do jm=0,nmsmax
       do jn=0,ncpl4m(jm)-1
         inm=nesm0(jm)+jn
         zpb(:,inm)=fact1(inm)*pvor(:,inm)
       enddo
      enddo mloop

c
c           2. Pb,div->divb  and 
c              Pb,T,divu->Tb,psb  vertical balance
c              Pb,q,divu,Tpsu->qb vertical balance
c

      do jm=0,nmsmax
       do jn=0,ncpl4m(jm)-1
         inm=nesm0(jm)+jn
         in=int(jn/4)
         zkstar=float(nsmax)*sqrt( (float(in)/float(nsmax ))**2 + 
     1                             (float(jm)/float(nmsmax))**2 )
         jkstar=int(zkstar)

         if (( jkstar.lt.nsmax ).and.( jkstar.ne.0 )) then

           pdivb(:,inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         matmul(sdiv(:,:,jkstar  ),zpb(:,inm))+
     1        (zkstar-float(jkstar))*
     1         matmul(sdiv(:,:,jkstar+1),zpb(:,inm))
           zdivu(:)=pdiv(:,inm)-pdivb(:,inm)
c
           ptbpb(:,inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         matmul(stps(1:nflev,1:nflev,jkstar  ),zpb(:,inm))+
     1        (zkstar-float(jkstar))*
     1         matmul(stps(1:nflev,1:nflev,jkstar+1),zpb(:,inm))
           ptbdivu(:,inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         matmul(stps(1:nflev,nflev+1:2*nflev,jkstar  ),zdivu(:))+
     1        (zkstar-float(jkstar))*
     1         matmul(stps(1:nflev,nflev+1:2*nflev,jkstar+1),zdivu(:))

           ptb(:,inm)=ptbpb(:,inm)+ptbdivu(:,inm)
           ztu(:)=pt(:,inm)-ptb(:,inm)
c
           pspbpb(inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         sum(stps(nflev+1,1:nflev,jkstar  )*zpb(:,inm))+
     1        (zkstar-float(jkstar))*
     1         sum(stps(nflev+1,1:nflev,jkstar+1)*zpb(:,inm))
           pspbdivu(inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         sum(stps(nflev+1,nflev+1:2*nflev,jkstar  )*zdivu(:))+
     1        (zkstar-float(jkstar))*
     1         sum(stps(nflev+1,nflev+1:2*nflev,jkstar+1)*zdivu(:))
           pspb(inm)=pspbpb(inm)+pspbdivu(inm)
           zspu=psp(inm)-pspb(inm)
c
           pqbpb(:,inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         matmul(sq(:,1:nflev,jkstar  ),zpb(:,inm))+
     1        (zkstar-float(jkstar))*
     1         matmul(sq(:,1:nflev,jkstar+1),zpb(:,inm))
           pqbdivu(:,inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         matmul(sq(:,nflev+1:2*nflev,jkstar  ),zdivu(:))+
     1        (zkstar-float(jkstar))*
     1         matmul(sq(:,nflev+1:2*nflev,jkstar+1),zdivu(:))
           pqbtpsu(:,inm)=
     1        (float(jkstar)+1.-zkstar)*
     1         matmul(sq(:,2*nflev+1:3*nflev,jkstar  ),ztu(:))+
     1        (zkstar-float(jkstar))*
     1         matmul(sq(:,2*nflev+1:3*nflev,jkstar+1),ztu(:))+
     1        (float(jkstar)+1.-zkstar)*
     1                sq(:,3*nflev+1,jkstar  )*zspu+
     1        (zkstar-float(jkstar))*
     1                sq(:,3*nflev+1,jkstar+1)*zspu
           pqb(:,inm)=pqbpb(:,inm)+pqbdivu(:,inm)+pqbtpsu(:,inm)
           zqu(:)=pq(:,inm)-pqb(:,inm)
c
         else

           pdivb(:,inm)=
     1         matmul(sdiv(:,:,jkstar),zpb(:,inm))
           zdivu(:)=pdiv(:,inm)-pdivb(:,inm)
c
           ptbpb(:,inm)=
     1         matmul(stps(1:nflev,1:nflev,jkstar),zpb(:,inm))
           ptbdivu(:,inm)=
     1         matmul(stps(1:nflev,nflev+1:2*nflev,jkstar),zdivu(:))
           ptb(:,inm)=ptbpb(:,inm)+ptbdivu(:,inm)
           ztu(:)=pt(:,inm)-ptb(:,inm)
c
           pspbpb(inm)=
     1         sum(stps(nflev+1,1:nflev,jkstar)*zpb(:,inm))
           pspbdivu(inm)=
     1         sum(stps(nflev+1,nflev+1:2*nflev,jkstar)*zdivu(:))
           pspb(inm)=pspbpb(inm)+pspbdivu(inm)
           zspu=psp(inm)-pspb(inm)
c
           pqbpb(:,inm)=
     1         matmul(sq(:,        1:  nflev,jkstar),zpb(:,inm))
           pqbdivu(:,inm)=
     1         matmul(sq(:,  nflev+1:2*nflev,jkstar),zdivu(:))
           pqbtpsu(:,inm)=
     1         matmul(sq(:,2*nflev+1:3*nflev,jkstar),ztu(:))+
     1                sq(:,3*nflev+1,jkstar)*zspu
           pqb(:,inm)=pqbpb(:,inm)+pqbdivu(:,inm)+pqbtpsu(:,inm)
           zqu(:)=pq(:,inm)-pqb(:,inm)

         endif
        enddo
      enddo

      print*,'balstat: end'
      return

      end
c-----------------------------------------------------------------------
c     ##################################################
      subroutine suspec(nflev,nsmax,nspec2
     1                  ,pspvor,pspdiv,pspt,pspq,pspsp
     $                  ,pspub,pspvb,kcase)
c     ##################################################
c
c     Purpose : Initialize the spectral fields of forecast differences
c               from a GRIB file.
c                                      F. Bouttier  ECMWF Oct 1996
!       modified 98-04-08 C. Fischer  : add Aladin mean wind
c     11-05-03 T. Montmerle and L. Berre: some cleaning
c     -------------------------------------------------------------
      parameter(jpverb=1,jbpw=4)
      real pspvor(nflev,nspec2),pspdiv(nflev,nspec2),pspt(nflev,nspec2)
      real pspq  (nflev,nspec2),pspsp (nspec2)
      real pspub(nflev),pspvb(nflev)
      real zzspub(nflev,nspec2),zzspvb(nflev,nspec2)
      integer kcase
      character*10 clfile
      integer ilun,iret
      integer isec0(2),isec1(512),isec2(1024),isec3(2),isec4(512)
      real    zsec2(512),zsec3(2)
      integer, allocatable :: igrib(:)
      real,    allocatable :: zsec4(:),zspx(:)
c------------------------------------------------------------------
      if(jpverb>1) print*,'====> SUSPEC: reading of the spectral fields'
c
c         0. allocate big arrays
c
      allocate (igrib(nspec2))
      allocate (zsec4(nspec2))
      allocate (zspx(nspec2))
c
c         1. Open file according to day index
c
      if(kcase>999) call abor1(' Error - number of cases too large')
      write(clfile,fmt='(''ensdiff'',i3.3)') kcase
      if (jpverb>1) print*,' suspec - opening file ',clfile
      call pbopen(ilun,clfile,'r',iret)
      if(iret/=0) print*,' ERROR - pbopen failed, retcode=',iret
      if(iret/=0) call abor1(' ERROR - pbopen failed')
c
c         2. Read and decode fields as they come
c
      loopfield : do jfld=1,10000
        call pbgrib(ilun,igrib,nspec2*jbpw,ilons,iret)
        if (iret==-1) exit loopfield
        if (iret==-2) call abor1('Error pbgrib:cant handle this file')
        if (iret==-3) call abor1('Error pbgrib:work array too small')
        call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1         zsec4,nspec2,igrib,ilons,iword,'D',iret)
        if (iret>0) call abor1('Error in gribex decoding')
        iparam=isec1(6)
        ilevty=isec1(7)
        ilevel=isec1(8)
        ireprm=isec2(6)
        itrunc=isec2(2)
        if(jpverb>1)
     1    print*,' read date=',isec1(10)*10000+isec1(11)*100+isec1(12),
     2       ' par=',isec1(6),' lev=',isec1(8),' res=',isec2(2)
        if(itrunc/=nsmax) call abor1('ERROR - File resolution mismatch')
        if(ilevel>nflev) call abor1('ERROR - File level out of range')
c
c           2. load arrays, IFS-style
c
        zspx(:)=zsec4(:)
        if(iparam==138) pspvor(ilevel,:)=zspx(:)
        if(iparam==155) pspdiv(ilevel,:)=zspx(:)
        if(iparam==130)   pspt  (ilevel,:)=zspx(:)
        if(iparam==133)   pspq  (ilevel,:)=zspx(:)
        if(iparam==152)  pspsp (:)=zspx(:)
        if(iparam==131)  zzspub(ilevel,:)=zspx(:)
        if(iparam==132)  zzspvb(ilevel,:)=zspx(:)
      enddo loopfield
c
      call pbclose(ilun,iret)
!
!      store only one scalar value per level for the mean wind
!
      do jlev = 1,nflev
        pspub(jlev)=zzspub(jlev,1)
        pspvb(jlev)=zzspvb(jlev,1)
      enddo
!
      if (jpverb>1) print*,' return from suspec'

!     Deallocate big arrays

      deallocate (igrib)
      deallocate (zsec4)
      deallocate (zspx)
      return
      end
c----------------------------------------------------------------------
c     ################################################################
      subroutine wgsabal(fact1,sq,stps,sdiv,nflev,nsmax,nmsmax,nspec2,
     &                   cdfic,elon1,elat1,elon2,elat2,elon0,elat0,
     &                   ndgl,ndlon,ndgux,ndlux,jpdays)
c     ################################################################
c
c         Write a GSA file with the balance linear regression coeffs
c       for stabal96 Jb formulation :
c              fact1 = vor->vor horizontal diagonal
c              sdiv = n-set of      divu->divb      vertical operators.
c              stps = n-set of        Pb->(T,lnps)b vertical operators,
c                 and n-set of      divu->(T,lnps)b vertical operators.
c              sq   = n-set of        Pb->qb        vertical operators,
c                     n-set of      divu->qb        vertical operators,
c                 and n-set of (T,lnps)u->qb        vertical operators.
c
c                                    F. Bouttier ECMWF Oct 96
c                                    L. Berre    ECMWF Mar 98: add humid
c              

c      character*40 cdfic
      real elon1,elat1,elon2,elat2,elon0,elat0
      integer nmsmax,nsmax,ndgl,ndlon,ndgux,ndlux,nflev,jpdays 

      parameter(jplun=67)
      real fact1(nspec2)
      real   sq(nflev  ,3*nflev+1,0:nsmax)
      real stps(nflev+1,2*nflev  ,0:nsmax),sdiv(nflev,nflev,0:nsmax)
      character(len=*) :: cdfic
      character clid*10,clcom*70
      real zpres(nflev+1)
c     ----------------------------------------------------------------
      print*,'====> WGSABAL'

      do jj=1,nflev+1
        zpres(jj)=float(jj)
      enddo
c
c
c      Write GSA file header
c
      print*,'wgsabal: Writing out balance operators on GSA file ',cdfic
      open(jplun,file=cdfic,form='unformatted')

      clid='ALADIN98'
      print*,' ID=',clid
      write(jplun) clid

      clcom=' Balanced statistcs for a LAM, after L. Berre 1998'
      print*,'Comment=',clcom
      write(jplun) clcom

c        WMO centre, YYMMDD date, HHMMSS time, INBSET
c        centre=98->ECMWF
c        centre=85->Meteo-France
      write(jplun) 85,20050201,120000,8
c
c       Write GSA set 1 : model geometry
c
      print*,'wgsabal: writing a set of model geometry'
c        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
c                        0->model geometry
      write(jplun) 1,jpdays,0,1,0
c       IDIM1/2              IPAR1/2         ICOR1/2
c       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with 
c                                            ordering, coord lists are e
      write(jplun) 1,13,50,0,0,0
      write(jplun)
      write(jplun)
c       GSA matrix : 1D matrix with the model geometry
      write(jplun) elon1,elat1,elon2,elat2,elon0,elat0,
     1             ndgl,ndlon,ndgux,ndlux,nsmax,nmsmax,nflev,3141592
c
c       Write GSA set 2 : fact1
c
      print*,' writing a set of (1) Pb/vor spectral diagonal ',
     1       'at T',nsmax,' (nspec2=',nspec2,')'
c        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
c        4->horiz balance         4->subdiags    1->diag offset
      write(jplun) 2,jpdays,4,4,1
c       IDIM1/2              IPAR1/2         ICOR1/2
c       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with 
c                                            ordering, coord lists are e
      write(jplun) 1,nspec2,15,4,0,3
      write(jplun)
      write(jplun)
c       GSA matrix : fact1=over the diagonal
      write(jplun) float(1)
      write(jplun) (fact1(jj),jj=1,nspec2),3141592
c
c      Write GSA set 3 : sdiv
c
      print*,' writing a set of vert divb/Pb balance blocks at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c       nflev/nflev->vert operators  11/15->divb/Pb  2/2->press levels
      write(jplun) nflev,nflev,11,15,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) float(jn)
        write(jplun) ((sdiv(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
      enddo
c
c      Write GSA set 4 : stps, Tpsb<-Pb part
c
      print*,' writing a set of vert Tpsb/Pb balance blocks at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c      nflev+1/nflev->vert operators  13/15->TPsb/Pb   1/1->press levels
      write(jplun) nflev+1,nflev,13,15,1,1
      write(jplun) (zpres(jj),jj=1,nflev+1)
      write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) float(jn)
        write(jplun) ((stps(jj,jk,jn),jk=1,nflev),jj=1,nflev+1),
     1                3141592
      enddo
c
c      Write GSA set 5 : stps, Tpsb<-divu part
c
      print*,' writing a set of vert Tpsb/divu bal blocks at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,            ILENDEF
c                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c      nflev+1/nflev->vert operators  13/12->TPsb/divu 1/1->press levels
      write(jplun) nflev+1,nflev,13,12,1,1
      write(jplun) (zpres(jj),jj=1,nflev+1)
      write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) float(jn)
        write(jplun) ((stps(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev+1),
     1                3141592
      enddo


c
c      Write GSA set 6 : sq, qb<-Pb part
c
      print*,' writing a set of vert qb/Pb balance blocks at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c      nflev/nflev->vert operators  16/15->qb/Pb   1/1->press levels
      write(jplun) nflev,nflev,16,15,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) float(jn)
        write(jplun) ((sq(jj,jk,jn),jk=1,nflev),jj=1,nflev),
     1                3141592
      enddo

c
c      Write GSA set 7 : sq, qb<-divu part
c
      print*,' writing a set of vert qb/divu balance blocks at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c      nflev/nflev->vert operators  16/12->qb/divu   1/1->press levels
      write(jplun) nflev,nflev,16,12,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) float(jn)
        write(jplun) ((sq(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev),
     1                3141592
      enddo

c
c      Write GSA set 8 : sq, qb<-Tpsu part
c
      print*,' writing a set of vert qb/Tpsu balance blocks at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c      nflev/nflev+1->vert operators  16/14->qb/Tpsu   1/1->press levels
      write(jplun) nflev,nflev+1,16,14,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev+1)
c       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) float(jn)
        write(jplun) ((sq(jj,2*nflev+jk,jn),jk=1,nflev+1),jj=1,nflev),
     1                3141592
      enddo


      close(jplun)
      print*,'wgsabal: GSA file written ok.'
      return
      end
C------------------------------------------------------------------
c     #######################################################
      subroutine wgsacov(pcv,pcd,pct,pcq,nflev,nsmax,nmsmax,
     1                   cdfic,cdtyp,
     2                   elon1,elat1,elon2,elat2,elon0,elat0,
     3                   ndgl,ndlon,ndgux,ndlux,jpdays)
c     #######################################################
c
c          Write sets of vertical covariances in STABAL96 or NONSEP93
c          style (depending on cdtyp argument)
c
    
       real    elon1,elat1,elon2,elat2,elon0,elat0
       integer nmsmax,nsmax,ndgl,ndlon,ndgux,ndlux,nflev,jpdays 

       parameter(jplun=67)
       character(len=*) :: cdfic,cdtyp
       real pcv(nflev,nflev,0:nsmax),pcd(nflev,nflev,0:nsmax)
       real pcq(nflev,nflev,0:nsmax)
       real pct(nflev+1,nflev+1,0:nsmax)
       character clid*10,clcom*70
       real zpres(nflev+1)

      do jj=1,nflev+1
        zpres(jj)=float(jj)
      enddo
c
c     ---------------------------------------------------------
      print*,'====> WGSACOV'
c
c           1. Write GSA file for Jb, ALADIN98 version
c
      if (cdtyp=='ALADIN98') then
c
c                Write GSA file header
c
        print*,'wgsacov: Writing out ALADIN98 vertical covariances ',
     1         'on GSA file ',cdfic
        open(jplun,file=cdfic,form='unformatted')

        clid='ALADIN98'
        print*,' ID=',clid
        write(jplun) clid

        clcom=' Balanced statistcs for a LAM, after L. Berre 1998'
        print*,' Comment=',clcom
        write(jplun) clcom

c        WMO centre, YYMMDD date, HHMMSS time, INBSET
c        centre=98->ECMWF
c        centre=85->Meteo-France
        write(jplun) 85,20050201,120000,5
c
c       Write GSA set 1 : model geometry
c
      print*,'wgsacov:  writing a set of model geometry'
c        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
c                        0->model geometry
      write(jplun) 1,jpdays,0,1,0
c       IDIM1/2              IPAR1/2         ICOR1/2
c       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with 
c                                            ordering, coord lists are e
      write(jplun) 1,13,50,0,0,0
      write(jplun)
      write(jplun)
c       GSA matrix : 1D matrix with the model geometry
      write(jplun) elon1,elat1,elon2,elat2,elon0,elat0,
     1             ndgl,ndlon,ndgux,ndlux,nsmax,nmsmax,nflev,3141592
c
c                 Write GSA set 2 : cov vor
c
        print*,' writing a set of vert vor/vor covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c       nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
        write(jplun) nflev,nflev,4,4,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
          write(jplun) ((pcv(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
c
c                 Write GSA set 3 : cov divu
c
        print*,' writing a set of vert divu/divu covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2           ICOR1/2
c       nflev/nflev->vert matrices   12/12->divu/divu  1/1->press levels
        write(jplun) nflev,nflev,12,12,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
          write(jplun) ((pcd(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
c
c                 Write GSA set 4 : cov Tpsu
c
        print*,' writing a set of vert Tpsu/Tpsu covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2           ICOR1/2
c      nflev+1/nflev+1->vert matrices   14/14->Tpsu/Tpsu  1/1->press lev
        write(jplun) nflev+1,nflev+1,14,14,1,1
        write(jplun) (zpres(jj),jj=1,nflev+1)
        write(jplun) (zpres(jj),jj=1,nflev+1)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
        write(jplun) ((pct(jj,jk,jn),jk=1,nflev+1),jj=1,nflev+1),3141592
        enddo
c
c                  Write GSA set 5 : cov qu
c
        print*,' writing a set of vert qu/qu covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2           ICOR1/2
c       nflev/nflev->vert matrices   17/17->qu,qu          1/1->press le
        write(jplun) nflev,nflev,17,17,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
          write(jplun) ((pcq(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
c
        print*,'wgsacov: GSA file written ok.'
        close(jplun)
c
c     ---------------------------------------------------------
c
c              2. Write GSA file for Jb, NONSEP93 version
c
c          Note : only the first 2 sets are used by Jb.
c           the other one (NONSEP93) is left for diagnostic purposes, e.g.
c           to evaluate the unexplained variance in the multivariate formulation
c           or to evaluate auto-covariances of full variables. 
c
      elseif (cdtyp=='nonsep93') then
c
c                Write GSA file header
c
        print*,'wgsacov: Writing out nonsep93 vertical covariances ',
     1         'on GSA file ',cdfic
        open(jplun,file=cdfic,form='unformatted')
        clid='NONSEP93'
        print*,' ID=',clid
        write(jplun) clid
        clcom='nonsep93 covariances redone by F.Bouttier, exp571'
        print*,' Comment=',clcom
        write(jplun) clcom
c        WMO centre, YYMMDD date, HHMMSS time, INBSET
c        centre=98->ECMWF
        write(jplun) 98,20050201,120000,4
c
c                 Write GSA set 1 : cov Tps
c
        print*,' writing a set of vert Tps/Tps total covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2           ICOR1/2
c      nflev+/nflev+->vert matrices   2/2->Tps/Tps      1/1->press level
        write(jplun) nflev+1,nflev+1,2,2,1,1
        write(jplun) (zpres(jj),jj=1,nflev+1)
        write(jplun) (zpres(jj),jj=1,nflev+1)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
        write(jplun) ((pct(jj,jk,jn),jk=1,nflev+1),jj=1,nflev+1),3141592
        enddo
c
c                  Write GSA set 2 : cov q
c
        print*,' writing a set of vert q/q covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2           ICOR1/2
c       nflev/nflev->vert matrices   3/3->q,q          1/1->press levels
        write(jplun) nflev,nflev,3,3,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
          write(jplun) ((pcq(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
c
c                 Write GSA set 3 : cov vor
c
        print*,' writing a set of vert vor/vor covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2         ICOR1/2
c       nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
        write(jplun) nflev,nflev,4,4,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
          write(jplun) ((pcv(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
c
c                 Write GSA set 4 : cov div
c
        print*,' writing a set of vert divu/divu covs at T',nsmax
c        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
c                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
c       IDIM1/2                      IPAR1/2           ICOR1/2
c       nflev/nflev->vert matrices   5/5->div/div  1/1->press levels
        write(jplun) nflev,nflev,5,5,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
c       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) float(jn)
          write(jplun) ((pcd(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
c
        print*,'wgsacov: GSA file written ok.'
        close(jplun)
c
      else
        call abor1('Error in wgsacov - unknown file configuration')
      endif
      return
      end
c------------------------------------------------------------------
