      MODULE biasfields
!
      USE PARKIND1  ,ONLY : JPRB
!
      IMPLICIT NONE
      SAVE

      REAL(KIND=JPRB),ALLOCATABLE :: zbvor(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: zbdiv(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: zbt(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: zbq(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: zbsp(:)
      REAL(KIND=JPRB),ALLOCATABLE :: zbub(:)
      REAL(KIND=JPRB),ALLOCATABLE :: zbvb(:)

      ENDMODULE biasfields

!---------------------------------------------------------
!     ##############
      PROGRAM FESTAT
!     ##############
!
!       Modifications :
!       ---------------
!     06-10-17 S. Stefanescu: nam_stat added
!     11-05-03 T. Montmerle and L. Berre: some cleaning
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
       LOGICAL :: lstabal,lanafbal
       CHARACTER(LEN=40) :: outbal,outcvt,outcvu
       REAL(KIND=JPRB) :: elon1,elat1,elon2,elat2
       REAL(KIND=JPRB) :: elon0,elat0,edelx
       INTEGER(KIND=JPIM) :: nmsmax,nsmax
       INTEGER(KIND=JPIM) :: ndgl,ndlon,ndgux,ndlux,nflev,ncases
!---------------------------------------------------------

!* Reading of the namelist
!*------------------------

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
!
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
!
      call NMCSTAT(nflev,nsmax,nmsmax,ncases,lstabal,                   &
     &             lanafbal,outbal,outcvt,outcvu,                       &
     &             elon1,elat1,elon2,elat2,elon0,elat0,                 &
     &             ndgl,ndlon,ndgux,ndlux,edelx)
!
      print*,'** FESTAT ENDS PROPERLY **'
      stop
      ENDPROGRAM FESTAT
!
!------------------------------------------------------------------------

!     #######################################################
      subroutine NMCSTAT(nflev,nsmax,nmsmax,ncases,lstabal,             &
     &                   lanafbal,outbal,outcvt,outcvu,                 &
     &                   elon1,elat1,elon2,elat2,elon0,elat0,           &
     &                   ndgl,ndlon,ndgux,ndlux,edelx)
!     #######################################################


!
!      Compute Jb covariances using NMC forecast differences
!      Non-sequential version
!
!       Modifications :
!       ---------------
!     93-12-06 E. Andersson : write original for NONSEP93 Jb   at ECMWF
!     96-10-14 J. Derber    : statistical balance for STABAL96 Jb
!     96-10-18 F. Bouttier  : f90 rewrite and big cleaning
!     97-04-25 F. Bouttier  : remove bin-files, support ozone
!     97-05-02 F. Bouttier  : def ozone balance
!     98-03-03 L. Berre     : adaptation to ALADIN and q balance
!     98-04-10 C. Fischer   : add Aladin mean wind
!     11-05-03 T. Montmerle and L. Berre: some cleaning, storage of biaises in module
!
!       Externals :
!       -----------
!     pbopen,pbgrib,gribex,pbclose : EMOS library (GRIB code I/O)
!     sposv : LAPACK library (symposdef Cholesky linear system solver)
!
!     ------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      use biasfields
!
      IMPLICIT NONE
!
      REAL(KIND=JPRB),PARAMETER :: ppdjkstar=1.5_JPRB
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NCASES
      INTEGER(KIND=JPIM) :: NDGL
      INTEGER(KIND=JPIM) :: NDLON
      INTEGER(KIND=JPIM) :: NDGUX
      INTEGER(KIND=JPIM) :: NDLUX
      REAL(KIND=JPRB) :: ELON0
      REAL(KIND=JPRB) :: ELAT0
      REAL(KIND=JPRB) :: ELON1
      REAL(KIND=JPRB) :: ELAT1
      REAL(KIND=JPRB) :: ELON2
      REAL(KIND=JPRB) :: ELAT2
      REAL(KIND=JPRB) :: EDELX
      INTEGER(KIND=JPIM) :: IT1,IT2,JCASE,JM,NSPEC2

      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev,0:nsmax)
      REAL(KIND=JPRB) :: stpsuv(nflev+1,4*nflev,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: sq(nflev,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB),ALLOCATABLE :: fact1(:)
!     fields
      REAL(KIND=JPRB),ALLOCATABLE :: spvor(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: spq(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: spdiv(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: spt(:,:)
      REAL(KIND=JPRB),ALLOCATABLE :: spsp(:)
      REAL(KIND=JPRB),ALLOCATABLE :: spub(:)
      REAL(KIND=JPRB),ALLOCATABLE :: spvb(:)
      INTEGER(KIND=JPIM) :: kntmp(0:nmsmax),kmtmp(0:nsmax)
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax),ncpl4m(0:nmsmax)
      LOGICAL :: lstabal
      LOGICAL :: luvbal
      LOGICAL :: lanafbal
      CHARACTER(LEN=40) :: outbal
      CHARACTER(LEN=40) :: outcvt
      CHARACTER(LEN=40) :: outcvu
      REAL(KIND=JPRB) :: zwt,ppL
      INTEGER(KIND=JPIM) :: jlogmax

!     ------------------------------------------------------------------
      print*,'====> Program NMCSTAT started for ncases:',ncases
      if (.not.lstabal) print*,'  Warning : computing only total covs'
      luvbal=.false.
      if (luvbal) then
        if (.not.lstabal) call abor1('LUVBAL requires LSTABAL.')
      endif
!
! The subroutine ellips is taken from the library XRD04,
! and is located in fa/ellips.F
      call ellips(nsmax,nmsmax,kntmp,kmtmp)
! The following commands were ~copied from ald/setup/suelap.F
! ncpl4m indicates the number of (jn,jm) couples linked with each jm
      do jm=0,nmsmax
        ncpl4m(jm)=4*(kntmp(jm)+1)
      enddo
! nesm0 indicates the position of the first (jn,jm) couple linked
! with jm, on the vector of length nspec2
      nesm0(0)=1
      do jm=1,nmsmax
        nesm0(jm)=nesm0(jm-1)+ncpl4m(jm-1)
      enddo
!
! nspec2 corresponds to the position of the last
! of the four elements linked with the last (jn,jm) couple = (0,nmsmax).
! (NB: ncpl4m(nmsmax)=4 because (0,nmsmax) is the only couple linked
! with jm=nmsmax ).
      nspec2=nesm0(nmsmax)+ncpl4m(nmsmax)-1
      print*,'nspec2=',nspec2,', nesm0(nmsmax)=',nesm0(nmsmax),         &
     &  ', ncpl4m(nmsmax)=',ncpl4m(nmsmax)

! Bias correction
!------------------
      allocate(spvor(nflev,nspec2))
      allocate(spdiv(nflev,nspec2))
      allocate(spt(nflev,nspec2))
      allocate(spsp(nspec2))
      allocate(spq(nflev,nspec2))
      allocate(spub(nflev))
      allocate(spvb(nflev))

! Allocation of bias fields
      allocate(zbvor(nflev,nspec2))
      allocate(zbdiv(nflev,nspec2))
      allocate(zbt(nflev,nspec2))
      allocate(zbsp(nspec2))
      allocate(zbq(nflev,nspec2))
      allocate(zbub(nflev))
      allocate(zbvb(nflev))
!
!  Compute biases of vor,div,T,sp,q
!
      print*,'NMCSTAT: computing biases **'
      zbvor(:,:)=0.0_JPRB
      zbt(:,:)=0.0_JPRB
      zbdiv(:,:)=0.0_JPRB
      zbsp(:)=0.0_JPRB
      zbq(:,:)=0.0_JPRB
      zbub(:)=0.0_JPRB
      zbvb(:)=0.0_JPRB
      zwt=REAL(ncases,KIND=JPRB)
      loopbias : do jcase=1,ncases
        print*,'NMCSTAT: reading data for bias, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,        &
     &         spub,spvb,jcase)

        zbvor(:,:)=zbvor(:,:)+spvor(:,:)/zwt
        zbt(:,:)  =  zbt(:,:)+  spt(:,:)/zwt
        zbdiv(:,:)=zbdiv(:,:)+spdiv(:,:)/zwt
        zbq(:,:)  =  zbq(:,:)+  spq(:,:)/zwt
        zbsp(:)   =   zbsp(:)+   spsp(:)/zwt
        zbub(:)   =   zbub(:)+   spub(:)/zwt
        zbvb(:)   =   zbvb(:)+   spvb(:)/zwt

      enddo loopbias

!
! calculation of the meridional length of the domain,
! for diagnostic purposes
      ppL=ndgl*edelx/1000.0_JPRB
!
! calculation of a maximum logarithm of wave number,
! for diagnostic purposes
      jlogmax=int(10.0_JPRB*log(REAL(nsmax,KIND=JPRB)))
!
      allocate(fact1(nspec2))
      fact1(:) = 0.0_JPRB
      stps(:,:,:) = 0.0_JPRB
      stpsuv(:,:,:) = 0.0_JPRB
      sdiv(:,:,:) = 0.0_JPRB
      sq(:,:,:) = 0.0_JPRB

      if (lstabal) then
        print*,'NMCSTAT: Computing linear regression vor->P'
        print*,'NMCSTAT: lstabal = ',lstabal
        print*,'NMCSTAT: lanafbal = ',lanafbal
        print*,'NMCSTAT: luvbal = ',luvbal

        if(lanafbal) then
         print*,'NMCSTAT: Using analytic f-plane hztal balance for Vor'
          call analvorp(nsmax,nmsmax,nspec2,nesm0,ncpl4m,               &
     &               edelx,fact1,elat1,elat2)
        else
          call abor1(' lanafbal must be set equal to true')
        endif
!
        print*,'NMCSTAT: Computing linear regression P->div'
        call regpdiv(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,            &
     &                 ncases,ppdjkstar,sdiv,fact1)
        print*,'           regpdiv CPU time=',it2-it1
!
        print*,'NMCSTAT: Computing linear regression P,div->T,ps'
        call regpdt(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,ncases,      &
     &    ppdjkstar,stps,sdiv,fact1)
        print*,'           regtps CPU time=',it2-it1
!
        if (luvbal) then
          print*,'NMCSTAT:Computing linear regression P,div,Ub,Vb->T,ps'
          call regpdtuv(nflev,nsmax,nmsmax,nspec2,                      &
     &      nesm0,ncpl4m,ncases,ppdjkstar,stpsuv,sdiv,fact1)
          print*,'           regtpsuv CPU time=',it2-it1
        endif
!
        print*,'NMCSTAT: Computing linear regression P,div,T,ps->q'
        call regpdtq(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,            &
     &                 ncases,ppdjkstar,sq,stps,sdiv,fact1)
        print*,'           regq CPU time=',it2-it1
!

        print*,'NMCSTAT: write the balance linear regression coeffs'
        call wgsabal(fact1,sq,stps,sdiv,nflev,nsmax,nmsmax,nspec2,      &
     &               outbal, elon1,elat1,elon2,elat2,elon0,elat0,       &
     &               ndgl,ndlon,ndgux,ndlux,ncases)

      endif

!
      print*,'NMCSTAT: Computing vertical error covariances'

      call calcov(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,               &
     &            ncases,ppdjkstar,stps,sq,sdiv,                        &
     &            fact1,lstabal,                                        &
     &            elon1,elat1,elon2,elat2,elon0,elat0,                  &
     &            ndgl,ndlon,ndgux,ndlux,outcvt,outcvu,ppL,             &
     &            jlogmax)

!
      print*,'NMCSTAT: Program NMCSTAT terminating ok.'
      return
      ENDSUBROUTINE NMCSTAT
!
!----------------------------------------------------------------------
!     #######################################################
      subroutine analvorp(nsmax,nmsmax,nspec2,nesm0,ncpl4m,             &
     &               ppdeltax,fact1,elat1,elat2)
!     #######################################################
!
!
!       Calculate analytic horizontal balance coefficients(fact1,fact2)
!       corresponding to linear balance :
!
!       Author : L. Berre MF May 2007 (based on regvorp and fediabal)
!
!     Output :
!      fact1 - horizontal balance coeffient (f1)
!     ------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NSPEC2
      REAL(KIND=JPRB) :: PPDELTAX
      REAL(KIND=JPRB) :: fact1(nspec2)
      REAL(KIND=JPRB) :: elat1
      REAL(KIND=JPRB) :: elat2
      REAL(KIND=JPRB) :: ppmeanlat
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
      INTEGER(KIND=JPIM) :: IN,INM,JM,JN
      REAL(KIND=JPRB) :: PPLY,PPPI,ROMEGA,ZCC,ZFACT1N,ZKSTAR
!     ------------------------------------------------------------------
      print*,'====> ANALVORP'
!
      fact1(:)=0.0_JPRB
      pppi=2*asin(1.0_JPRB)
      romega=0.7292115E-04_JPRB
      ppmeanlat=(elat1+elat2)/2.0_JPRB
      zcc=-2.0_JPRB*romega*sin(ppmeanlat*pppi/180.0_JPRB)
!
      pply=(2*nsmax+2)*ppdeltax*1000.0_JPRB
      zfact1n=zcc*(( pply/(2.0_JPRB*pppi) )**2)
!
      mloop : do jm=0,nmsmax
        do jn=0,ncpl4m(jm)-1
          in=int(jn/4)
          inm=nesm0(jm)+jn
          zkstar=nsmax * sqrt( (REAL(in,KIND=JPRB)/nsmax )**2 +         &
     &                         (REAL(jm,KIND=JPRB)/nmsmax)**2 )
          if ( (jm.eq.0).and.(in.eq.0) ) then
            fact1(inm)=0.
          else
            fact1(inm)=zfact1n/(zkstar**2)
          endif
        enddo
      enddo mloop
!
      print*,'analvorp: end'
      return
      ENDSUBROUTINE ANALVORP
!
!----------------------------------------------------------------------
!     ##########################################################
      subroutine regpdiv(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,        &
     &                     ncases,ppdjkstar,pmat,fact1)
!     ##########################################################
!
!      Estimate empirical vertical balance matrix pmat
!      by a linear regression between balanced mass Pb and div
!        Convert  Pb = [A].vor
!        Calibrate reglin div = [B].Pb
!              with [B]=[cov(Pb,Pb)]^-1 . [cov(div,Pb)]
!              and [B] restricted to be a vertical nflev x nflev matrix
!              each jkstar : div(n,m) = [B(jkstar)].Pb(n,m)
!
!      Author : J. Derber ECMWF Oct 96
!       Oct 96 F. Bouttier : cleaning
!       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
!       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!
!    Input :
!      fact1  - horizontal balance coeffient (Beta 1)
!    Output :
!      pmat   - vertical coefficient matrix for creating balanced Div
!     ------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      use biasfields, only: zbvor, zbdiv
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NSPEC2
      INTEGER(KIND=JPIM) :: NCASES
      REAL(KIND=JPRB) :: PPDJKSTAR
!            fields
      REAL(KIND=JPRB) :: spvor(nflev,nspec2)
      REAL(KIND=JPRB) :: spt  (nflev,nspec2)
      REAL(KIND=JPRB) :: spdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: spq  (nflev,nspec2)
      REAL(KIND=JPRB) :: spsp(nspec2)
      REAL(KIND=JPRB) :: spub(nflev)
      REAL(KIND=JPRB) :: spvb(nflev)
!            statistics
      REAL(KIND=JPRB) :: fact1(nspec2)
      REAL(KIND=JPRB) :: spp(nflev,nspec2)
      REAL(KIND=JPRB) :: covpp(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: rhs(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: rhs_int(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: pmat(nflev,nflev,0:nsmax)
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
! new variables used for the bi-Fourier isotropy
! Total wave number
      REAL(KIND=JPRB) :: zkstar
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4
      REAL(KIND=JPRB) :: zink(0:nsmax)
! Pi parameter
      REAL(KIND=JPRB) :: pppi
      INTEGER(KIND=JPIM) :: ILEV,IN,INM
      INTEGER(KIND=JPIM) :: JCASE,JJ,JK,JL,JLEV,JM,JN,JKSTAR
      INTEGER(KIND=JPIM) :: INFO
      REAL(KIND=JPRB) :: ZMF,ZS
!     --------------------------------------------------------------
      print*,'====> REGPDIV'

! Initialising the pi value
      pppi=2*asin(1.0_JPRB)

       pmat(:,:,:)=0.0_JPRB
        rhs(:,:,:)=0.0_JPRB
      covpp(:,:,:)=0.0_JPRB

      loopcase : do jcase=1,ncases
!
!            1.0 Read unbiased increments of vor,div
!
        print*,'regpdiv: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,        &
     &              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
!
!          1.5 Compute (Pb,Pb) and (Pb,div) covariances
!
!       Generate balanced mass (only) from vorticity
!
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

              zkstar=REAL(nsmax,KIND=JPRB)*                             &
     &               sqrt((REAL(in,KIND=JPRB)/                          &
     &                     REAL(nsmax,KIND=JPRB))**2 +                  &
     &                    (REAL(jm,KIND=JPRB)/                          &
     &                     REAL(nmsmax,KIND=JPRB))**2 )

              if ( ( zkstar.ge.(REAL(jkstar,KIND=JPRB)-ppdjkstar)).and. &
     &             ( zkstar.le.(REAL(jkstar,KIND=JPRB)+ppdjkstar))) then

                zink(jkstar)=zink(jkstar)+                              &
     &              REAL(2**(min(1,in)),KIND=JPRB) *                    &
     &              REAL(2**(min(1,jm)),KIND=JPRB)

                zmf=REAL(2**(min(1,in)),KIND=JPRB) *                    &
     &              REAL(2**(min(1,jm)),KIND=JPRB)                      &
     &                / REAL(ncases,KIND=JPRB)

                inm=nesm0(jm)+jn

!               --- Summing the jkstar-covariances  ---

                  do jlev=1,nflev
                    do ilev=1,nflev

                  covpp(ilev,jlev,jkstar)=covpp(ilev,jlev,jkstar)       &
     &              +zmf*spp(ilev,inm)*spp(jlev,inm)

                  rhs(ilev,jlev,jkstar)=rhs(ilev,jlev,jkstar)           &
     &              +zmf*spp(ilev,inm)*spdiv(jlev,inm)
                    enddo
                  enddo

              endif
            enddo
          enddo
        enddo kstarloop

      enddo loopcase

! normalization of spectral covariances by zink ;
! this is important only when one is interested
! by the physical order of magnitude of the covariances ;
! note that this normalization factor disappears
! in the balance operator itself.
      do jkstar=0,nsmax
        covpp(:,:,jkstar)=covpp(:,:,jkstar)/zink(jkstar)
          rhs(:,:,jkstar)=  rhs(:,:,jkstar)/zink(jkstar)
      enddo


!
!          1.5 Writing total cross-covariance matrices
!

! calculating integrated spectral cross-covariances
      do jn=0,nsmax
          rhs_int(:,:,jn) = rhs(:,:,jn)*                                &
     &          (REAL(nmsmax,KIND=JPRB)/                                &
     &           REAL(nsmax,KIND=JPRB))*8.0_JPRB*pppi*jn
      enddo

! writing the total cross-covariance matrix
      open(unit=27,file='covdp.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'',''Div model level'', ',          &
     &                 ' ''Div - Pb total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,                        &
     &                 jj=nflev,1,-1)
      enddo
      close(27)
!
!          2. Empirical correction for ill-defined cov matrices
!
      if(ncases<nflev)then
        print*,'regpdiv : correcting ',nflev/ncases+1,                  &
     &         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zs=0.0_JPRB
          do jl=1,nflev
            zs=zs+covpp(jl,jl,jn)/REAL(nflev,KIND=JPRB)
          enddo
!           this formula goes to zero as ncases approaches nflev
          zs=zs*REAL(nflev-ncases,KIND=JPRB)/                           &
     &          REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          do jl=1,nflev
            covpp(jl,jl,jn)=covpp(jl,jl,jn)+zs
          enddo
        enddo
      endif
!
!         3. Solve linear regression problem div=f(Pb)
!
      do jn=1,nsmax
!RJ: autodouble version!!!
!RJ         call sposv('U',nflev,nflev,covpp(1,1,jn),nflev,                 &
        call DPOSV('U',nflev,nflev,covpp(1,1,jn),nflev,                 &
     &      rhs(1,1,jn),nflev,info)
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
!
!
      print*,'regpdiv: end'
      return
      ENDSUBROUTINE REGPDIV
!
!------------------------------------------------------------------
!     #########################################################
      subroutine regpdt(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,         &
     &                  ncases,ppdjkstar,stps,sdiv,fact1)
!     #########################################################
!
!        Estimate empirical vertical balance matrix stps by a linear
!      regression between (balanced mass, unbalanced div) and (T,ps):
!        Convert  divu = div - [B].Pb
!        Calibrate reglin (T,ps) = [C|D] [ Pb   ]
!                                        [ divu ]
!              with the usual reglin formula and C and D restricted to b
!              vertical nflev+1 x nflev matrices for each jkstar :
!                 (T,ps)(n,m) = [C(jkstar)].Pb(n,m) + [D(jkstar)].divu(n
!      Actually STPS is the set of block matrices [C|D], (nflev+1) x (2*
!
!      Author : J. Derber ECMWF Oct 96
!       Cleaned by F. Bouttier, Oct 96
!       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
!       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!
!    Input :
!      fact1  - horizontal balance coeffient (Beta 1)
!      sdiv   - vertical coefficient matrix for creating balanced Div
!    Output :
!      stps   - vertical coefficient matrix for creating balanced T,LnPs
!     ------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      use biasfields, only: zbvor, zbdiv, zbt, zbsp
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NSPEC2
      INTEGER(KIND=JPIM) :: NCASES
      REAL(KIND=JPRB) :: PPDJKSTAR
!            fields
      REAL(KIND=JPRB) :: spvor(nflev,nspec2)
      REAL(KIND=JPRB) :: spt  (nflev,nspec2)
      REAL(KIND=JPRB) :: spdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: spq  (nflev,nspec2)
      REAL(KIND=JPRB) :: spsp (nspec2)
      REAL(KIND=JPRB) :: spp  (nflev,nspec2)
      REAL(KIND=JPRB) :: spub(nflev),spvb(nflev)
!            statistics
      REAL(KIND=JPRB) :: covpd (2*nflev  ,2*nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: rhs   (2*nflev  ,  nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: covtps(  nflev+1,  nflev+1,0:nsmax)
!            isotropically integrated statistics
      REAL(KIND=JPRB) :: covpd_int(2*nflev  ,2*nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: covpdtps_int(2*nflev  ,  nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: covtps_int(  nflev+1,  nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zxpd1(2*nflev)
      REAL(KIND=JPRB) :: fact1(nspec2)
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
! new variables used for the bi-Fourier isotropy
! Total wave number
      REAL(KIND=JPRB) :: zkstar
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4
      REAL(KIND=JPRB) :: zink(0:nsmax)
! Pi parameter
      REAL(KIND=JPRB) :: pppi
      INTEGER(KIND=JPIM) :: IKSTAR,IN,INM,IPOS
      INTEGER(KIND=JPIM) :: J1,J2,JCASE,JJ,JK,JL,JM,JN,JKSTAR
      INTEGER(KIND=JPIM) :: INFO
      REAL(KIND=JPRB) :: ZMF,ZSD,ZSP
!     --------------------------------------------------------------
      print*,'====> REGPDT : computing (P|div,T|ps) covariances'

! Initialising the pi value
      pppi=2*asin(1.0_JPRB)

        stps(:,:,:)=0.0_JPRB
       covpd(:,:,:)=0.0_JPRB
         rhs(:,:,:)=0.0_JPRB
      covtps(:,:,:)=0.0_JPRB

      loopcase : do jcase=1,ncases

!
!            1.0 Read unbiased increments of vor,div,T,sp
!
        print*,'regpdt: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,        &
     &              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)
!
!          1.5 Compute (Pb|divu,Pb|divu) and (Tps,Pb|divu) covariances
!
!       Generate balanced mass (only) from vorticity
        mloop : do jm=0,nmsmax
         do jn=0,ncpl4m(jm)-1
           inm=nesm0(jm)+jn
           spp(:,inm)=fact1(inm)*spvor(:,inm)
         enddo
        enddo mloop

        kstarloop : do jkstar=0,nsmax
          zink(jkstar)=0.0_JPRB
          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)
              ipos=mod(jn,4)
              zkstar=REAL(nsmax,KIND=JPRB)*                             &
     &               sqrt((REAL(in,KIND=JPRB)/                          &
     &                     REAL(nsmax,KIND=JPRB))**2 +                  &
     &                    (REAL(jm,KIND=JPRB)/                          &
     &                     REAL(nmsmax,KIND=JPRB))**2 )
              ikstar=int(zkstar)
              if ( ( zkstar.ge.(REAL(jkstar,KIND=JPRB)-ppdjkstar)).and. &
     &             ( zkstar.le.(REAL(jkstar,KIND=JPRB)+ppdjkstar))) then
! the couple (0,0) is not mixed with the others since its energy is zero
                if ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) then
                  zink(jkstar)=zink(jkstar)+                            &
     &                REAL(2**(min(1,in)),KIND=JPRB) *                  &
     &                REAL(2**(min(1,jm)),KIND=JPRB)
                  zmf=REAL(2**(min(1,in)),KIND=JPRB) *                  &
     &                REAL(2**(min(1,jm)),KIND=JPRB)                    &
     &                / REAL(ncases,KIND=JPRB)
                  inm=nesm0(jm)+jn
!                                        Build 1 vectors of (Pb,divu)
                    zxpd1(1:nflev)=spp(:,inm)
!c the case nsmax is treated differently because nsmax+1 does not exist,
!c the case 0     is treated differently because pmat(:,:,0)=0.
                    if (( ikstar.lt.nsmax ).and.( ikstar.ne.0 )) then
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)               &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   matmul(sdiv(:,:,ikstar)  ,spp(:,inm))                          &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &   matmul(sdiv(:,:,ikstar+1),spp(:,inm))
                    else
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)               &
     &                  -matmul(sdiv(:,:,ikstar),spp(:,inm))
                    endif
!                                        Covariances of (Pb,divu)
                    do j1=1,2*nflev
                      do j2=1,2*nflev
                        covpd(j1,j2,jkstar)=covpd(j1,j2,jkstar)+        &
     &                  zmf*zxpd1(j1)*zxpd1(j2)
                      enddo
                    enddo
!                                        Covariances of (Pb|divu,T|ps)
                    do j1=1,2*nflev
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)                       &
     &                         +zmf*zxpd1(j1)*spt(j2,inm)
                      enddo
              rhs(j1,nflev+1,jkstar)=rhs(j1,nflev+1,jkstar)             &
     &                         +zmf*zxpd1(j1)*spsp(inm)
                    enddo

!                                        Covariances of (T,ps)
!                              and cross-covariances of (Pt,TPs)
                    do j1=1,nflev
                      do j2=1,nflev
              covtps(j1,j2,jkstar)=covtps(j1,j2,jkstar)                 &
     &                         +zmf*spt(j1,inm)*spt(j2,inm)
                      enddo
              covtps(j1,nflev+1,jkstar)=covtps(j1,nflev+1,jkstar)       &
     &                         +zmf*spt(j1,inm)*spsp(inm)
                    enddo

                    do j2=1,nflev
              covtps(nflev+1,j2,jkstar)=covtps(nflev+1,j2,jkstar)       &
     &                         +zmf*spsp(inm)*spt(j2,inm)
                    enddo

              covtps(nflev+1,nflev+1,jkstar)=                           &
     &                         covtps(nflev+1,nflev+1,jkstar)           &
     &                         +zmf*spsp(inm)*spsp(inm)

                endif
              endif
            enddo
          enddo

        enddo kstarloop

      enddo loopcase


! normalization of spectral covariances by zink ;
! this is important only when one is interested
! by the physical order of magnitude of the covariances ;
! note that this normalization factor disappears
! in the balance operator itself.
      do jkstar=0,nsmax
        covtps(:,:,jkstar)=covtps(:,:,jkstar)/zink(jkstar)
         covpd(:,:,jkstar)= covpd(:,:,jkstar)/zink(jkstar)
           rhs(:,:,jkstar)=   rhs(:,:,jkstar)/zink(jkstar)
      enddo
!
!            1.5 Write cross-cov matrices between (T,Ps) and Pb
!
         covpd_int(:,:,:)=0.
      covpdtps_int(:,:,:)=0.
        covtps_int(:,:,:)=0.

      do jkstar=1,nsmax
           covpd_int(:,:,jkstar)= covpd(:,:,jkstar)*                    &
     &      (REAL(nmsmax,KIND=JPRB)/REAL(nsmax,KIND=JPRB))*             &
     &       8.0_JPRB*pppi*jkstar
        covpdtps_int(:,:,jkstar)=   rhs(:,:,jkstar)*                    &
     &      (REAL(nmsmax,KIND=JPRB)/REAL(nsmax,KIND=JPRB))*             &
     &       8.0_JPRB*pppi*jkstar
          covtps_int(:,:,jkstar)=covtps(:,:,jkstar)*                    &
     &      (REAL(nmsmax,KIND=JPRB)/REAL(nsmax,KIND=JPRB))*             &
     &       8.0_JPRB*pppi*jkstar
      enddo

      print*,'regpdt: writing covariances'
      open(unit=27,file='covtp.xy')
      print*,'   write average T-Pb covars '
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'', ''T model level'',',            &
     &               ' ''average T-Pb covs'''
      do jk=1,nflev
        write(27,*) (sum(covpdtps_int(jj,jk,:)),jj=nflev,1,-1)
      enddo
      close(27)

      open(unit=27,file='cortp.xy')
      print*,'   write average T-Pb correls '
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'', ''T model level'',',            &
     &               ' ''average T-Pb cors'''
      do jk=1,nflev
        write(27,*) (sum(covpdtps_int(jj,jk,:))/                        &
     &          sqrt(sum(   covpd_int(jj,jj,:))*                        &
     &               sum(  covtps_int(jk,jk,:))),jj=nflev,1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covpsp.y')
      do jj=1,nflev
        write(27,*)    jj ,                                             &
     &                 sum(covpdtps_int(jj,nflev+1,:))
      enddo
      close(27)
!
!            1.75 Write cross-cov matrices between (T,Ps) and divu
!

      open(unit=27,file='covtd.xy')
      print*,'   write average T-du covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''du model level'', ''T model level'',',            &
     &               ' ''average T-du covs'''
      do jk=1,nflev
        write(27,*) (sum(covpdtps_int(jj,jk,:)),                        &
     &                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covpsd.y')
      write(27,*) ' ''L27 model level of divu'',                        &
     &              '' covariance (Pa.s-1) '' '
      write(27,*) ' '' covariance Ps/divu '' '
      do jj=nflev+1,2*nflev
        write(27,*)    jj-nflev ,                                       &
     &                 sum(covpdtps_int(jj,nflev+1,:))
      enddo
      close(27)

!
!            2. Empirical correction for ill-defined cov matrices
!
      if(ncases<nflev)then
        print*,'regpdt: correcting ',nflev/ncases+1,                    &
     &         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zsp=0.0_JPRB
          zsd=0.0_JPRB
          do jl=1,nflev
            zsp=zsp+covpd(jl,jl,jn)/REAL(nflev,KIND=JPRB)
            zsd=zsd+covpd(nflev+jl,nflev+jl,jn)/REAL(nflev,KIND=JPRB)
          enddo
!           this formula goes to zero as ncases approaches nflev
          zsp=zsp*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)                          &
     &           /10.0_JPRB
          zsd=zsd*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)                          &
     &           /10.0_JPRB
          do jl=1,nflev
            covpd(jl,jl,jn)=covpd(jl,jl,jn)+zsp
            covpd(nflev+jl,nflev+jl,jn)=covpd(nflev+jl,nflev+jl,jn)+zsd
          enddo
        enddo
      endif
!
!           3. Solve linear regression problem (T,ps)=f(Pb,divu)
!
      print*,'regpdt: solving n-block (P,div)->T,ps linear regression'
      do jn=1,nsmax
!RJ: autodouble version!!!!
!RJ        call sposv('U',2*nflev,nflev+1,covpd(1,1,jn),2*nflev,           &
        call DPOSV('U',2*nflev,nflev+1,covpd(1,1,jn),2*nflev,           &
     &      rhs(1,1,jn),2*nflev,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          print*,'  at jn=',jn
          call abor1(' REGPDT failed on SPOSV solver')
        endif
        stps(:,:,jn)=transpose(rhs(:,:,jn))
      enddo
!
      print*,'regpdt: end'
      return
      ENDSUBROUTINE REGPDT
!
!--------------------------------------------------------------------
!     ###########################################################
      subroutine regpdtuv(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,       &
     &                    ncases,ppdjkstar,stpsuv,sdiv,fact1)
!     ###########################################################
!
!        Estimate empirical vertical balance matrix stps by a linear
!      regression between (balanced mass, unbalanced div) and (T,ps):
!        Convert  divu = div - [B].Pb
!        Calibrate reglin (T,ps) = [C|D|S|T] [ Pb   ]
!                                            [ divu ]
!                                            [ Ubase]
!                                            [ Vbase]
!              with the usual reglin formula and C, D, S, T restricted t
!              vertical nflev+1 x nflev matrices for each jkstar :
!                 (T,ps)(n,m) = [C(jkstar)].Pb(n,m) + [D(jkstar)].divu(n
!                             + [S(jkstar)].Ub(0,0) + [T(jkstar)].Vb(0,0
!      Actually STPSUV is the set of block matrices
!      [C|D|S|T], (nflev+1) x (4*nflev)
!
!      Author : J. Derber ECMWF Oct 96
!       Cleaned by F. Bouttier, Oct 96
!       Mar 98 L. Berre    : adaptation to bi-Fourier ALADIN
!       Apr 98 C. Fischer  : add Aladin mean wind
!       May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!
!    Input :
!      fact1  - horizontal balance coeffient (Beta 1)
!      sdiv   - vertical coefficient matrix for creating balanced Div
!    Output :
!      stpsuv - vertical coefficient matrix for creating balanced T,LnPs
!               including the mean wind
!     ------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      use biasfields, only: zbvor, zbdiv, zbt, zbsp, zbub, zbvb
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NSPEC2
      INTEGER(KIND=JPIM) :: NCASES
      REAL(KIND=JPRB) :: PPDJKSTAR
!            fields
      REAL(KIND=JPRB) :: spvor(nflev,nspec2)
      REAL(KIND=JPRB) :: spt  (nflev,nspec2)
      REAL(KIND=JPRB) :: spdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: spq  (nflev,nspec2)
      REAL(KIND=JPRB) :: spsp(nspec2)
      REAL(KIND=JPRB) :: spp(nflev,nspec2)
      REAL(KIND=JPRB) :: spub(nflev)
      REAL(KIND=JPRB) :: spvb(nflev)
!            statistics
      REAL(KIND=JPRB) :: covpduv(4*nflev  ,4*nflev  ,0:nsmax)
      REAL(KIND=JPRB) ::     rhs(4*nflev  ,  nflev+1,0:nsmax)
      REAL(KIND=JPRB) ::  covtps(  nflev+1,  nflev+1,0:nsmax)
!            isotropically integrated statistics
      REAL(KIND=JPRB) :: covpduv_int(4*nflev  ,4*nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: covpduvtps_int(4*nflev  ,  nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: covtps_int(  nflev+1,  nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: covubvb(2*nflev,2*nflev)
      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev,0:nsmax)
      REAL(KIND=JPRB) :: stpsuv(nflev+1,4*nflev,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zxpd1(2*nflev)
      REAL(KIND=JPRB) :: zxuv(2*nflev)
      REAL(KIND=JPRB) :: fact1(nspec2)
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
! new variables used for the bi-Fourier isotropy
! Total wave number
      REAL(KIND=JPRB) :: zkstar
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4
      REAL(KIND=JPRB) :: zink(0:nsmax)
! Pi parameter
      REAL(KIND=JPRB) :: pppi
      INTEGER(KIND=JPIM) :: IKSTAR,IN,INM,IPOS
      INTEGER(KIND=JPIM) :: J1,J2,JCASE,JJ,JK,JKSTAR,JL,JM,JN
      INTEGER(KIND=JPIM) :: INFO
      REAL(KIND=JPRB) :: ZMF,ZSD,ZSP,ZSU,ZSV
!     --------------------------------------------------------------

! Initialising the pi value
      pppi=2*asin(1.0_JPRB)
!
      zxpd1(:)=0.

      print*,'====> REGPDTUV : computing (P|div|Ub|Vb,T|ps) cov'
         stps(:,:,:)=0.0_JPRB
       stpsuv(:,:,:)=0.0_JPRB
      covpduv(:,:,:)=0.0_JPRB
          rhs(:,:,:)=0.0_JPRB
       covtps(:,:,:)=0.0_JPRB
      loopcase : do jcase=1,ncases

!
!            1.0 Read unbiased increments of vor,div,T,sp,Ub,Vb
!
        print*,'regpdtuv: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,        &
     &              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)
           spub(:)=   spub(:)-   zbub(:)
           spvb(:)=   spvb(:)-   zbvb(:)
!
!          1.5 Compute (Pb|divu|Ub|Vb,Pb|divu|Ub|Vb)
!              and (T|ps,Pb|divu|Ub|Vb) covariances
!
!       Generate balanced mass (only) from vorticity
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
              zkstar=REAL(nsmax,KIND=JPRB)*                             &
     &               sqrt((REAL(in,KIND=JPRB)/                          &
     &                     REAL(nsmax,KIND=JPRB))**2 +                  &
     &                    (REAL(jm,KIND=JPRB)/                          &
     &                     REAL(nmsmax,KIND=JPRB))**2)
              ikstar=int(zkstar)
              if ((zkstar.ge.(REAL(jkstar,KIND=JPRB)-ppdjkstar)).and.   &
     &            (zkstar.le.(REAL(jkstar,KIND=JPRB)+ppdjkstar))) then
! the couple (0,0) is not mixed with the others since its energy is zero
                if ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) then
                  zink(jkstar)=zink(jkstar)+                            &
     &                REAL(2**(min(1,in)),KIND=JPRB) *                  &
     &                REAL(2**(min(1,jm)),KIND=JPRB)
                  zmf=REAL(2**(min(1,in)),KIND=JPRB) *                  &
     &                REAL(2**(min(1,jm)),KIND=JPRB)                    &
     &                / REAL(ncases,KIND=JPRB)
                  inm=nesm0(jm)+jn
!                                        Build 2 vectors of (Pb,divu)
                    zxpd1(1:nflev)=spp(:,inm)
!c the case nsmax is treated differently because nsmax+1 does not exist,
!c the case 0     is treated differently because pmat(:,:,0)=0.
                    if (( ikstar.lt.nsmax ).and.( ikstar.ne.0 )) then
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)               &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   matmul(sdiv(:,:,ikstar)  ,spp(:,inm))                          &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &    matmul(sdiv(:,:,ikstar+1),spp(:,inm))
                    else
                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)               &
     &                  -matmul(sdiv(:,:,ikstar),spp(:,inm))
                    endif
!
!! mean wind: special case since there is only one real coefficient
                    if (ipos.eq.0) then
                      zxuv(1:nflev)=spub(:)
                      zxuv(nflev+1:2*nflev)=spvb(:)
                    else
                      zxuv(1:nflev)=0.0_JPRB
                      zxuv(nflev+1:2*nflev)=0.0_JPRB
                    endif
!                                  Covariances of (Pb,divu)
                    do j1=1,2*nflev
                      do j2=1,2*nflev
                        covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+    &
     &                  zmf*zxpd1(j1)*zxpd1(j2)
                      enddo
                    enddo
!
!                                  Covariances of (Pb,divu|Ub,Vb)
                    do j1=2*nflev+1,4*nflev
                      do j2=1,2*nflev
                        covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+    &
     &                  zmf*zxuv(j1-2*nflev)*zxpd1(j2)
                        covpduv(j2,j1,jkstar)=covpduv(j1,j2,jkstar)
                      enddo
                    enddo
!                                  Covariances of (Pb|divu,T|ps)
                    do j1=1,2*nflev
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)                       &
     &                         +zmf*zxpd1(j1)*spt(j2,inm)
                      enddo
              rhs(j1,nflev+1,jkstar)=rhs(j1,nflev+1,jkstar)             &
     &                         +zmf*zxpd1(j1)*spsp(inm)
                    enddo
!                                  Covariances of (Ub|Vb,T|ps)
                    do j1=2*nflev+1,4*nflev
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)                       &
     &                  +zmf*zxuv(j1-2*nflev)*spt(j2,inm)
                      enddo
              rhs(j1,nflev+1,jkstar)=rhs(j1,nflev+1,jkstar)             &
     &                  +zmf*zxuv(j1-2*nflev)*spsp(inm)
                    enddo
!                                        Covariances of (T,ps)
                    do j1=1,nflev
                      do j2=1,nflev
              covtps(j1,j2,jkstar)=covtps(j1,j2,jkstar)                 &
     &                         +zmf*spt(j1,inm)*spt(j2,inm)
                      enddo
              covtps(j1,nflev+1,jkstar)=covtps(j1,nflev+1,jkstar)       &
     &                         +zmf*spt(j1,inm)*spsp(inm)
                    enddo

                    do j2=1,nflev
              covtps(nflev+1,j2,jkstar)=covtps(nflev+1,j2,jkstar)       &
     &                         +zmf*spsp(inm)*spt(j2,inm)
                    enddo

              covtps(nflev+1,nflev+1,jkstar)=                           &
     &                         covtps(nflev+1,nflev+1,jkstar)           &
     &                         +zmf*spsp(inm)*spsp(inm)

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
              covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+              &
     &        zink(jkstar)*1.*                                          &
     &        spub(j1-2*nflev)*spub(j2-2*nflev)/REAL(ncases,KIND=JPRB)
            enddo
          enddo
          do j1=2*nflev+1,3*nflev
            do j2=3*nflev+1,4*nflev
              covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+              &
     &        zink(jkstar)*1.*                                          &
     &        spub(j1-2*nflev)*spvb(j2-3*nflev)/REAL(ncases,KIND=JPRB)
              covpduv(j2,j1,jkstar)=covpduv(j1,j2,jkstar)
            enddo
          enddo
          do j1=3*nflev+1,4*nflev
            do j2=3*nflev+1,4*nflev
              covpduv(j1,j2,jkstar)=covpduv(j1,j2,jkstar)+              &
     &        zink(jkstar)*1.*                                          &
     &        spvb(j1-3*nflev)*spvb(j2-3*nflev)/REAL(ncases,KIND=JPRB)
            enddo
          enddo

        enddo kstarloop

!
! compute the physical (Ub|Vb) cov matrix for prints
!
        do j1=1,nflev
          do j2=1,nflev
            covubvb(j1,j2)=covubvb(j1,j2)+                              &
     &      spub(j1)*spub(j2)/REAL(ncases,KIND=JPRB)
          enddo
        enddo
        do j1=1,nflev
          do j2=nflev+1,2*nflev
            covubvb(j1,j2)=covubvb(j1,j2)+                              &
     &      spub(j1)*spvb(j2-nflev)/REAL(ncases,KIND=JPRB)
            covubvb(j2,j1)=covubvb(j1,j2)
          enddo
        enddo
        do j1=nflev+1,2*nflev
          do j2=nflev+1,2*nflev
            covubvb(j1,j2)=covubvb(j1,j2)+                              &
     &      spvb(j1-nflev)*spvb(j2-nflev)/REAL(ncases,KIND=JPRB)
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

! normalization of spectral covariances by zink ;
! this is important only when one is interested
! by the physical order of magnitude of the covariances ;
! note that this normalization factor disappears
! in the balance operator itself.
      do jkstar=0,nsmax
        covtps(:,:,jkstar)= covtps(:,:,jkstar)/zink(jkstar)
       covpduv(:,:,jkstar)=covpduv(:,:,jkstar)/zink(jkstar)
           rhs(:,:,jkstar)=    rhs(:,:,jkstar)/zink(jkstar)
      enddo



!
!            1.5 Write cross-cov matrices between (T,Ps) and Pb
!
         covpduv_int(:,:,:)=0.
      covpduvtps_int(:,:,:)=0.
        covtps_int(:,:,:)=0.
      do jkstar=1,nsmax
           covpduv_int(:,:,jkstar)= covpduv(:,:,jkstar)*                &
     &                   (REAL(nmsmax,KIND=JPRB)/                       &
     &                    REAL(nsmax,KIND=JPRB))*8.0_JPRB*pppi*jkstar
        covpduvtps_int(:,:,jkstar)=   rhs(:,:,jkstar)*                  &
     &                   (REAL(nmsmax,KIND=JPRB)/                       &
     &                    REAL(nsmax,KIND=JPRB))*8.0_JPRB*pppi*jkstar
          covtps_int(:,:,jkstar)=covtps(:,:,jkstar)*                    &
     &                   (REAL(nmsmax,KIND=JPRB)/                       &
     &                    REAL(nsmax,KIND=JPRB))*8.0_JPRB*pppi*jkstar
      enddo

      open(unit=27,file='covtp.xy')
      print*,'   write average T-Pb covars '
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'', ''T model level'',',            &
     &               ' ''average T-Pb covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),jj=nflev,1,-1)
      enddo
      close(27)
!c
      open(unit=27,file='covpsp.y')
      do jj=1,nflev
        write(27,*)    jj ,                                             &
     &                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
!
!            1.75 Write cross-cov matrices between (T,Ps) and divu
!

      open(unit=27,file='covtd.xy')
      print*,'   write average T-du covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''du model level'', ''T model level'',',            &
     &               ' ''average T-du covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),                      &
     &                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covpsd.y')
      write(27,*) ' ''L27 model level of divu'',                        &
     &              '' covariance (Pa.s-1) '' '
      write(27,*) ' '' covariance Ps/divu '' '
      do jj=nflev+1,2*nflev
        write(27,*)    jj-nflev ,                                       &
     &                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
!
!            1.8 Write cross-cov matrices between (T,Ps) and Ub
!
      open(unit=27,file='covtu.xy')
      print*,'   write average T-Ub covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Ub model level'', ''T model level'',',            &
     &               ' ''average T-Ub covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),                      &
     &                 jj=3*nflev,2*nflev+1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covpsu.y')
      write(27,*) ' ''L27 model level of Ub'',                          &
     &              '' covariance (Pa.m.s-1) '' '
      write(27,*) ' '' covariance Ps/Ub '' '
      do jj=2*nflev+1,3*nflev
        write(27,*)    jj-2*nflev ,                                     &
     &                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
!
!            1.85 Write cross-cov matrices between (T,Ps) and Vb
!
      open(unit=27,file='covtv.xy')
      print*,'   write average T-Vb covars '
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Vb model level'', ''T model level'',',            &
     &               ' ''average T-Vb covs'''
      do jk=1,nflev
        write(27,*) (sum(covpduvtps_int(jj,jk,:)),                      &
     &                 jj=4*nflev,3*nflev+1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covpsv.y')
      write(27,*) ' ''L27 model level of Vb'',                          &
     &              '' covariance (Pa.m.s-1) '' '
      write(27,*) ' '' covariance Ps/Vb '' '
      do jj=3*nflev+1,4*nflev
        write(27,*)    jj-3*nflev ,                                     &
     &                 sum(covpduvtps_int(jj,nflev+1,:))
      enddo
      close(27)
!
!           1.9 Write cross-cov matrices between (Ub,Vb)
!
      open(unit=27,file='covuu.xy')
      print*,' Write average Ub-Ub covariances'
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Ub model level'', ''Ub model level'',',           &
     &               ' ''average Ub-Ub covs'''
      do jk=1,nflev
        write(27,*) (covubvb(jj,jk),                                    &
     &                 jj=nflev,1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covuv.xy')
      print*,' Write average Ub-Vb covariances'
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Ub model level'', ''Vb model level'',',           &
     &               ' ''average Ub-Vb covs'''
      do jk=1,nflev
        write(27,*) (covubvb(jj,jk),                                    &
     &                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)
!
      open(unit=27,file='covvv.xy')
      print*,' Write average Vb-Vb covariances'
      write(27,*) nflev,nflev,nflev,1,1,nflev
      write(27,*) ' ''Vb model level'', ''Vb model level'',',           &
     &               ' ''average Vb-Vb covs'''
      do jk=nflev+1,2*nflev
        write(27,*) (covubvb(jj,jk),                                    &
     &                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)
!
!            2. Empirical correction for ill-defined cov matrices
!
      if(ncases<nflev)then
        print*,' regpdtuv : correcting ',nflev/ncases+1,                &
     &         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zsp=0.
          zsd=0.
          zsu=0.
          zsv=0.
          do jl=1,nflev
            zsp=zsp+covpduv(jl,jl,jn)/REAL(nflev,KIND=JPRB)
            zsd=zsd+covpduv(nflev+jl,nflev+jl,jn)/REAL(nflev,KIND=JPRB)
            zsu=zsu+covpduv(2*nflev+jl,2*nflev+jl,jn)/                  &
     &              REAL(nflev,KIND=JPRB)
            zsv=zsv+covpduv(3*nflev+jl,3*nflev+jl,jn)/                  &
     &              REAL(nflev,KIND=JPRB)
          enddo
!           this formula goes to zero as ncases approaches nflev
          zsp=zsp*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          zsd=zsd*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          zsu=zsu*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          zsv=zsv*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          do jl=1,nflev
            covpduv(jl,jl,jn)=covpduv(jl,jl,jn)+zsp
            covpduv(nflev+jl,nflev+jl,jn)=                              &
     &             covpduv(nflev+jl,nflev+jl,jn)+zsd
            covpduv(2*nflev+jl,2*nflev+jl,jn)=                          &
     &             covpduv(2*nflev+jl,2*nflev+jl,jn)+zsu
            covpduv(3*nflev+jl,3*nflev+jl,jn)=                          &
     &             covpduv(3*nflev+jl,3*nflev+jl,jn)+zsv
          enddo
        enddo
      endif
!
!           3. Solve linear regression problem (T,ps)=f(Pb,divu,Ub,Vb)
!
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

      print*,'regpdtuv: solving n-block (P,div,Ub,Vb)',                 &
     &       '->T,ps linear regression'
      info = 0
      do jn=1,nsmax
!RJ: autodouble version!!!
!RJ         call sposv('U',4*nflev,nflev+1,covpduv(1,1,jn),4*nflev,         &
        call DPOSV('U',4*nflev,nflev+1,covpduv(1,1,jn),4*nflev,         &
     &      rhs(1,1,jn),4*nflev,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          print*,'  at jn=',jn
          call abor1(' REGPDTUV failed on SPOSV solver')
        endif
        stpsuv(:,:,jn)=transpose(rhs(:,:,jn))
      enddo
!
      print*,'regpdtuv: end'
      return
      ENDSUBROUTINE REGPDTUV
!------------------------------------------------------------------
!     #############################################################
      subroutine regpdtq(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,        &
     &                     ncases,ppdjkstar,sq,stps,sdiv,fact1)
!     #############################################################
!
!      Estimate empirical vertical balance matrix pmat
!      by a linear regression between (Pb, divu, Tpsu) and q
!        Convert  Pb = [A].vor
!        Convert  divu = div - [B].Pb
!        Convert (T,ps)u = (T,Ps) - [C|D] [ Pb   ]
!                                         [ divu ]
!        Calibrate reglin q = [E|F|G] [ Pb   ]
!                                     [ divu ]
!                                     [ Tpsu ]
!              with the usual reglin formula and E,F,G restricted to be
!              vertical nflev x nflev(+1) matrices for each jkstar :
!      q(n,m) = [E(jkstar)].Pb(n,m) + [F(jkstar)].divu(n,m)+ [G(jkstar)]
!      Actually sq is the set of block matrices [E|F|G], (nflev) x (3*nf
!
!      Author : J. Derber ECMWF Oct 96
!      January 98 L.Berre : adaptation of regpdt for humidity
!      May 11 T. Montmerle and L. Berre: cleaning, use of pre-computed biaises
!
!    Input :
!      fact1    - horizontal balance coeffient (Beta 1)
!      sdiv,stps- vertical coeff matrix to define balanced div and T,lnP
!    Output :
!      sq     - vertical coefficient matrix for creating balanced q
!     --------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      use biasfields, only: zbvor, zbdiv, zbt, zbq, zbsp
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NCASES
      INTEGER(KIND=JPIM) :: NSPEC2
      REAL(KIND=JPRB) :: PPDJKSTAR
!            fields
      REAL(KIND=JPRB) :: spvor(nflev,nspec2)
      REAL(KIND=JPRB) :: spt  (nflev,nspec2)
      REAL(KIND=JPRB) :: spdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: spq  (nflev,nspec2)
      REAL(KIND=JPRB) :: spsp(nspec2)
      REAL(KIND=JPRB) :: spp(nflev,nspec2)
      REAL(KIND=JPRB) :: spub(nflev)
      REAL(KIND=JPRB) :: spvb(nflev)
!            statistics
      REAL(KIND=JPRB) :: covpdt(3*nflev+1,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: rhs(3*nflev+1,  nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: rhs_int(3*nflev+1,  nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: stps(  nflev+1,2*nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(  nflev  ,  nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: sq(  nflev  ,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: zxpd1(3*nflev+1)
      REAL(KIND=JPRB) :: fact1(nspec2)
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
! new variables used for the bi-Fourier isotropy
! Total wave number
      REAL(KIND=JPRB) :: zkstar
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4
      REAL(KIND=JPRB) :: zink(0:nsmax)
! Pi parameter
      REAL(KIND=JPRB) :: pppi
      INTEGER(KIND=JPIM) :: IKSTAR,IN,INM,IPOS
      INTEGER(KIND=JPIM) :: J1,J2,JCASE,JJ,JK,JKSTAR,JL,JM,JN
      INTEGER(KIND=JPIM) :: INFO
      REAL(KIND=JPRB) :: ZMF,ZSD,ZSP,ZST
!     --------------------------------------------------------------
! Initialising the pi value
      pppi=2*asin(1.0_JPRB)

      print*,'====> REGPDTQ: computing (P|div|Tps,q) covariances'
          sq(:,:,:)=0.0_JPRB
      covpdt(:,:,:)=0.0_JPRB
         rhs(:,:,:)=0.0_JPRB

      loopcase : do jcase=1,ncases

!
!            1.0 Read unbiased increments of vor,div,T,sp
!
        print*,'regpdtq: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,        &
     &              spub,spvb,jcase)
        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spq(:,:)=  spq(:,:)-  zbq(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)
!
!          1.5 Compute (Pb|divu|Tpsu,Pb|divu|Tpsu) and (q,PB|divu|Tpsu)
!
!       Generate balanced mass (only) from vorticity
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
              zkstar=REAL(nsmax,KIND=JPRB)*                             &
     &               sqrt((REAL(in,KIND=JPRB)/                          &
     &                     REAL(nsmax,KIND=JPRB))**2 +                  &
     &                    (REAL(jm,KIND=JPRB)/                          &
     &                     REAL(nmsmax,KIND=JPRB))**2 )
              ikstar=int(zkstar)
              if ( ( zkstar.ge.(REAL(jkstar,KIND=JPRB)-ppdjkstar)).and. &
     &             ( zkstar.le.(REAL(jkstar,KIND=JPRB)+ppdjkstar))) then
! the couple (0,0) is not mixed with the others since its energy is zero
                if ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) then
                  zink(jkstar)=zink(jkstar)+                            &
     &                REAL(2**(min(1,in)),KIND=JPRB) *                  &
     &                REAL(2**(min(1,jm)),KIND=JPRB)
                  zmf=REAL(2**(min(1,in)),KIND=JPRB) *                  &
     &                REAL(2**(min(1,jm)),KIND=JPRB)                    &
     &                / REAL(ncases,KIND=JPRB)
                  inm=nesm0(jm)+jn
!                                        Build 2 vectors of (Pb,divu,Tps
                    zxpd1(1:nflev)=spp(:,inm)
!c the case nsmax is treated differently because nsmax+1 does not exist,
!c the case 0     is treated differently because pmat(:,:,0)=0.
                    if (( ikstar.lt.nsmax ).and.( ikstar.ne.0 )) then

                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)               &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   matmul(sdiv(:,:,ikstar)  ,spp(:,inm))                          &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &    matmul(sdiv(:,:,ikstar+1),spp(:,inm))

                      zxpd1(2*nflev+1:3*nflev)=spt(:,inm)               &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   matmul( stps(1:nflev,1:nflev,ikstar),                          &
     &            spp(:,inm) )                                          &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &   matmul( stps(1:nflev,1:nflev,ikstar+1),                        &
     &            spp(:,inm) )                                          &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   matmul( stps(1:nflev,nflev+1:2*nflev,ikstar),                  &
     &            zxpd1(nflev+1:2*nflev) )                              &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &   matmul( stps(1:nflev,nflev+1:2*nflev,ikstar+1),                &
     &            zxpd1(nflev+1:2*nflev) )


                      zxpd1(3*nflev+1)=spsp(inm)                        &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   sum( stps(nflev+1,1:nflev,ikstar)*                             &
     &            spp(:,inm) )                                          &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &   sum( stps(nflev+1,1:nflev,ikstar+1)*                           &
     &            spp(:,inm) )                                          &
     & -(REAL(ikstar,KIND=JPRB)+1.0_JPRB-zkstar)*                       &
     &   sum( stps(nflev+1,nflev+1:2*nflev,ikstar)*                     &
     &            zxpd1(nflev+1:2*nflev) )                              &
     & -   (zkstar-REAL(ikstar,KIND=JPRB))*                             &
     &   sum( stps(nflev+1,nflev+1:2*nflev,ikstar+1)*                   &
     &            zxpd1(nflev+1:2*nflev) )

                    else

                      zxpd1(nflev+1:2*nflev)=spdiv(:,inm)               &
     &                  -matmul(sdiv(:,:,ikstar),spp(:,inm))


                      zxpd1(2*nflev+1:3*nflev)=spt(:,inm)               &
     & -matmul(stps(1:nflev,1:nflev        ,ikstar),spp(:,inm))         &
     & -matmul(stps(1:nflev,nflev+1:2*nflev,ikstar)                     &
     &         ,zxpd1(nflev+1:2*nflev))


                      zxpd1(3*nflev+1)=spsp(inm)                        &
     & -sum(stps(nflev+1,1:nflev        ,ikstar)*spp(:,inm))            &
     & -sum(stps(nflev+1,nflev+1:2*nflev,ikstar)*zxpd1(nflev+1:2*nflev))

                    endif
!                                        Covariances of (Pb,divu,Tpsu)
                    do j1=1,3*nflev+1
                      do j2=1,3*nflev+1
                        covpdt(j1,j2,jkstar)=covpdt(j1,j2,jkstar)+      &
     &                  zmf*zxpd1(j1)*zxpd1(j2)
                      enddo
                    enddo
!                                        Covariances of (Pb|divu|Tpsu,q)
                    do j1=1,3*nflev+1
                      do j2=1,nflev
              rhs(j1,j2,jkstar)=rhs(j1,j2,jkstar)                       &
     &                         +zmf*zxpd1(j1)*spq(j2,inm)
                      enddo
                    enddo

                endif
              endif
            enddo
          enddo

        enddo kstarloop

      enddo loopcase


! normalization of spectral covariances by zink ;
! this is important only when one is interested
! by the physical order of magnitude of the covariances ;
! note that this normalization factor disappears
! in the balance operator itself.
      do jkstar=0,nsmax
         covpdt(:,:,jkstar)= covpdt(:,:,jkstar)/zink(jkstar)
            rhs(:,:,jkstar)=    rhs(:,:,jkstar)/zink(jkstar)
      enddo

!
!          1.5 Writing total cross-covariance matrices
!

! calculating integrated spectral cross-covariances
      do jn=0,nsmax
          rhs_int(:,:,jn) = rhs(:,:,jn)*                                &
     &                   (REAL(nmsmax,KIND=JPRB)/                       &
     &                    REAL(nsmax,KIND=JPRB))*8.0_JPRB*pppi*jn
      enddo

! writing the total cross-covariance matrix
      print*,'regpdtq: writing covariances'
      open(unit=27,file='covqp.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Pb model level'',''q model level'', ',            &
     &                 ' ''q - Pb total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,                        &
     &                 jj=nflev,1,-1)
      enddo
      close(27)

! writing the total cross-covariance matrix
      open(unit=27,file='covqd.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''divu model level'',''q model level'', ',          &
     &                 ' ''q - divu total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,                        &
     &                 jj=2*nflev,nflev+1,-1)
      enddo
      close(27)

! writing the total cross-covariance matrix
      open(unit=27,file='covqt.xy')
      write(27,*) nflev,nflev,1,nflev,nflev,1
      write(27,*) ' ''Tu model level'',''q model level'', ',            &
     &                 ' ''q - Tu total covs'''
      do jk=1,nflev
        write(27,*) (  sum(  rhs_int(jj,jk,:)) ,                        &
     &                 jj=3*nflev,2*nflev+1,-1)
      enddo
      close(27)
!
!            2. Empirical correction for ill-defined cov matrices
!
      if(ncases<nflev)then
        print*,' regpdt : correcting ',nflev/ncases+1,                  &
     &         ' ill-defined matrices'
        do jn=1,nflev/ncases+1
          zsp=0.0_JPRB
          zsd=0.0_JPRB
          zst=0.0_JPRB
          do jl=1,nflev
            zsp=zsp+covpdt(jl,jl,jn)/REAL(nflev,KIND=JPRB)
            zsd=zsd+covpdt(nflev+jl,nflev+jl,jn)/REAL(nflev,KIND=JPRB)
            zst=zst+covpdt(2*nflev+jl,2*nflev+jl,jn)/                   &
     &              REAL(nflev+1,KIND=JPRB)
          enddo
            zst=zst+covpdt(3*nflev+1 ,3*nflev+1 ,jn)/                   &
     &              REAL(nflev+1,KIND=JPRB)
!           this formula goes to zero as ncases approaches nflev
          zsp=zsp*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          zsd=zsd*REAL(nflev-ncases,KIND=JPRB)/                         &
     &            REAL(nflev*ncases,KIND=JPRB)/10.0_JPRB
          zst=zst*REAL(nflev+1-ncases,KIND=JPRB)/                       &
     &            REAL((nflev+1)*ncases,KIND=JPRB)/10.0_JPRB
          do jl=1,nflev
            covpdt(jl,jl,jn)=covpdt(jl,jl,jn)+zsp
            covpdt(nflev+jl,nflev+jl,jn)=                               &
     &        covpdt(nflev+jl,nflev+jl,jn)+zsd
            covpdt(2*nflev+jl,2*nflev+jl,jn)=                           &
     &        covpdt(2*nflev+jl,2*nflev+jl,jn)+zst
          enddo
            covpdt(3*nflev+1,3*nflev+1,jn)=                             &
     &        covpdt(3*nflev+1,3*nflev+1,jn)+zst
        enddo
      endif
!
!           3. Solve linear regression problem (q)=f(Pb,divu,Tpsu)
!
      print*,'regpdtq: ',                                               &
     &       'solving n-block (P,div,Tps)->q linear regression'
      do jn=1,nsmax
!RJ: autodouble version!!!
!RJ         call sposv('U',3*nflev+1,nflev,covpdt(1,1,jn),3*nflev+1,        &
        call DPOSV('U',3*nflev+1,nflev,covpdt(1,1,jn),3*nflev+1,        &
     &      rhs(1,1,jn),3*nflev+1,info)
        if(info/=0)then
          print*,' SPOSV solver error :'
          if (info<0) print*,'    illegal value for arg no.',info
          if (info>0) print*,'    non posdef minor matrix no.',info
          print*,'  at jn=',jn
          call abor1(' REGPDTQ failed on SPOSV solver')
        endif
        sq(:,:,jn)=transpose(rhs(:,:,jn))
      enddo
!
      print*,'regpdtq: end'
      return
      ENDSUBROUTINE REGPDTQ

!------------------------------------------------------------------
!     #########################################################
      subroutine calcov(nflev,nsmax,nmsmax,nspec2,nesm0,ncpl4m,         &
     &                  ncases,ppdjkstar,stps,sq,sdiv,                  &
     &                  fact1,ldbal,                                    &
     &                  elon1,elat1,elon2,elat2,elon0,elat0,            &
     &                  ndgl,ndlon,ndgux,ndlux,outcvt,outcvu,ppL,       &
     &                  jlogmax)
!     #########################################################

!
!     Compute biases
!     Compute covariances as defined by the balance
!     Write them on stat-files
!
!       Author : J. Derber ECMWF Oct 96
!       Cleaned by F. Bouttier, Oct 96
!       L. Berre adapted to bi-Fourier ALADIN and added humidity, Mar 98
!       May 11 T. Montmerle and L. Berre: some cleaning, use of pre-computed biaises
!
!      Input:
!    fact1        - horizontal balance coeffient (f1)
!    sq           - vertical coeff matrix to define balanced q
!    sdiv,stps    - vertical coeff matrix to define balanced div and T,l
!    ldbal        - true if a balance is applied
!     ------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
       use biasfields, only: zbvor, zbdiv, zbt, zbq, zbsp
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NSPEC2
      REAL(KIND=JPRB) :: PPDJKSTAR
      REAL(KIND=JPRB) :: elon1
      REAL(KIND=JPRB) :: elat1
      REAL(KIND=JPRB) :: elon2
      REAL(KIND=JPRB) :: elat2
      REAL(KIND=JPRB) :: elon0
      REAL(KIND=JPRB) :: elat0
      INTEGER(KIND=JPIM) :: nmsmax
      INTEGER(KIND=JPIM) :: nsmax
      INTEGER(KIND=JPIM) :: ndgl
      INTEGER(KIND=JPIM) :: ndlon
      INTEGER(KIND=JPIM) :: ndgux
      INTEGER(KIND=JPIM) :: ndlux
      INTEGER(KIND=JPIM) :: nflev
      INTEGER(KIND=JPIM) :: ncases
      CHARACTER(LEN=40) :: outcvt
      CHARACTER(LEN=40) :: outcvu
!            fields
      REAL(KIND=JPRB) :: spvor(nflev,nspec2)
      REAL(KIND=JPRB) :: spq  (nflev,nspec2)
      REAL(KIND=JPRB) :: spdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: spt  (nflev,nspec2)
      REAL(KIND=JPRB) :: spsp(nspec2)
      REAL(KIND=JPRB) :: spub(nflev),spvb(nflev)
!             balance coeffs
      REAL(KIND=JPRB) :: fact1(nspec2)
      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev,0:nsmax)
      REAL(KIND=JPRB) :: sq(nflev,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
!             total variances
      REAL(KIND=JPRB) :: zvarv(nflev)
      REAL(KIND=JPRB) :: zvarq(nflev)
      REAL(KIND=JPRB) :: zvard(nflev)
      REAL(KIND=JPRB) :: zvart(nflev)
      REAL(KIND=JPRB) :: zvarqu(nflev)
      REAL(KIND=JPRB) :: zvardu(nflev)
      REAL(KIND=JPRB) :: zvartu(nflev)
!              balanced/unbalanced internal variables
      REAL(KIND=JPRB) :: zdivb(nflev,nspec2)
      REAL(KIND=JPRB) :: zqb(nflev,nspec2)
      REAL(KIND=JPRB) :: zqbpb(nflev,nspec2)
      REAL(KIND=JPRB) :: zqbdivu(nflev,nspec2)
      REAL(KIND=JPRB) :: zqbtpsu(nflev,nspec2)
      REAL(KIND=JPRB) :: ztb(nflev,nspec2)
      REAL(KIND=JPRB) :: ztbpb(nflev,nspec2)
      REAL(KIND=JPRB) :: ztbdivu(nflev,nspec2)
      REAL(KIND=JPRB) :: zspb(nspec2)
      REAL(KIND=JPRB) :: zspbpb(nspec2)
      REAL(KIND=JPRB) :: zspbdivu(nspec2)
      REAL(KIND=JPRB) :: zqu(nflev,nspec2)
      REAL(KIND=JPRB) :: zdivu(nflev,nspec2)
      REAL(KIND=JPRB) :: ztu(nflev,nspec2)
      REAL(KIND=JPRB) :: zspu(nspec2)
!             total jkstar-covariances
!             that are finally isotropically integrated
      REAL(KIND=JPRB) :: zcv(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zcq(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zcd(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zcqbpb(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zcqbdivu(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zcqbtpsu(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zct(nflev+1,nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: zctbpb(nflev+1,nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: zctbdivu(nflev+1,nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: zcqu(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zcdu(nflev,nflev,0:nsmax)
      REAL(KIND=JPRB) :: zctu(nflev+1,nflev+1,0:nsmax)
!
      REAL(KIND=JPRB) :: ppL
      INTEGER(KIND=JPIM) :: jlogmax
!
      REAL(KIND=JPRB) :: ratiologqbpb(nflev  ,0:jlogmax)
      REAL(KIND=JPRB) :: ratiologqbdivu(nflev  ,0:jlogmax)
      REAL(KIND=JPRB) :: ratiologqbtpsu(nflev  ,0:jlogmax)
      REAL(KIND=JPRB) :: ratiologtbpb(nflev+1,0:jlogmax)
      REAL(KIND=JPRB) :: ratiologtbdivu(nflev+1,0:jlogmax)
! Total wave number
      REAL(KIND=JPRB) :: zmf, zkstar
! Number of (jn,jm) pairs of the WHOLE ellipse
! that are linked with each interval jkstar+/-ppdjkstar,
! multiplied by 4 ; the "representativeness" of each (jm,in) couple of t
! quarter of ellipse relative to the whole ellipse is taken into account
! *1 for (0,0), *2 for (*,0) and (0,*), *4 for (*,*),
! where * is any positive number different from 0.
      REAL(KIND=JPRB) :: zink(0:nsmax)
! Pi parameter
      REAL(KIND=JPRB) :: pppi
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
      LOGICAL :: ldbal
      INTEGER(KIND=JPIM) :: IK,IN,INM,IPOS
      INTEGER(KIND=JPIM) :: JCASE,JJ,JK,JKSTAR,JL,JLOG,JM,JN
      REAL(KIND=JPRB) :: ZFACT,ZK,ZVARPS,ZVARPSU,ZWT,ZZZ
!-----------------------------------------------------------

      print*,'===> CALCOV:  dkstar=',ppdjkstar

! Initialising the pi value
      pppi=2*asin(1.0_JPRB)

!
      print*,'calcov : computing all vertical covariance matrices'
           zcv(:,:,:)=0.0_JPRB
           zcq(:,:,:)=0.0_JPRB
        zcqbpb(:,:,:)=0.0_JPRB
      zcqbdivu(:,:,:)=0.0_JPRB
      zcqbtpsu(:,:,:)=0.0_JPRB
           zcd(:,:,:)=0.0_JPRB
           zct(:,:,:)=0.0_JPRB
        zctbpb(:,:,:)=0.0_JPRB
      zctbdivu(:,:,:)=0.0_JPRB
          zcqu(:,:,:)=0.0_JPRB
          zcdu(:,:,:)=0.0_JPRB
          zctu(:,:,:)=0.0_JPRB

      zwt=REAL(ncases,KIND=JPRB)

      loopcov : do jcase=1,ncases
!
!            2. Read unbiased increments of vor,div,T,ps,q
!            and deduce unbiased increments of vor,qu,divu,Tu,psu
!
        print*,'calcov: reading data, case=',jcase
        call suspec(nflev,nsmax,nspec2,spvor,spdiv,spt,spq,spsp,        &
     &         spub,spvb,jcase)

        spvor(:,:)=spvor(:,:)-zbvor(:,:)
          spq(:,:)=  spq(:,:)-  zbq(:,:)
        spdiv(:,:)=spdiv(:,:)-zbdiv(:,:)
          spt(:,:)=  spt(:,:)-  zbt(:,:)
           spsp(:)=   spsp(:)-   zbsp(:)

        if (ldbal) then
          call balstat(nflev,nsmax,nmsmax,nesm0,ncpl4m,nspec2,          &
     &     spvor,spdiv,spt,spsp,spq,                                    &
     &     zqb,zdivb,ztb,zspb,                                          &
     &     zqbpb,zqbdivu,zqbtpsu,ztbpb,ztbdivu,zspbpb,zspbdivu,         &
     &     fact1,sq,sdiv,stps)

            zqu(:,:)=  spq(:,:)-  zqb(:,:)
          zdivu(:,:)=spdiv(:,:)-zdivb(:,:)
            ztu(:,:)=  spt(:,:)-  ztb(:,:)
             zspu(:)=   spsp(:)-   zspb(:)
        endif

!              3. Compute jkstar-covariances of
!                 q,div,T,Pb,vor,divb,qb
! Calculating the mean value of each jkstar-covariance
! in the interval jkstar+/-ppdjkstar;
! and the weights to be given to the different couples (in,jm) when
! calculating the global variance ; the zink array must take these
! weights into account too)
        print*,'calcov: summing covariances'
        loopstar : do jkstar=0,nsmax
          zink(jkstar)=0.
          do jm=0,nmsmax
            do jn=0,ncpl4m(jm)-1
              in=int(jn/4)
              ipos=mod(jn,4)
! additional test to avoid mixing the wave number (0,0)
! with the other spectral couples
             IF ( (jm.ne.0).or.(in.ne.0).or.(jkstar.eq.0) ) THEN
              zkstar=REAL(nsmax,KIND=JPRB)*sqrt((REAL(in,KIND=JPRB)/    &
     &               REAL(nsmax,KIND=JPRB))**2 +                        &
     &              (REAL(jm,KIND=JPRB)/REAL(nmsmax,KIND=JPRB))**2 )
              if ( ( zkstar.ge.(REAL(jkstar,KIND=JPRB)-ppdjkstar)).and. &
     &             ( zkstar.le.(REAL(jkstar,KIND=JPRB)+ppdjkstar))) then
                zink(jkstar)=zink(jkstar)+                              &
     &              REAL(2**(min(1,in)),KIND=JPRB) *                    &
     &              REAL(2**(min(1,jm)),KIND=JPRB)
                zmf=REAL(2**(min(1,in)),KIND=JPRB) *                    &
     &              REAL(2**(min(1,jm)),KIND=JPRB)/zwt
                inm=nesm0(jm)+jn

!               --- Summing the jkstar-covariances of total variables --
                    do jl=1,nflev
                      do jk=1,jl

          zcv(jk,jl,jkstar)=zcv(jk,jl,jkstar)+                          &
     &                      zmf*spvor(jl,inm)*spvor(jk,inm)
          zcq(jk,jl,jkstar)=zcq(jk,jl,jkstar)+                          &
     &                      zmf*spq(jl,inm)*spq(jk,inm)
          zcqbpb(jk,jl,jkstar)=zcqbpb(jk,jl,jkstar)+                    &
     &                      zmf*zqbpb(jl,inm)*zqbpb(jk,inm)
          zcqbdivu(jk,jl,jkstar)=zcqbdivu(jk,jl,jkstar)+                &
     &                      zmf*zqbdivu(jl,inm)*zqbdivu(jk,inm)
          zcqbtpsu(jk,jl,jkstar)=zcqbtpsu(jk,jl,jkstar)+                &
     &                      zmf*zqbtpsu(jl,inm)*zqbtpsu(jk,inm)
          zcd(jk,jl,jkstar)=zcd(jk,jl,jkstar)+                          &
     &                      zmf*spdiv(jl,inm)*spdiv(jk,inm)
          zct(jk,jl,jkstar)=zct(jk,jl,jkstar)+                          &
     &                      zmf*spt(jl,inm)*spt(jk,inm)
          zctbpb(jk,jl,jkstar)=zctbpb(jk,jl,jkstar)+                    &
     &                      zmf*ztbpb(jl,inm)*ztbpb(jk,inm)
          zctbdivu(jk,jl,jkstar)=zctbdivu(jk,jl,jkstar)+                &
     &                      zmf*ztbdivu(jl,inm)*ztbdivu(jk,inm)
                      enddo
                    enddo
                    do jl=1,nflev
                      zct(jl,nflev+1,jkstar)=                           &
     &                  zct(jl,nflev+1,jkstar)+                         &
     &                  zmf*spsp(inm)*spt(jl,inm)
                      zctbpb(jl,nflev+1,jkstar)=                        &
     &                  zctbpb(jl,nflev+1,jkstar)+                      &
     &                  zmf*zspbpb(inm)*ztbpb(jl,inm)
                      zctbdivu(jl,nflev+1,jkstar)=                      &
     &                  zctbdivu(jl,nflev+1,jkstar)+                    &
     &                  zmf*zspbdivu(inm)*ztbdivu(jl,inm)
                    enddo
                    zct(nflev+1,nflev+1,jkstar)=                        &
     &                zct(nflev+1,nflev+1,jkstar)+                      &
     &                zmf*spsp(inm)*spsp(inm)
                    zctbpb(nflev+1,nflev+1,jkstar)=                     &
     &                zctbpb(nflev+1,nflev+1,jkstar)+                   &
     &                zmf*zspbpb(inm)*zspbpb(inm)
                    zctbdivu(nflev+1,nflev+1,jkstar)=                   &
     &                zctbdivu(nflev+1,nflev+1,jkstar)+                 &
     &                zmf*zspbdivu(inm)*zspbdivu(inm)

!               --- Covariances of unbalanced variables ---
                 if (ldbal) then
                    do jl=1,nflev
                      do jk=1,jl
          zcqu(jl,jk,jkstar)=zcqu(jl,jk,jkstar)+                        &
     &                       zmf*zqu(jl,inm)*zqu(jk,inm)
          zcdu(jl,jk,jkstar)=zcdu(jl,jk,jkstar)+                        &
     &                       zmf*zdivu(jl,inm)*zdivu(jk,inm)
          zctu(jl,jk,jkstar)=zctu(jl,jk,jkstar)+                        &
     &                       zmf*ztu(jl,inm)*ztu(jk,inm)
                      enddo
                    zctu(nflev+1,jl,jkstar)=                            &
     &                zctu(nflev+1,jl,jkstar)+                          &
     &                zmf*zspu(inm)*ztu(jl,inm)
                    enddo
                  zctu(nflev+1,nflev+1,jkstar)=                         &
     &              zctu(nflev+1,nflev+1,jkstar)+                       &
     &              zmf*zspu(inm)*zspu(inm)
                  endif
              endif
             ENDIF
            enddo
          enddo

        enddo loopstar
      enddo loopcov


!                      3.bis Contribution of each kstar to the total
!                            variance or covariance

! Integrating along jkstar-"elementary disks"
! NB:2*pppi*jkstar/(zink(jkstar)/4.)=8*jkstar*pppi/zink(jkstar)
! (be careful with the calculation of zink(jkstar))


! Case jkstar=0: dS=pppi/4.
       zfact=(REAL(nmsmax,KIND=JPRB)/REAL(nsmax,KIND=JPRB))*pppi/zink(0)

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

! Case jkstar between 1 and nsmax-1: dS=2*pppi*jkstar.

       do jkstar=1,nsmax-1

          zfact=(REAL(nmsmax,KIND=JPRB)/REAL(nsmax,KIND=JPRB))*         &
     &           8.0_JPRB*REAL(jkstar,KIND=JPRB)*pppi/zink(jkstar)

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

! Case jkstar=nsmax: dS=pppi*(nsmax-1./4.).

       zfact=(REAL(nmsmax,KIND=JPRB)/REAL(nsmax,KIND=JPRB))*            &
     &        4.0_JPRB*(REAL(nsmax,KIND=JPRB)-                          &
     &        1.0_JPRB/4.0_JPRB)*pppi/zink(nsmax)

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

!
!                      3.5 Symmetrize covariances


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
!
!           4. Diagnostic of NMC variances and balance performance
!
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
      zvarps=sum(zct(nflev+1,nflev+1,0:nsmax))*1000000.0_JPRB
      zvarpsu=sum(zctu(nflev+1,nflev+1,0:nsmax))*1000000.0_JPRB
      print*,'total std dev : vor,q=',                                  &
     &         sqrt(sum(zvarv(:))),sqrt(sum(zvarq(:)))
      print*,'total std dev : div,T,ps=',                               &
     &         sqrt(sum(zvard(:))),sqrt(sum(zvart(:))),sqrt(zvarps)
      print*,'global std dev : qu=',                                    &
     &         sqrt(sum(zvarqu(:)))
      print*,'global std dev : divu,Tu,psu=',                           &
     &         sqrt(sum(zvardu(:))),sqrt(sum(zvartu(:))),sqrt(zvarpsu)
      print*,'total unexplained var ratio q=',                          &
     &         sum(zvarqu(:))/(sum(zvarq(:)+tiny(zzz)))
      print*,'total unexplained var ratio div=',                        &
     &         sum(zvardu(:))/(sum(zvard(:)+tiny(zzz)))
      print*,'total unexplained var ratio   T=',                        &
     &         sum(zvartu(:))/(sum(zvart(:)+tiny(zzz)))
      print*,'total unexplained var ratio  ps=',                        &
     &         zvarpsu/(zvarps+tiny(zzz))
      print*,' total variance profiles :'
      print*,'       Vor          Q          Qu  '//                    &
     &       '    Div          Divu  '//                                &
     &       '    T          Tu  '
      do jl=1,nflev
        print*,'(i3.3,7(1x,g10.4))',jl,zvarv(jl),zvarq(jl),             &
     &         zvarqu(jl),zvard(jl),                                    &
     &         zvardu(jl),zvart(jl),zvartu(jl)
      enddo
      print*,' vertical distribution of unexplained var ratio :'
      print*,'   Qu/Q           Divu/Div        Tu/T   '
      do jl=1,nflev
        print*,'(i3.3,3(1x,g11.4))',jl,zvarqu(jl)/(zvarq(jl)+tiny(zzz)),&
     &                             zvardu(jl)/(zvard(jl)+tiny(zzz)),    &
     &                             zvartu(jl)/(zvart(jl)+tiny(zzz))
      enddo


!
!           4.5 Print ratio of explained variance
!               that can be superposed to the corresponding
!               profile of the learning file
!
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

!
!           4.75 Calculate and print ratio of explained variance
!                by different predictors as a function of logarithmic
!                total wave number
!
      do jlog=0,jlogmax
        zk=exp(jlog/10.0_JPRB)
        ik=int(zk)
        if (ik.lt.nsmax) then
          do jj=1,nflev
            ratiologqbpb(jj,jlog)=                                      &
     &   (ik+1-zk) * zcqbpb(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz)) +   &
     &     (zk-ik) * zcqbpb(jj,jj,ik+1)/(zcq(jj,jj,ik+1)+tiny(zzz))
            ratiologqbdivu(jj,jlog)=                                    &
     &   (ik+1-zk) * zcqbdivu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz)) + &
     &     (zk-ik) * zcqbdivu(jj,jj,ik+1)/(zcq(jj,jj,ik+1)+tiny(zzz))
            ratiologqbtpsu(jj,jlog)=                                    &
     &   (ik+1-zk) * zcqbtpsu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz)) + &
     &     (zk-ik) * zcqbtpsu(jj,jj,ik+1)/(zcq(jj,jj,ik+1)+tiny(zzz))
          enddo
          do jj=1,nflev+1
            ratiologtbpb(jj,jlog)=                                      &
     &   (ik+1-zk) * zctbpb(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz)) +   &
     &     (zk-ik) * zctbpb(jj,jj,ik+1)/(zct(jj,jj,ik+1)+tiny(zzz))
            ratiologtbdivu(jj,jlog)=                                    &
     &   (ik+1-zk) * zctbdivu(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz)) + &
     &     (zk-ik) * zctbdivu(jj,jj,ik+1)/(zct(jj,jj,ik+1)+tiny(zzz))
          enddo
        else
          do jj=1,nflev
            ratiologqbpb(jj,jlog)=                                      &
     &                   zcqbpb(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz))
            ratiologqbdivu(jj,jlog)=                                    &
     &                 zcqbdivu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz))
            ratiologqbtpsu(jj,jlog)=                                    &
     &                 zcqbtpsu(jj,jj,ik  )/(zcq(jj,jj,ik  )+tiny(zzz))
          enddo
          do jj=1,nflev+1
            ratiologtbpb(jj,jlog)=                                      &
     &                   zctbpb(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz))
            ratiologtbdivu(jj,jlog)=                                    &
     &                 zctbdivu(jj,jj,ik  )/(zct(jj,jj,ik  )+tiny(zzz))
          enddo
        endif
      enddo

!
      print*,'calcov:   write ratio of q variance explained by Pb'
      open(27,file='explq_pb.xy')
      write(27,*) jlogmax+1,nflev,ppL/4.0_JPRB,1,                       &
     &           ppL/(4.*exp(jlogmax/10.0_JPRB)),nflev
      write(27,*) ' ''log wavenumber n'',''model level'', ',            &
     &               ' ''Ratio of q var explained by Pb'' '
      do jj=1,nflev
        write(27,*) (ratiologqbpb(jj,jlog)                              &
     &                  ,jlog=0,jlogmax)
      enddo
      close(27)
!
      print*,'calcov:   write ratio of q variance explained by divu'
      open(27,file='explq_divu.xy')
      write(27,*) jlogmax+1,nflev,ppL/4.0_JPRB,1,                       &
     &           ppL/(4.0_JPRB*exp(jlogmax/10.0_JPRB)),nflev
      write(27,*) ' ''wavenumber n'',''model level'', ',                &
     &               ' ''Ratio of q var explained by divu'' '
      do jj=1,nflev
        write(27,*) (ratiologqbdivu(jj,jlog)                            &
     &                  ,jlog=0,jlogmax)
      enddo
      close(27)
!
      print*,'calcov:   write ratio of q variance explained by tpsu'
      open(27,file='explq_tpsu.xy')
      write(27,*) jlogmax+1,nflev,ppL/4.0_JPRB,1,                       &
     &           ppL/(4.0_JPRB*exp(jlogmax/10.0_JPRB)),nflev
      write(27,*) ' ''wavenumber n'',''model level'', ',                &
     &               ' ''Ratio of q var explained by Tu'' '
      do jj=1,nflev
        write(27,*) (ratiologqbtpsu(jj,jlog)                            &
     &                  ,jlog=0,jlogmax)
      enddo
      close(27)
!
      print*,'calcov:   write mean spectral pofiles of ratios of',      &
     &       ' q variance explained by different predictors'
      open(27,file='explq_wave.y')
      write(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
      write(27,*) ' '' '' '
      do jlog=0,jlogmax
        write(27,*) ppL/(4.0_JPRB*exp(jlog/10.0_JPRB)),                 &
     &                   (sum(ratiologqbpb  (:,jlog))+                  &
     &                    sum(ratiologqbdivu(:,jlog))+                  &
     &                    sum(ratiologqbtpsu(:,jlog)))/nflev,           &
     &                    sum(ratiologqbpb  (:,jlog)) /nflev,           &
     &                    sum(ratiologqbdivu(:,jlog)) /nflev,           &
     &                    sum(ratiologqbtpsu(:,jlog)) /nflev
      enddo
      close(27)
!
      print*,'calcov:   write mean vertical pofiles of ratios of',      &
     &       ' q variance explained by different predictors'
      open(27,file='explq_lev.y')
      write(27,*) ' ''q - Model level'',''Ratios'' '
      write(27,*) ' '' '' '
      do jj=1,nflev
        write(27,*)   jj,(sum(zcqbpb  (jj,jj,:))+                       &
     &                    sum(zcqbdivu(jj,jj,:))+                       &
     &                    sum(zcqbtpsu(jj,jj,:)))/sum(zcq(jj,jj,:)),    &
     &                    sum(zcqbpb  (jj,jj,:)) /sum(zcq(jj,jj,:)),    &
     &                    sum(zcqbdivu(jj,jj,:)) /sum(zcq(jj,jj,:)),    &
     &                    sum(zcqbtpsu(jj,jj,:)) /sum(zcq(jj,jj,:))
      enddo
      close(27)
!c
      print*,'calcov:   write ratio of tps variance explained by Pb'
      open(27,file='expltps_pb.xy')
      write(27,*) jlogmax+1,nflev+1,ppL/4.0_JPRB,1,                     &
     &           ppL/(4.0_JPRB*exp(jlogmax/10.0_JPRB)),nflev+1
      write(27,*) ' ''wavenumber n'',''model level'', ',                &
     &               ' ''Ratio of T var explained by Pb'' '
      do jj=1,nflev+1
        write(27,*) (ratiologtbpb(jj,jlog)                              &
     &                  ,jlog=0,jlogmax)
      enddo
      close(27)
!
      print*,'calcov:   write ratio of tps variance explained by divu'
      open(27,file='expltps_divu.xy')
      write(27,*) jlogmax+1,nflev+1,ppL/4.0_JPRB,1,                     &
     &           ppL/(4.0_JPRB*exp(jlogmax/10.0_JPRB)),nflev+1
      write(27,*) ' ''wavenumber n'',''model level'', ',                &
     &               ' ''Ratio of T var explained by divu'' '
      do jj=1,nflev+1
        write(27,*) (ratiologtbdivu(jj,jlog)                            &
     &                  ,jlog=0,jlogmax)
      enddo
      close(27)

!
      print*,'calcov:   write mean spectral pofiles of ratios of',      &
     &       ' t variance explained by different predictors'
      open(27,file='explt_wave.y')
      write(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
      write(27,*) ' '' '' '
      do jlog=0,jlogmax
        write(27,*) ppL/(4.0_JPRB*exp(jlog/10.0_JPRB)),                 &
     &                   (sum(ratiologtbpb  (1:nflev,jlog))+            &
     &                    sum(ratiologtbdivu(1:nflev,jlog)))/nflev,     &
     &                    sum(ratiologtbpb  (1:nflev,jlog)) /nflev,     &
     &                    sum(ratiologtbdivu(1:nflev,jlog)) /nflev
      enddo
      close(27)
!
      print*,'calcov:   write mean spectral pofiles of ratios of',      &
     &       ' ps variance explained by different predictors'
      open(27,file='explps_wave.y')
      write(27,*) ' '' Horizontal scale (km) '',''Ratios'' '
      write(27,*) ' '' '' '
      do jlog=0,jlogmax
        write(27,*) ppL/(4.0_JPRB*exp(jlog/10.0_JPRB)),                 &
     &                    ratiologtbpb(nflev+1,jlog),                   &
     &                    ratiologtbdivu(nflev+1,jlog)
      enddo
      close(27)
      print*,'calcov:   write mean vertical pofiles of ratios of',      &
     &       ' T variance explained by different predictors'
      open(27,file='explt_lev.y')
      write(27,*) ' ''T - Model level'',''Ratios'' '
      write(27,*) ' '' '' '
      do jj=1,nflev
        write(27,*)   jj,(sum(zctbpb  (jj,jj,:))+                       &
     &                    sum(zctbdivu(jj,jj,:)))/sum(zct(jj,jj,:)),    &
     &                    sum(zctbpb  (jj,jj,:)) /sum(zct(jj,jj,:)),    &
     &                    sum(zctbdivu(jj,jj,:)) /sum(zct(jj,jj,:))
      enddo
      close(27)

!
!           5. Write out covariance files
!

        call wgsacov(zcv,zcd,zct,zcq,nflev,nsmax,nmsmax,                &
     &                   outcvt,'nonsep93',                             &
     &                   elon1,elat1,elon2,elat2,elon0,elat0,           &
     &                   ndgl,ndlon,ndgux,ndlux,ncases)

      if (ldbal) then
        call wgsacov(zcv,zcdu,zctu,zcqu,nflev,nsmax,nmsmax,             &
     &                   outcvu,'ALADIN98',                             &
     &                   elon1,elat1,elon2,elat2,elon0,elat0,           &
     &                   ndgl,ndlon,ndgux,ndlux,ncases)

      endif

!
      print*,'calcov: end'
      return
      ENDSUBROUTINE CALCOV


!-------------------------------------------------------------------
!     #########################################################
      subroutine balstat(nflev,nsmax,nmsmax,nesm0,ncpl4m,nspec2,        &
     &     pvor,pdiv,pt,psp,pq,                                         &
     &     pqb,pdivb,ptb,pspb,                                          &
     &     pqbpb,pqbdivu,pqbtpsu,ptbpb,ptbdivu,pspbpb,pspbdivu,         &
     &     fact1,sq,sdiv,stps)
!     #########################################################
!
!         statistical balance,      vor->P   (diagonal matrix for each m
!                      then           P->divb(vertical matrix for each j
!                      then      P,divu->Tb  (vertical matrix for each j
!                      then P,divu,Tpsu->qb  (vertical matrix for each j
!     Input :
!        pvor,pdiv                     vorticity,divergence
!        pq                            humidity
!        fact1(nspec2)                 balance coefficient
!        sdiv(nflev,nflev,0:nsmax)     balance matrices
!        stps(nflev+1,2*nflev,0:nsmax) balance matrices
!        sq(nflev,3*nflev+1,0:nsmax)   balance matrices
!        pqb,pdivb,ptb,pspb            balanced q,div,T,lnps
!        pqbpb,pqbdivu,pqbtpsu         different parts of pqb
!        ptbpb,ptbdivu                 different parts of ptb
!        pspbpb,pspbdivu               different parts of pspb
!
!       Author : J. Derber ECMWF Oct 96
!       F. Bouttier, Oct 96 : cleaned
!       F. Bouttier, May 97 : added ozone
!       L. Berre   , Jan 98 : adapted to bi-Fourier ALADIN, added humidi
!                             and the different balanced parts
!       T. Montmerle, L. Berre, may 2011: some cleaning
!     ----------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NMSMAX
      INTEGER(KIND=JPIM) :: NSPEC2
      REAL(KIND=JPRB) :: pvor(nflev,nspec2)
      REAL(KIND=JPRB) :: pdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: pq(nflev,nspec2)
      REAL(KIND=JPRB) :: pt(nflev,nspec2)
      REAL(KIND=JPRB) :: psp(nspec2)
!
      REAL(KIND=JPRB) :: pdivb(nflev,nspec2)
      REAL(KIND=JPRB) :: pqb(nflev,nspec2)
      REAL(KIND=JPRB) :: ptb(nflev,nspec2)
      REAL(KIND=JPRB) :: pspb(nspec2)
      REAL(KIND=JPRB) :: pqbpb(nflev,nspec2)
      REAL(KIND=JPRB) :: ptbpb(nflev,nspec2)
      REAL(KIND=JPRB) :: pspbpb(nspec2)
      REAL(KIND=JPRB) :: pqbdivu(nflev,nspec2)
      REAL(KIND=JPRB) :: ptbdivu(nflev,nspec2)
      REAL(KIND=JPRB) :: pqbtpsu(nflev,nspec2)
      REAL(KIND=JPRB) :: pspbdivu(nspec2)
!
      REAL(KIND=JPRB) :: zpb(nflev,nspec2)
      REAL(KIND=JPRB) :: zqu(nflev)
      REAL(KIND=JPRB) :: zdivu(nflev)
      REAL(KIND=JPRB) :: ztu(nflev)
      REAL(KIND=JPRB) :: zspu
      REAL(KIND=JPRB) :: fact1(nspec2)
      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev,0:nsmax)
      REAL(KIND=JPRB) :: sq(nflev,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
      INTEGER(KIND=JPIM) :: nesm0(0:nmsmax)
      INTEGER(KIND=JPIM) :: ncpl4m(0:nmsmax)
      INTEGER(KIND=JPIM) :: IN,INM,JKSTAR,JM,JN
      REAL(KIND=JPRB) :: ZKSTAR
!------------------------------------------------------------
      print*,'====> BALSTAT'
!
!            1. Vort->Pb diagonal balance
!
      mloop : do jm=0,nmsmax
       do jn=0,ncpl4m(jm)-1
         inm=nesm0(jm)+jn
         zpb(:,inm)=fact1(inm)*pvor(:,inm)
       enddo
      enddo mloop

!
!           2. Pb,div->divb  and
!              Pb,T,divu->Tb,psb  vertical balance
!              Pb,q,divu,Tpsu->qb vertical balance
!

      do jm=0,nmsmax
       do jn=0,ncpl4m(jm)-1
         inm=nesm0(jm)+jn
         in=int(jn/4)
         zkstar=REAL(nsmax,KIND=JPRB)*sqrt((REAL(in,KIND=JPRB)/         &
     &          REAL(nsmax,KIND=JPRB))**2 +                             &
     &         (REAL(jm,KIND=JPRB)/REAL(nmsmax,KIND=JPRB))**2 )
         jkstar=int(zkstar)

         if (( jkstar.lt.nsmax ).and.( jkstar.ne.0 )) then

           pdivb(:,inm)=                                                &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         matmul(sdiv(:,:,jkstar  ),zpb(:,inm))+                   &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         matmul(sdiv(:,:,jkstar+1),zpb(:,inm))
           zdivu(:)=pdiv(:,inm)-pdivb(:,inm)
!
           ptbpb(:,inm)=                                                &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         matmul(stps(1:nflev,1:nflev,jkstar  ),zpb(:,inm))+       &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         matmul(stps(1:nflev,1:nflev,jkstar+1),zpb(:,inm))
           ptbdivu(:,inm)=                                              &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         matmul(stps(1:nflev,nflev+1:2*nflev,jkstar  ),zdivu(:))+ &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         matmul(stps(1:nflev,nflev+1:2*nflev,jkstar+1),zdivu(:))

           ptb(:,inm)=ptbpb(:,inm)+ptbdivu(:,inm)
           ztu(:)=pt(:,inm)-ptb(:,inm)
!
           pspbpb(inm)=                                                 &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         sum(stps(nflev+1,1:nflev,jkstar  )*zpb(:,inm))+          &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         sum(stps(nflev+1,1:nflev,jkstar+1)*zpb(:,inm))
           pspbdivu(inm)=                                               &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         sum(stps(nflev+1,nflev+1:2*nflev,jkstar  )*zdivu(:))+    &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         sum(stps(nflev+1,nflev+1:2*nflev,jkstar+1)*zdivu(:))
           pspb(inm)=pspbpb(inm)+pspbdivu(inm)
           zspu=psp(inm)-pspb(inm)
!
           pqbpb(:,inm)=                                                &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         matmul(sq(:,1:nflev,jkstar  ),zpb(:,inm))+               &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         matmul(sq(:,1:nflev,jkstar+1),zpb(:,inm))
           pqbdivu(:,inm)=                                              &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         matmul(sq(:,nflev+1:2*nflev,jkstar  ),zdivu(:))+         &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         matmul(sq(:,nflev+1:2*nflev,jkstar+1),zdivu(:))
           pqbtpsu(:,inm)=                                              &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &         matmul(sq(:,2*nflev+1:3*nflev,jkstar  ),ztu(:))+         &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &         matmul(sq(:,2*nflev+1:3*nflev,jkstar+1),ztu(:))+         &
     &        (REAL(jkstar,KIND=JPRB)+1.0_JPRB-zkstar)*                 &
     &                sq(:,3*nflev+1,jkstar  )*zspu+                    &
     &        (zkstar-REAL(jkstar,KIND=JPRB))*                          &
     &                sq(:,3*nflev+1,jkstar+1)*zspu
           pqb(:,inm)=pqbpb(:,inm)+pqbdivu(:,inm)+pqbtpsu(:,inm)
           zqu(:)=pq(:,inm)-pqb(:,inm)
!
         else

           pdivb(:,inm)=                                                &
     &         matmul(sdiv(:,:,jkstar),zpb(:,inm))
           zdivu(:)=pdiv(:,inm)-pdivb(:,inm)
!
           ptbpb(:,inm)=                                                &
     &         matmul(stps(1:nflev,1:nflev,jkstar),zpb(:,inm))
           ptbdivu(:,inm)=                                              &
     &         matmul(stps(1:nflev,nflev+1:2*nflev,jkstar),zdivu(:))
           ptb(:,inm)=ptbpb(:,inm)+ptbdivu(:,inm)
           ztu(:)=pt(:,inm)-ptb(:,inm)
!
           pspbpb(inm)=                                                 &
     &         sum(stps(nflev+1,1:nflev,jkstar)*zpb(:,inm))
           pspbdivu(inm)=                                               &
     &         sum(stps(nflev+1,nflev+1:2*nflev,jkstar)*zdivu(:))
           pspb(inm)=pspbpb(inm)+pspbdivu(inm)
           zspu=psp(inm)-pspb(inm)
!
           pqbpb(:,inm)=                                                &
     &         matmul(sq(:,        1:  nflev,jkstar),zpb(:,inm))
           pqbdivu(:,inm)=                                              &
     &         matmul(sq(:,  nflev+1:2*nflev,jkstar),zdivu(:))
           pqbtpsu(:,inm)=                                              &
     &         matmul(sq(:,2*nflev+1:3*nflev,jkstar),ztu(:))+           &
     &                sq(:,3*nflev+1,jkstar)*zspu
           pqb(:,inm)=pqbpb(:,inm)+pqbdivu(:,inm)+pqbtpsu(:,inm)
           zqu(:)=pq(:,inm)-pqb(:,inm)

         endif
        enddo
      enddo

      print*,'balstat: end'
      return

      ENDSUBROUTINE BALSTAT
!-----------------------------------------------------------------------
!     ##################################################
      subroutine suspec(nflev,nsmax,nspec2                              &
     &                  ,pspvor,pspdiv,pspt,pspq,pspsp                  &
     &                  ,pspub,pspvb,kcase)
!     ##################################################
!
!     Purpose : Initialize the spectral fields of forecast differences
!               from a GRIB file.
!                                      F. Bouttier  ECMWF Oct 1996
!       modified 98-04-08 C. Fischer  : add Aladin mean wind
!     11-05-03 T. Montmerle and L. Berre: some cleaning
!     -------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM),PARAMETER :: jpverb=1
      INTEGER(KIND=JPIM),PARAMETER :: jbpw=4
      INTEGER(KIND=JPIM) :: NFLEV
      INTEGER(KIND=JPIM) :: NSMAX
      INTEGER(KIND=JPIM) :: NSPEC2
      REAL(KIND=JPRB) :: pspvor(nflev,nspec2)
      REAL(KIND=JPRB) :: pspdiv(nflev,nspec2)
      REAL(KIND=JPRB) :: pspt  (nflev,nspec2)
      REAL(KIND=JPRB) :: pspq  (nflev,nspec2)
      REAL(KIND=JPRB) :: pspsp (nspec2)
      REAL(KIND=JPRB) :: pspub(nflev)
      REAL(KIND=JPRB) :: pspvb(nflev)
      REAL(KIND=JPRB) :: zzspub(nflev,nspec2)
      REAL(KIND=JPRB) :: zzspvb(nflev,nspec2)
      INTEGER(KIND=JPIM) :: kcase
      CHARACTER(LEN=10) :: clfile
      INTEGER(KIND=JPIM) :: ilun,iret
      INTEGER(KIND=JPIM) :: isec0(2),isec1(512)
      INTEGER(KIND=JPIM) :: isec2(1024),isec3(2),isec4(512)
      REAL(KIND=JPRB) :: zsec2(512),zsec3(2)
      INTEGER(KIND=JPIM), allocatable :: igrib(:)
      REAL(KIND=JPRB),ALLOCATABLE :: zsec4(:),zspx(:)
      INTEGER(KIND=JPIM) :: ILEVEL,ILEVTY,ILONS
      INTEGER(KIND=JPIM) :: IPARAM,IREPRM,ITRUNC,IWORD
      INTEGER(KIND=JPIM) :: JFLD,JLEV
!------------------------------------------------------------------
      if(jpverb>1) print*,'====> SUSPEC: reading of the spectral fields'
!
!         0. allocate big arrays
!
      allocate (igrib(nspec2))
      allocate (zsec4(nspec2))
      allocate (zspx(nspec2))
!
!         1. Open file according to day index
!
      if(kcase>999) call abor1(' Error - number of cases too large')
      write(clfile,fmt='(''ensdiff'',i3.3)') kcase
      if (jpverb>1) print*,' suspec - opening file ',clfile
      call pbopen(ilun,clfile,'r',iret)
      if(iret/=0) print*,' ERROR - pbopen failed, retcode=',iret
      if(iret/=0) call abor1(' ERROR - pbopen failed')
!
!         2. Read and decode fields as they come
!
      loopfield : do jfld=1,10000
        call pbgrib(ilun,igrib,nspec2*jbpw,ilons,iret)
        if (iret==-1) exit loopfield
        if (iret==-2) call abor1('Error pbgrib:cant handle this file')
        if (iret==-3) call abor1('Error pbgrib:work array too small')
        call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,          &
     &         zsec4,nspec2,igrib,ilons,iword,'D',iret)
        if (iret>0) call abor1('Error in gribex decoding')
        iparam=isec1(6)
        ilevty=isec1(7)
        ilevel=isec1(8)
        ireprm=isec2(6)
        itrunc=isec2(2)
        if(jpverb>1)                                                    &
     &    print*,' read date=',isec1(10)*10000+isec1(11)*100+isec1(12), &
     &       ' par=',isec1(6),' lev=',isec1(8),' res=',isec2(2)
        if(itrunc/=nsmax) call abor1('ERROR - File resolution mismatch')
        if(ilevel>nflev) call abor1('ERROR - File level out of range')
!
!           2. load arrays, IFS-style
!
        zspx(:)=zsec4(:)
        if(iparam==138) pspvor(ilevel,:)=zspx(:)
        if(iparam==155) pspdiv(ilevel,:)=zspx(:)
        if(iparam==130)   pspt  (ilevel,:)=zspx(:)
        if(iparam==133)   pspq  (ilevel,:)=zspx(:)
        if(iparam==152)  pspsp (:)=zspx(:)
        if(iparam==131)  zzspub(ilevel,:)=zspx(:)
        if(iparam==132)  zzspvb(ilevel,:)=zspx(:)
      enddo loopfield
!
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
      ENDSUBROUTINE SUSPEC
!----------------------------------------------------------------------
!     ################################################################
      subroutine wgsabal(fact1,sq,stps,sdiv,nflev,nsmax,nmsmax,nspec2,  &
     &                   cdfic,elon1,elat1,elon2,elat2,elon0,elat0,     &
     &                   ndgl,ndlon,ndgux,ndlux,jpdays)
!     ################################################################
!
!         Write a GSA file with the balance linear regression coeffs
!       for stabal96 Jb formulation :
!              fact1 = vor->vor horizontal diagonal
!              sdiv = n-set of      divu->divb      vertical operators.
!              stps = n-set of        Pb->(T,lnps)b vertical operators,
!                 and n-set of      divu->(T,lnps)b vertical operators.
!              sq   = n-set of        Pb->qb        vertical operators,
!                     n-set of      divu->qb        vertical operators,
!                 and n-set of (T,lnps)u->qb        vertical operators.
!
!                                    F. Bouttier ECMWF Oct 96
!                                    L. Berre    ECMWF Mar 98: add humid
!

!      character*40 cdfic
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: NSPEC2
      REAL(KIND=JPRB) :: elon1
      REAL(KIND=JPRB) :: elat1
      REAL(KIND=JPRB) :: elon2
      REAL(KIND=JPRB) :: elat2
      REAL(KIND=JPRB) :: elon0
      REAL(KIND=JPRB) :: elat0
      INTEGER(KIND=JPIM) :: nmsmax
      INTEGER(KIND=JPIM) :: nsmax
      INTEGER(KIND=JPIM) :: ndgl
      INTEGER(KIND=JPIM) :: ndlon
      INTEGER(KIND=JPIM) :: ndgux
      INTEGER(KIND=JPIM) :: ndlux
      INTEGER(KIND=JPIM) :: nflev
      INTEGER(KIND=JPIM) :: jpdays

      INTEGER(KIND=JPIM),PARAMETER :: jplun=67
      REAL(KIND=JPRB) :: fact1(nspec2)
      REAL(KIND=JPRB) :: sq(nflev  ,3*nflev+1,0:nsmax)
      REAL(KIND=JPRB) :: stps(nflev+1,2*nflev  ,0:nsmax)
      REAL(KIND=JPRB) :: sdiv(nflev,nflev,0:nsmax)
      CHARACTER(LEN=*) :: cdfic
      CHARACTER(LEN=10) :: clid
      CHARACTER(LEN=70) :: clcom
      REAL(KIND=JPRB) :: zpres(nflev+1)
      INTEGER(KIND=JPIM) :: JJ,JK,JN
!     ----------------------------------------------------------------
      print*,'====> WGSABAL'

      do jj=1,nflev+1
        zpres(jj)=REAL(jj,KIND=JPRB)
      enddo
!
!
!      Write GSA file header
!
      print*,'wgsabal: Writing out balance operators on GSA file ',cdfic
      open(jplun,file=cdfic,form='unformatted')

      clid='ALADIN98'
      print*,' ID=',clid
      write(jplun) clid

      clcom=' Balanced statistcs for a LAM, after L. Berre 1998'
      print*,'Comment=',clcom
      write(jplun) clcom

!        WMO centre, YYMMDD date, HHMMSS time, INBSET
!        centre=98->ECMWF
!        centre=85->Meteo-France
      write(jplun) 85,20050201,120000,8
!
!       Write GSA set 1 : model geometry
!
      print*,'wgsabal: writing a set of model geometry'
!        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!                        0->model geometry
      write(jplun) 1,jpdays,0,1,0
!       IDIM1/2              IPAR1/2         ICOR1/2
!       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with
!                                            ordering, coord lists are e
      write(jplun) 1,13,50,0,0,0
      write(jplun)
      write(jplun)
!       GSA matrix : 1D matrix with the model geometry
      write(jplun) elon1,elat1,elon2,elat2,elon0,elat0,                 &
     &             ndgl,ndlon,ndgux,ndlux,nsmax,nmsmax,nflev,3141592
!
!       Write GSA set 2 : fact1
!
      print*,' writing a set of (1) Pb/vor spectral diagonal ',         &
     &       'at T',nsmax,' (nspec2=',nspec2,')'
!        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!        4->horiz balance         4->subdiags    1->diag offset
      write(jplun) 2,jpdays,4,4,1
!       IDIM1/2              IPAR1/2         ICOR1/2
!       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with
!                                            ordering, coord lists are e
      write(jplun) 1,nspec2,15,4,0,3
      write(jplun)
      write(jplun)
!       GSA matrix : fact1=over the diagonal
      write(jplun) REAL(1,KIND=JPRB)
      write(jplun) (fact1(jj),jj=1,nspec2),3141592
!
!      Write GSA set 3 : sdiv
!
      print*,' writing a set of vert divb/Pb balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!       nflev/nflev->vert operators  11/15->divb/Pb  2/2->press levels
      write(jplun) nflev,nflev,11,15,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((sdiv(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
      enddo
!
!      Write GSA set 4 : stps, Tpsb<-Pb part
!
      print*,' writing a set of vert Tpsb/Pb balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev+1/nflev->vert operators  13/15->TPsb/Pb   1/1->press levels
      write(jplun) nflev+1,nflev,13,15,1,1
      write(jplun) (zpres(jj),jj=1,nflev+1)
      write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((stps(jj,jk,jn),jk=1,nflev),jj=1,nflev+1),        &
     &                3141592
      enddo
!
!      Write GSA set 5 : stps, Tpsb<-divu part
!
      print*,' writing a set of vert Tpsb/divu bal blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,            ILENDEF
!                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev+1/nflev->vert operators  13/12->TPsb/divu 1/1->press levels
      write(jplun) nflev+1,nflev,13,12,1,1
      write(jplun) (zpres(jj),jj=1,nflev+1)
      write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((stps(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev+1),  &
     &                3141592
      enddo


!
!      Write GSA set 6 : sq, qb<-Pb part
!
      print*,' writing a set of vert qb/Pb balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert operators  16/15->qb/Pb   1/1->press levels
      write(jplun) nflev,nflev,16,15,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((sq(jj,jk,jn),jk=1,nflev),jj=1,nflev),            &
     &                3141592
      enddo

!
!      Write GSA set 7 : sq, qb<-divu part
!
      print*,' writing a set of vert qb/divu balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert operators  16/12->qb/divu   1/1->press levels
      write(jplun) nflev,nflev,16,12,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((sq(jj,nflev+jk,jn),jk=1,nflev),jj=1,nflev),      &
     &                3141592
      enddo

!
!      Write GSA set 8 : sq, qb<-Tpsu part
!
      print*,' writing a set of vert qb/Tpsu balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
      write(jplun) nsmax+1,jpdays,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev+1->vert operators  16/14->qb/Tpsu   1/1->press levels
      write(jplun) nflev,nflev+1,16,14,1,1
      write(jplun) (zpres(jj),jj=1,nflev)
      write(jplun) (zpres(jj),jj=1,nflev+1)
!       GSA matrices, one per total wavenumber
      do jn=0,nsmax
        write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((sq(jj,2*nflev+jk,jn),jk=1,nflev+1),jj=1,nflev),  &
     &                3141592
      enddo


      close(jplun)
      print*,'wgsabal: GSA file written ok.'
      return
      ENDSUBROUTINE WGSABAL
!------------------------------------------------------------------
!     #######################################################
      subroutine wgsacov(pcv,pcd,pct,pcq,nflev,nsmax,nmsmax,            &
     &                   cdfic,cdtyp,                                   &
     &                   elon1,elat1,elon2,elat2,elon0,elat0,           &
     &                   ndgl,ndlon,ndgux,ndlux,jpdays)
!     #######################################################
!
!          Write sets of vertical covariances in STABAL96 or NONSEP93
!          style (depending on cdtyp argument)
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
       REAL(KIND=JPRB) :: elon1
       REAL(KIND=JPRB) :: elat1
       REAL(KIND=JPRB) :: elon2
       REAL(KIND=JPRB) :: elat2
       REAL(KIND=JPRB) :: elon0
       REAL(KIND=JPRB) :: elat0
       INTEGER(KIND=JPIM) :: nmsmax
       INTEGER(KIND=JPIM) :: nsmax
       INTEGER(KIND=JPIM) :: ndgl
       INTEGER(KIND=JPIM) :: ndlon
       INTEGER(KIND=JPIM) :: ndgux
       INTEGER(KIND=JPIM) :: ndlux
       INTEGER(KIND=JPIM) :: nflev
       INTEGER(KIND=JPIM) :: jpdays

       INTEGER(KIND=JPIM),PARAMETER :: jplun=67
       CHARACTER(LEN=*) :: cdfic
       CHARACTER(LEN=*) :: cdtyp
       REAL(KIND=JPRB) :: pcv(nflev,nflev,0:nsmax)
       REAL(KIND=JPRB) :: pcd(nflev,nflev,0:nsmax)
       REAL(KIND=JPRB) :: pcq(nflev,nflev,0:nsmax)
       REAL(KIND=JPRB) :: pct(nflev+1,nflev+1,0:nsmax)
       CHARACTER(LEN=10) :: clid
       CHARACTER(LEN=70) :: clcom
       REAL(KIND=JPRB) :: zpres(nflev+1)
       INTEGER(KIND=JPIM) :: JJ,JK,JN

      do jj=1,nflev+1
        zpres(jj)=REAL(jj,KIND=JPRB)
      enddo
!
!     ---------------------------------------------------------
      print*,'====> WGSACOV'
!
!           1. Write GSA file for Jb, ALADIN98 version
!
      if (cdtyp=='ALADIN98') then
!
!                Write GSA file header
!
        print*,'wgsacov: Writing out ALADIN98 vertical covariances ',   &
     &         'on GSA file ',cdfic
        open(jplun,file=cdfic,form='unformatted')

        clid='ALADIN98'
        print*,' ID=',clid
        write(jplun) clid

        clcom=' Balanced statistcs for a LAM, after L. Berre 1998'
        print*,' Comment=',clcom
        write(jplun) clcom

!        WMO centre, YYMMDD date, HHMMSS time, INBSET
!        centre=98->ECMWF
!        centre=85->Meteo-France
        write(jplun) 85,20050201,120000,5
!
!       Write GSA set 1 : model geometry
!
      print*,'wgsacov:  writing a set of model geometry'
!        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!                        0->model geometry
      write(jplun) 1,jpdays,0,1,0
!       IDIM1/2              IPAR1/2         ICOR1/2
!       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with
!                                            ordering, coord lists are e
      write(jplun) 1,13,50,0,0,0
      write(jplun)
      write(jplun)
!       GSA matrix : 1D matrix with the model geometry
      write(jplun) elon1,elat1,elon2,elat2,elon0,elat0,                 &
     &             ndgl,ndlon,ndgux,ndlux,nsmax,nmsmax,nflev,3141592
!
!                 Write GSA set 2 : cov vor
!
        print*,' writing a set of vert vor/vor covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!       nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
        write(jplun) nflev,nflev,4,4,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
          write(jplun) ((pcv(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
!
!                 Write GSA set 3 : cov divu
!
        print*,' writing a set of vert divu/divu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   12/12->divu/divu  1/1->press levels
        write(jplun) nflev,nflev,12,12,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
          write(jplun) ((pcd(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
!
!                 Write GSA set 4 : cov Tpsu
!
        print*,' writing a set of vert Tpsu/Tpsu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev+1/nflev+1->vert matrices   14/14->Tpsu/Tpsu  1/1->press lev
        write(jplun) nflev+1,nflev+1,14,14,1,1
        write(jplun) (zpres(jj),jj=1,nflev+1)
        write(jplun) (zpres(jj),jj=1,nflev+1)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((pct(jj,jk,jn),jk=1,nflev+1),jj=1,nflev+1),3141592
        enddo
!
!                  Write GSA set 5 : cov qu
!
        print*,' writing a set of vert qu/qu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   17/17->qu,qu          1/1->press le
        write(jplun) nflev,nflev,17,17,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
          write(jplun) ((pcq(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
!
        print*,'wgsacov: GSA file written ok.'
        close(jplun)
!
!     ---------------------------------------------------------
!
!              2. Write GSA file for Jb, NONSEP93 version
!
!          Note : only the first 2 sets are used by Jb.
!           the other one (NONSEP93) is left for diagnostic purposes, e.g.
!           to evaluate the unexplained variance in the multivariate formulation
!           or to evaluate auto-covariances of full variables.
!
      elseif (cdtyp=='nonsep93') then
!
!                Write GSA file header
!
        print*,'wgsacov: Writing out nonsep93 vertical covariances ',   &
     &         'on GSA file ',cdfic
        open(jplun,file=cdfic,form='unformatted')
        clid='NONSEP93'
        print*,' ID=',clid
        write(jplun) clid
        clcom='nonsep93 covariances redone by F.Bouttier, exp571'
        print*,' Comment=',clcom
        write(jplun) clcom
!        WMO centre, YYMMDD date, HHMMSS time, INBSET
!        centre=98->ECMWF
        write(jplun) 98,20050201,120000,4
!
!                 Write GSA set 1 : cov Tps
!
        print*,' writing a set of vert Tps/Tps total covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev+/nflev+->vert matrices   2/2->Tps/Tps      1/1->press level
        write(jplun) nflev+1,nflev+1,2,2,1,1
        write(jplun) (zpres(jj),jj=1,nflev+1)
        write(jplun) (zpres(jj),jj=1,nflev+1)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
        write(jplun) ((pct(jj,jk,jn),jk=1,nflev+1),jj=1,nflev+1),3141592
        enddo
!
!                  Write GSA set 2 : cov q
!
        print*,' writing a set of vert q/q covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   3/3->q,q          1/1->press levels
        write(jplun) nflev,nflev,3,3,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
          write(jplun) ((pcq(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
!
!                 Write GSA set 3 : cov vor
!
        print*,' writing a set of vert vor/vor covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!       nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
        write(jplun) nflev,nflev,4,4,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
          write(jplun) ((pcv(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
!
!                 Write GSA set 4 : cov div
!
        print*,' writing a set of vert divu/divu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
        write(jplun) nsmax+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   5/5->div/div  1/1->press levels
        write(jplun) nflev,nflev,5,5,1,1
        write(jplun) (zpres(jj),jj=1,nflev)
        write(jplun) (zpres(jj),jj=1,nflev)
!       GSA matrices, one per total wavenumber
        do jn=0,nsmax
          write(jplun) REAL(jn,KIND=JPRB)
          write(jplun) ((pcd(jj,jk,jn),jk=1,nflev),jj=1,nflev),3141592
        enddo
!
        print*,'wgsacov: GSA file written ok.'
        close(jplun)
!
      else
        call abor1('Error in wgsacov - unknown file configuration')
      endif
      return
      ENDSUBROUTINE WGSACOV
!------------------------------------------------------------------
