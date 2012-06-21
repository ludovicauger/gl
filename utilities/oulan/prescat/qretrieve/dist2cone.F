      subroutine dist2cone(Num_Ambigs,Wind_Speed,
     i     Max_Likelihood_Est,Rn,Ldist) 
!
!     PURPOSE:
!
!        Evaluates normalized distance to the cone
!        Rn = MLE/<MLE>
!
!     Author.
!
!          H. Hersbach    *ECMWF*       06/02/01
!
!     Modifications.
!
!          C. Payan      *Meteo France*   June 2004
!             modification pour DIAPASON
!
!     -----------------------------------------------------------------

      IMPLICIT NONE

c     Parameters
      integer nwvc, ms0
      parameter (nwvc=76, ms0=4 )
c     MaximumWINDs, and discretization in exp_mle table
      integer mwind,nspdmax
      parameter (mwind=4, nspdmax=100)
      real    dspd
      parameter (dspd=0.5)
c     Threshold values
      real A, y0, x0, thres, thres2, spd
      parameter (A=2./100., y0=4., x0=5., thres2=2.)
      integer isel


      real,    dimension(mwind,nwvc), intent(in) ::
     &              Wind_Speed, Max_Likelihood_Est

      integer, dimension(nwvc), intent(in) ::
     &              Num_Ambigs

      real,    dimension(nwvc),intent(out) :: Rn
      logical, dimension(nwvc),intent(out) :: Ldist
     
!     first           - switch used to read input file upon the first call
      logical :: first
      save :: first
      data first /.true./

      double precision, dimension(6,3) :: coef
      real, dimension(6) :: cin
      real, dimension(nwvc,0:nspdmax) :: exp_mle
      save :: exp_mle

      real    :: v
      integer :: iwvc,icoefnum,ispd,i,j

!     -----------------------------------------------------------------

      if (first) then
         print*,'opening mle_norm.dat'
         open(555,file='mle_norm.dat',form='unformatted',action='read')
         read(555)coef
         close(555)
         do j=1,3
            write(*,'(6E12.3)')(coef(i,j),i=1,6)
         enddo

         print*,'calculating exp_mle table'
         do iwvc=1,nwvc
            do icoefnum=1,6
               cin(icoefnum)=
     &         coef(icoefnum,1)+
     &         coef(icoefnum,2)*iwvc+
     &         coef(icoefnum,3)*iwvc**2.
            enddo
           
            do ispd=0,nspdmax
               v=ispd*dspd
               exp_mle(iwvc,ispd)=
     &         cin(1)*exp(-((v-cin(2))/cin(3))**2/2)+
     &         cin(4)+cin(5)*v+cin(6)*v**2
            enddo
         enddo

         first=.false.
      endif

C     Select the first ambuigity
      isel=1
      Rn(:)=0.
      Ldist(:)=.FALSE.
      do iwvc=1,nwvc
        if(Num_Ambigs(iwvc).le.0) cycle
        spd=Wind_Speed(isel,iwvc)
        ispd=max(0,min(int(spd/dspd),nspdmax))
        Rn(iwvc)=-Max_Likelihood_Est(isel,iwvc)/exp_mle(iwvc,ispd)
        thres=max(thres2,y0-A*(spd-x0)**2.)
        if(Rn(iwvc).gt.thres)Ldist(iwvc)=.TRUE.
      enddo

!     -----------------------------------------------------------------
      end
