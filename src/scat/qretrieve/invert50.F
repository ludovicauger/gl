      subroutine invert50


C     Inversion of s0 values to create the four probable wind solutions.


C     Method:
C      Given up to 4x4=16 values of sigma0 (contained in a 50 km WVC),
c          for each wind direction, the WIND SPEED
C          that minimises the distance to the cone is selected. Then,
C          at these optimal speeds, the WIND DIRECTIONS that locally
C          minimise the distance to the cone are selected.

C     Input:
c       The routine goes through a row of data (1 to 38 WVC):
C          s0( 4,4,38 )         : Triplet of calibrated sigma0
C          Theta( 4,4,38 )      : Incidence angles
C          Azimuth( 4,4,38 )    : Beam azimuth angles
c          KBEGI                : Begining status
c               [-1] if first call (it will read the table)
c               [ 0] otherwise (it won't read the table)
c          ka,kb,kc( 4,4,38 )   : Coeficients to calculate var(s0)
c          s0_usable( 4,4,38 )  : s0 usable or not for wind retrieval
c          WVC_Row              : along-track row number; used to compute sat dir of motion
c          inclination          : orbit ephemeris; used to compute sat dir of motion

C     Output:
C          wspd( 4,38 )         : Wind speeds
C          wdir( 4,38 )         : Wind directions
C          wdist( 4,38 )        : Distance of triplet to cone surface
C          wdist_ex( 4,38 )     : Expected Distance of triplet to cone surface (QC)
c          waz( 38 )            : Satellite track direction calculated from s0 azimuths for each WVC
c          nWsolval( 38 )       : Number of ambiguous winds per WVC
c          wfg( 38 )            : Wind speed first guess based on the bias term
C          KDONE                : # of successfully inverted winds in that row
c          KSTAT                : routine's error tracker
C
c          dimensions of the problem: nwvcr = 38, nbeam = 4, nsbea = 4, nwsol = 4
c
C          Input of GMF table and dimensions: Table, WsStep, WdStep, ThetaStep, nWsStep,
c               nWdStep, nThetaStep, WsMin, WsMax, WdMin, WdMax,
c               ThetaMin, ThetaMax > through including 'tabdata.inc'
c
c     Default value for missing/invalid points: DEFAULT = 1.7E38)
c-----------------------------------
C     Commons:
C          tabdata  : Table of backscatter values and definition
c          invert_com : Inversion interface with main program
c          invertparam_com : Inversion interface with main program
C-----------------------------------
C     Externals:
C
C            READTABLE,MEDIAS,WSFG,MINIMA,VAR_COL
C     Author:
C               Julia Figa, KNMI
c               (based on Ad Stoffelen inversion software for ERS/PRESCAT, 18/4/95)
c               Start date: 3/7/97
c               Last modification: 5/FEB/99
c     Modifications:
c               F. Guillaume METEO FRANCE 12/11/2009
c                   check for memory allocations

      use qtabdata
      use qinvert

      integer, dimension(nwvcr) :: iq_missingbeam
      real    inc

c     Locals

      real  jotastar_up(4),varcol(4),varcav
      real, dimension(nsbea,nbeam) :: denominador_now,denominador_new
      real, dimension(nsbea,nbeam) :: numerador_now,numerador_new
      real, dimension(nsbea,nbeam,nwdstep) :: numerador,denominador
      real  zaux1,zaux2

      logical lfft

      real    s0mean(nwvcr),wspd_fguess(nwvcr)
      real    theta_over_ix(nsbea,nbeam),wdstep_med
      real    zdist_old,zdist_now,zdist_new,zdist(nWdStep),dir
      integer ixtheta(nsbea,nbeam),isrch,ixwsfguess,ixws_now,
     &        ixws_old,ixws(nwdstep),ixws_best,iphi,idir,ibeam,iwvc,nmn,
     &        ixmn(nwdstep),ivelalta(nwdstep)
      integer ixdir(nwdstep-1,nsbea,nbeam)

      real,   dimension(nwvcr,nbeam) :: s0mean_beam,thetamean_beam
      real,   dimension(nwvcr,nbeam) :: azmean_beam
      integer,dimension(nwvcr,nbeam) :: n_beam

      real    velcol
      integer ind_noise

      integer npolari(nsbea,nbeam)
      real    anorm_factor_o(nsbea,nbeam),anorm_factor_n(nsbea,nbeam)
      real    bcks_int_o(nsbea,nbeam),bcks_int_n(nsbea,nbeam)
      real    bcks_int_res_o(nsbea,nbeam),bcks_int_res_n(nsbea,nbeam)

      integer,dimension(nsbea,nbeam) :: zs0_usable
      real,   dimension(nsbea,nbeam) :: zs0,zka,zkb,zkc

      integer :: iretalloc

!     FFT arrays

      real, allocatable :: zgp(:), zwork(:), trigs(:)
      integer, allocatable :: nfax(:)

!     Initialization of constants

      real default,radtodeg,degtorad

      default = 1.7e38
      radtodeg = 57.29577951
      degtorad = 1./radtodeg

!     Inversion interpolation table

!     Table parameters:

      wsstep = 0.2
      wdstep = 2.5
      thetastep = 1.
      wsmin = 0.2
      wdmin = -180.
      thetamin = 16.
      wsmax = 50.
      wdmax = 180.
      thetamax = 66.
      lfft = .true.

!     Read in tables the first time only

      if (kbegi.eq.-1) then

!       sigma0; model function (NSCAT-2 as of 6 Feb 2000)

        call readtable

!       sigma0-noise table reading (noise taken out from A. Cavanie plot)
        print*,'opening nscat2.noise'
        open(334,file='nscat2.noise',status='old',form='unformatted')
        read(334)noise
        close(334)
        kbegi = 0
      endif

!     Allocate arrays for FFT smoothing

      if (lfft) then
        ndlon=144
        if (ndlon.ne.nwdstep-1) then
          write(6,*)
     &     'invert50.F: FFT dimension not compatible with nwdstep'
          write(6,*) 'invert50.F error'
          call abort
        endif
        nsmax=21
        allocate(zgp(ndlon+2),STAT=iretalloc)
        if (iretalloc /= 0) stop 'Cannot allocate memory for zpg.'
        allocate(zwork(ndlon*64),STAT=iretalloc)
        if (iretalloc /= 0) stop 'Cannot allocate memory for zwork.'
        allocate(trigs(ndlon),STAT=iretalloc)
        if (iretalloc /= 0) stop 'Cannot allocate memory for trigs.'
        allocate(nfax(19),STAT=iretalloc)
        if (iretalloc /= 0) stop 'Cannot allocate memory for nfax.'

        call set99(trigs,nfax,ndlon)

      endif

!     Polarization is fixed

      do ibeam = 1,nbeam
        do isbea = 1,nsbea
          if (ibeam.eq.2.or.ibeam.eq.4) then
            npolari(isbea,ibeam)=1
          elseif (ibeam.eq.1.or.ibeam.eq.3) then
            npolari(isbea,ibeam)=2
          else
            write(6,*) 'ibeam is ',ibeam,' expected 1,2,3 or 4'
            write(6,*) 'invert50: illegal beam number'
            call abort
          endif
        enddo
      enddo

!     ------------------------------>>
!      ---- START INVERSION !!! ---->>
!     ------------------------------>>
!            LOOP ALONG WCV

!.......Calculate direction of satellite for this WVC row

      pi = 4.*atan(1.0)
      arglat = ((wvc_row_50km - 0.5)*360./812. - 90.)*degtorad
      inc = inclination * degtorad
      sat_motion = atan2(1/tan(inc),cos(arglat)) + 2*pi
      sat_motion = radtodeg * sat_motion

      do jwvc = 1,nwvcr

!       Checking sufficient sigma0's exist
!       if a sigma0 measurement of one beam is missing, the WVC is still valid,
!       iq_imissingbeam has three possible outputs:
!          0 if some measurements from all beams
!         50 if either inner beams missing
!         99 if outer beams missing

        iq_missingbeam(jwvc) = ibeam_check(s0(1,1,jwvc))
      enddo

      call medias(nwvcr,nsbea,nbeam,iq_missingbeam,s0_usable,s0,theta,
     &          azimuth,s0mean_beam,thetamean_beam,azmean_beam,n_beam)

!     Evaluation of the aproximated speed, to be input for the
!     table interpolation ** to 'Zmean' and thetamean **

!     use outer beam fore and aft measurements for s0mean calculation
!     similar to using fore and aft beam measurements with NSCAT

      s0mean(:) = -999.
      where (iq_missingbeam(:).ne.99)
        s0mean(:) = (s0mean_beam(:,2)*n_beam(:,2) + 
     &               s0mean_beam(:,4)*n_beam(:,4))/
     &              (n_beam(:,2)+n_beam(:,4))
      end where

      call wsfg(nwvcr,nbeam,iq_missingbeam,s0mean,thetamean_beam,
     &          azmean_beam,wspd_fguess)

!     Initializing the wind output variables

      nwsolval(:) = 0
      waz(:) = 0.

      wspd    (:,:) = 0.
      wdir    (:,:) = 0.
      wdist   (:,:) = 0.
      wdist_ex(:,:) = 0.


      wvc_main_loop: do iwvc = 1,nwvcr

        if (iq_missingbeam(iwvc).eq.99) then
          nwsolval(iwvc) = 0
          waz(iwvc)= default
          do iwsol = 1,nwsol
            wspd(iwsol,iwvc) = default
            wdir(iwsol,iwvc) = default
            wdist(iwsol,iwvc) = default
            wdist_ex(iwsol,iwvc) = default
          enddo

!         No valid sigma-0 >>>> No solutions
          cycle wvc_main_loop
        endif

!       Till here, we have check for existing measurements. 
!       If there aren't any, we don't pursue with the inversion. 
!       If one to three beams are missing we continue with the
!       inversion but we have set the flag iq_missingbeam=50 

        where (s0_usable(:,:,iwvc).eq.0)
          zs0(:,:)=s0(:,:,iwvc)
          zka(:,:)=ka(:,:,iwvc)
          zkb(:,:)=kb(:,:,iwvc)
          zkc(:,:)=kc(:,:,iwvc)
          zs0_usable(:,:)=s0_usable(:,:,iwvc)
        else where
          zs0(:,:)=default
          zka(:,:)=default
          zkb(:,:)=default
          zkc(:,:)=default
          zs0_usable(:,:)=1
        end where
        

!       Calculation of averages sigma0, theta and azimuth, 
!       all to be used into WSFG and into VAR_COL later.


        if (wspd_fguess(iwvc).eq.default) then
          print*,'No wspd_Fguess possible!!!!!!!!!!',iwvc

!         I can't continue with the inversion, I have no starting wspd
!         (this is not likely to happen anyway)

          nwsolval(iwvc) = 0

!         I keep Waz(iwvc) just in case..., don't initialize it to DEFAULT
          do iwsol = 1,nwsol
            Wspd(iwsol,iwvc) = default
            Wdir(iwsol,iwvc) = default
            Wdist(iwsol,iwvc) = default
            Wdist_ex(iwsol,iwvc) = default
          enddo
          cycle wvc_main_loop
        endif

!       Location of the theta and wspeed intervals in the table

!       ** Theta **

        do ibeam = 1,nbeam
          do isbea = 1,nsbea
            if (theta(isbea,ibeam,iwvc).ne.default) then

              ixtheta(isbea,ibeam) =
     &         int((theta(isbea,ibeam,iwvc) - thetaMin)/ThetaStep)+1

              theta_over_ix(isbea,ibeam) =
     &         (theta(isbea,ibeam,iwvc) - thetaMin)/ThetaStep -
     &         real(ixtheta(isbea,ibeam))+1

            else
              ixtheta(isbea,ibeam) = 99999 ! a number larger than nThetaStep
              theta_over_ix(isbea,ibeam) = DEFAULT
            endif
          enddo
        enddo

!       ** Wspeed **

!       Precalculate azimuth beam table index 

        ixdir(:,:,:)=1

        do ibeam = 1,nbeam
          do isbea = 1,nsbea
            if (zs0_usable(isbea,ibeam).eq.0) then

!             Loop around all possible wind directions

              do idir = 1,nwdstep-1
                wdstep_med=wdmin+real(idir-1)*wdstep
                dir = mod(wdstep_med-azimuth(isbea,ibeam,iwvc)+36000.,
     &           360.)-180.
  
!               hipot. wind respect beam
!               change of oceanographic wind vector to flag for the inversion

                ixdir(idir,isbea,ibeam) = nint((dir-wdmin)/wdstep)+1
              enddo
            endif
          enddo
        enddo

!       constants associated with the search:

        isrch = 1       !forward

        ixwsfguess = nint( (wspd_fguess(iwvc) - wsmin )/ wsstep)+1
        ixws_now = min(max(2,ixwsfguess),nwsstep-1)
        ixws_old = ixws_now - isrch

        if (ixws_old.lt.1.or.ixws_old.gt.nWsStep.or.
     &      ixws_now.lt.1.or.ixws_now.gt.nWsStep) cycle wvc_main_loop


        iphi = nwdstep-1   !must be equal to nwdstep!!(360 para finer resolution)
        wind_direction_loop: do idir = 1,iphi
          wdstep_med = wdmin + (idir-1)*wdstep
!         flag to indicate that we have gone over the speeds table
!         for that particular point

          ivelalta(idir) = 0

!         Compute the location of wdir in the table

          do ibeam = 1,nbeam
            do isbea = 1,nsbea

!             ** old and now **

              if (zs0_usable(isbea,ibeam).eq.0) then
                bcks_int_o(isbea,ibeam) =
     &           Table(ixws_old,ixdir(idir,isbea,ibeam),
     &                 ixtheta(isbea,ibeam),npolari(isbea,ibeam)) *
     &            (1.-theta_over_ix(isbea,ibeam)) +
     &           Table(ixws_old,ixdir(idir,isbea,ibeam),
     &                 ixtheta(isbea,ibeam)+1,npolari(isbea,ibeam)) *
     &            theta_over_ix(isbea,ibeam)
                bcks_int_n(isbea,ibeam) =
     &           Table(ixws_now,ixdir(idir,isbea,ibeam),
     &                 ixtheta(isbea,ibeam),npolari(isbea,ibeam)) *
     &            (1.-theta_over_ix(isbea,ibeam)) +
     &           Table(ixws_now,ixdir(idir,isbea,ibeam),
     &                 ixtheta(isbea,ibeam)+1,npolari(isbea,ibeam)) *
     &            theta_over_ix(isbea,ibeam)
              endif
            enddo
          enddo

          bcks_int_res_o(:,:)=0.
          bcks_int_res_n(:,:)=0.
          anorm_factor_o(:,:)=1.
          anorm_factor_n(:,:)=1.

          where (zs0_usable(:,:).eq.0)

!           Compute the two trial Log-Likelihoods


!           Z-solution

            anorm_factor_o(:,:) =
     &       zka(:,:)*bcks_int_o(:,:)**2 +
     &       zkb(:,:)*bcks_int_o(:,:) +
     &       zkc(:,:)
            anorm_factor_n(:,:) =
     &       zka(:,:)*bcks_int_n(:,:)**2 +
     &       zkb(:,:)*bcks_int_n(:,:) +
     &       zkc(:,:)

            bcks_int_res_o(:,:) = bcks_int_o(:,:) - zs0(:,:)
            bcks_int_res_n(:,:) = bcks_int_n(:,:) - zs0(:,:)

          end where

!         These two we have to drag in order to calculate 
!         Wdist_ex at the end

          numerador_now(:,:) = bcks_int_res_n(:,:)**2
          denominador_now(:,:) = anorm_factor_n(:,:)


          zdist_old = 0.
          zdist_now = 0.
          do ibeam = 1,nbeam
            do isbea = 1,nsbea
              zdist_old = zdist_old+bcks_int_res_o(isbea,ibeam)**2/
     &                      anorm_factor_o(isbea,ibeam)
              zdist_now = zdist_now + bcks_int_res_n(isbea,ibeam)**2/
     &                      anorm_factor_n(isbea,ibeam)
            enddo
          enddo

!         Figure out search direction and selection of next trial point

          if (zdist_now - zdist_old .gt. 0.) then
            iSrch = (-1)*iSrch
            ixws_best = ixws_old    !best = old
            ixws_old = ixws_now     !old = now
            ixws_now = ixws_best    !now = best
          endif

!         Continue loop until refine to optimum speed for
!         that wind direction

          icount = 0
          wspeed_refinement_loop: do jt = 1,nwsstep
            ixws_new = ixws_now + iSrch

!           Test that I don't go UNDER the table speeds -> end iteration

            if (ixws_new.lt.1) then
              nwsolval(iwvc) = 2
              do iwsol = 1,2
                wspd(iwsol,iwvc) = wsmin
                wdir(iwsol,iwvc) = float(iwsol-1)*180.
                wdist(iwsol,iwvc) = 1.
                wdist_ex(iwsol,iwvc) = 1.
              enddo
              cycle wvc_main_loop
            endif

!           Test that I don't go OVER the table speeds -> WARNING,
!           keep on with iteration

            if (ixws_new.gt.nwsstep) then
              ivelalta(idir) = -1

!             This ivelalta flag is set as a warning. After the minimisation of zdist
!             over all idir, we will check if the minimum corresponds to a point where
!             we went over the table. If that happens, the solution is eliminated. If
!             the minimum is given for an acceptable wind speed, then the fact that we
!             go over the table doesn't affect, and the solution will be valid...we'll
!             have to wait and see...But in any case, I can't go to the NEW TRIAL because
!             then I'll go over the table again, so I jumt into next idir

              zdist(idir) = zdist_now
              ixws(idir) = ixws_now
              do ibeam = 1,nbeam
                do isbea = 1,nsbea
                  denominador(isbea,ibeam,idir) =
     &             denominador_now(isbea,ibeam)
                  numerador(isbea,ibeam,idir) =
     &             numerador_now(isbea,ibeam)
                enddo
              enddo

              cycle wind_direction_loop

            endif

!           NEW TRIAL

            do ibeam = 1,nbeam
              do isbea = 1,nsbea
                if (zs0_usable(isbea,ibeam).eq.0) then

!                 Check that all indexes within the table range

                  bcks_int_n(isbea,ibeam) = 
     &             Table(ixws_new,ixdir(idir,isbea,ibeam),
     &                   ixtheta(isbea,ibeam),npolari(isbea,ibeam)) *
     &             (1.-theta_over_ix(isbea,ibeam)) +
     &             Table(ixws_new,ixdir(idir,isbea,ibeam),
     &                   ixtheta(isbea,ibeam)+1,npolari(isbea,ibeam)) *
     &             theta_over_ix(isbea,ibeam)

                endif
              enddo
            enddo


            bcks_int_res_n(:,:)=0.
            anorm_factor_n(:,:)=1.

            where (zs0_usable(:,:).eq.0)
              anorm_factor_n(:,:) =
     &         zka(:,:)*bcks_int_n(:,:)**2 +
     &         zkb(:,:)*bcks_int_n(:,:) +
     &         zkc(:,:)


              bcks_int_res_n(:,:) = bcks_int_n(:,:) - zs0(:,:)

            end where

!           These two we have to drag in order to calculate 
!           Wdist_ex at the end

            numerador_new(:,:) = bcks_int_res_n(:,:)**2
            denominador_new(:,:) = anorm_factor_n(:,:)

            zdist_new = 0.
            do ibeam = 1,nbeam
              do isbea = 1,nsbea
                zdist_new = zdist_new + bcks_int_res_n(isbea,ibeam)**2/
     &                       anorm_factor_n(isbea,ibeam)
              enddo !isbea
            enddo !ibeam

!           SUCCESS ???

            if (zdist_new-zdist_now .ge. 0.) then

!             success: I go out of the loop (jt) ->next wind direction

              zdist(idir) = zdist_now
              ixws(idir) = ixws_now
              do ibeam = 1,nbeam
                do isbea = 1,nsbea
                  denominador(isbea,ibeam,idir) =
     &             denominador_now(isbea,ibeam)
                  numerador(isbea,ibeam,idir) =
     &             numerador_now(isbea,ibeam)
                enddo
              enddo
              cycle wind_direction_loop
            else

!             I continue refining in loop (jt) for that wind direction

              ixws_old = ixws_now
              ixws_now = ixws_new
              zdist_now = zdist_new
              zdist_new = 0.
              do ibeam = 1,nbeam
                do isbea = 1,nsbea
                  denominador_now(isbea,ibeam) =
     &             denominador_new(isbea,ibeam)
                  numerador_now(isbea,ibeam) =
     &             numerador_new(isbea,ibeam)
                enddo
              enddo
            endif

            icount = icount+1

          enddo wspeed_refinement_loop

        enddo wind_direction_loop

!       Smooth the dist vector values with an FFT

        if (lfft) then
          zgp(1:ndlon)=zdist(1:ndlon)
          zgp(ndlon+1)=0.
          zgp(ndlon+2)=0.

          ks=-1
          call fft99(zgp,zwork,trigs,nfax,ndlon,ks)

          zgp(2*(nsmax+1)+1:ndlon+2)=0.

          ks=+1
          call fft99(zgp,zwork,trigs,nfax,ndlon,ks)

          do jj=1,ndlon

!           Take care of v. small negative values from FFT

            if (zgp(jj) >= 0.) then
              zdist(jj)=real(zgp(jj),kind=4)
            endif
          enddo

        endif

!       Search and ordering of the Minima

        call minima(zdist,iphi,ixmn,nmn)
        nwsolval(iwvc) = min(nwsol,nmn)

!       OK winds (missing ambiguity removal)


!       Quality CONTROL!!!!
!       collocation error
!       varcol calculated from Vsol of rank1 for different beams. 
!       We don't use Dsol, in order not to include the Dir error. 
!       We calculate one for each beam (representative) and we'll 
!       have to accumulate them according to what s0_usable says.

        velcol = wsmin+float(ixws(ixmn(1))-1)*wsstep

        call var_col(velcol,thetamean_beam(iwvc,1:4),n_beam(iwvc,1:4),
     &               azmean_beam(iwvc,1:4),varcol)

!       Now we loop for every solution in the VWC, to
!        1. asign the minima found to the wind solution arrays
!        2. calculate instrument error (Cavanie) from the measured s0
!           and add it to the proper var_col for that beam. We then 
!           pick up the 'denominador' that we were dragging and 
!           calculate and accumulate Wdist_ex for that WVC

        do iwsol = 1,min(nwsol,nmn)
          wspd(iwsol,iwvc) = wsmin+float(ixws(ixmn(iwsol))-1)*wsstep
          wdir(iwsol,iwvc) = wdmin + wdstep*float(ixmn(iwsol) -1)

!         table Dir's: absolute value resp N clockwise!!

          wdist(iwsol,iwvc) = zdist(ixmn(iwsol))
          zaux1 = 0.
          zaux2 = 0.
          do ibeam = 1,nbeam
            do isbea = 1,nsbea
              if (zs0_usable(isbea,ibeam).eq.0) then

!               Instrument error (A.Cavanie)

                if (zs0(isbea,ibeam).gt..00005.and.
     &              zs0(isbea,ibeam).le..24) then
                  ind_noise = nint(zs0(isbea,ibeam)*10000)
                  varcav = noise(ind_noise)*zs0(isbea,ibeam)
                endif
                if (zs0(isbea,ibeam).le..00005) varcav =
     &            0.25*zs0(isbea,ibeam)
                if (zs0(isbea,ibeam).gt..24) varcav = 0.055*
     &           zs0(isbea,ibeam)
                varcav = varcav**2

!               Add collocation+instrument error

                jotastar_up(ibeam) = varcol(ibeam) + varcav

!               Calculate wdist_ex and accumulate for that wvc

                wdist_ex(iwsol,iwvc) = wdist_ex(iwsol,iwvc) +
     &           jotastar_up(ibeam)/denominador(isbea,ibeam,ixMn(iwsol))

                zaux1 = zaux1+numerador(isbea,ibeam,ixmn(iwsol))
                zaux2 = zaux2+jotastar_up(ibeam)
              endif
            enddo
          enddo
          if (iwsol.eq.1) fraction_rank1 = Wdist_ex(iwsol,iwvc)

        enddo

!       SPECIAL CASES

!       nr. of solutions = 0 or 1

        if (nmn .le. 1) then
          if (float(ixws(ixMn(1))-1)*wsstep+wsmin.lt.4.) then

!           LOW SPEEDS
!           I don't consider neither the speed or the direction solution
!           valid, but I know that this happens for winds lower than 4 m/s
!           I assign two solutions to that node with minimum windspeed
!           as taken from the table and up/down wind direction

            nwsolval(iwvc) = 2
            ixmn(2) = mod(ixmn(1)+iphi/2-1,iphi)+1
            do iwsol = 1,2
              wdist(iwsol,iwvc)= zdist(ixmn(1))
              wspd (iwsol,iwvc) = wsmin
              wdir (iwsol,iwvc) = wdmin +wdstep*float(ixmn(iwsol)-1)
              wdist_ex(iwsol,iwvc)=fraction_rank1
            enddo
          else
            nwsolval(iwvc) = 0

!           Only one solution with speed higher than 4 m/s
!           is most probably wrong. But it is not likely to
!           happen anyway. I'll keep the info of speed
!           and direction just in case, since
!           I have already calculated it, but I'll set
!           the number of solutions to 0 and set the flag
!           to distinguish from the case of non exisitng
!           measurements (99) or non successful guess
!           (iq_missingbeam -5)

            cycle wvc_main_loop
          endif
        endif

!       Case when ivelalta = -1 (during the search we went out of the table):
!       If that high speed is the solution (zdist = minimum) then reject it (too high)
!       If the search finds another solution with wspeed under the maxwinspd and lower
!       zdist then take it! because the fact that we went at some point over
!       the windspd limit during the search has no effect on the solution.

        if (ivelalta(ixmn(1)).eq.-1) then
          nwsolval(iwvc) = 0
          cycle wvc_main_loop
        endif

      enddo wvc_main_loop

      
      if (lfft) deallocate(zgp, zwork, trigs, nfax)

      end
